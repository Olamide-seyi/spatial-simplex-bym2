# ==============================================================================
# FILE: 04_R/03_sim_studies.r
# PURPOSE: Full simulation study — publication-standard validation of the
#          spatial simplex regression model
#
# DESIGN (fully crossed):
#   Models    : Spatial Simplex (novel), Spatial Beta (benchmark),
#               Non-spatial Simplex GLM (shows cost of ignoring space)
#   DGP       : 1. Spatial Simplex  (does the model work when it is true?)
#               2. Spatial Beta, mild misspec  (phi_prec = 20)
#               3. Spatial Beta, severe misspec (phi_prec = 5)
#   Spatial   : None (tau=0), Weak (tau=0.30), Strong (tau=0.80)
#   Sample    : Small (q=50, n=5), Medium (q=100, n=10), Large (q=200, n=15)
#
# METRICS (per replicate):
#   Per-coefficient : Bias, RMSE, 90%/50% CI coverage
#   Scalar          : ELPD (LOO), MSPR, CRPS, spatial recovery correlation,
#                     tau/phi bias, Rhat/ESS diagnostics, wall-clock time
#
# OUTPUTS (05_results/simulation/):
#   sim_coef_results.csv       <- Per-replicate, per-coefficient results
#   sim_scalar_results.csv     <- Per-replicate scalar metrics
#   sim_spatial_effects.csv    <- True spatial effects (for recovery plots)
#   sim_coef_summary.csv       <- Averaged coef-level summary
#   sim_scalar_summary.csv     <- Averaged scalar summary
#   plot_01 to plot_09.png     <- Publication figures
#
# RUNTIME:
#   Full factorial run is large. Recommended: set N_REPS=500, run one
#   SCENARIO_SET at a time. Results append to CSV so partial runs are safe.
# ==============================================================================

# REPLACE WITH THIS ONE LINE:
setwd("~/Documents/PhD_Spatial_Simplex_Updated_v2")

suppressPackageStartupMessages({
  library(cmdstanr)
  library(Matrix)
  library(MASS)
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(posterior)
  library(loo)
  library(gamlss)
  library(gamlss.dist)
  library(scoringRules)   # install.packages("scoringRules")
  library(tictoc)         # install.packages("tictoc")
})

cat("====== 03_sim_studies.r ======\n\n")

# ==============================================================================
# 1. CONFIGURATION
# ==============================================================================

# ==============================================================================
# PHASE CONTROL — Read carefully before running
# ------------------------------------------------------------------------------
# PHASE 1 (MacBook — run now):
#   N_REPS=10, WARMUP=1000, ITER=1000, CHAINS=2
#   SPATIAL_CONFIGS = Strong only
#   Purpose: verify model works on primary scenario before HPC
#
# PHASE 2 (full publication run):
#   N_REPS=500, WARMUP=3000, ITER=2000, CHAINS=4
#   All SPATIAL_CONFIGS and SAMPLE_SIZES
#   Purpose: full simulation study for publication
# ==============================================================================

N_REPS  <- 10    # PHASE 1: 10  | PHASE 2: 500
WARMUP  <- 1000  # PHASE 1: 1000 | PHASE 2: 3000
ITER    <- 1000  # PHASE 1: 1000 | PHASE 2: 2000
CHAINS  <- 2    # PHASE 1: 2   | PHASE 2: 4

# Which DGP scenarios to run in this session (subset to save time)
# 1 = Simplex DGP, 2 = Beta mild misspec, 3 = Beta severe misspec
SCENARIO_SET <- c(1, 2, 3)

SAMPLE_SIZES <- list(
  Small  = list(q = 30,  n = 8),    # N = 240  — fast, floor for BYM2
  Medium = list(q = 50,  n = 10),   # N = 500  — primary scenario
  Large  = list(q = 100, n = 12)    # N = 1200 — closest to real data
)

# PHASE 1: Strong only (primary scenario, fastest to run on MacBook)
# PHASE 2: Uncomment Weak to run full factorial on HPC
SPATIAL_CONFIGS <- list(
  # Weak   = list(tau = 0.30, phi = 0.70),   # Add back for Phase 2 HPC run
  Strong = list(tau = 0.80, phi = 0.70)
)

# Primary scenario used for detailed per-coefficient visualisations
PRIMARY_SAMPLE  <- "Medium"
PRIMARY_SPATIAL <- "Strong"

cat(sprintf("N_REPS = %d | DGP: %s | Samples: %s | Spatial: %s\n\n",
            N_REPS,
            paste(SCENARIO_SET, collapse=","),
            paste(names(SAMPLE_SIZES), collapse=","),
            paste(names(SPATIAL_CONFIGS), collapse=",")))

# ==============================================================================
# 2. COMPILE STAN MODELS
# ==============================================================================
# force_recompile=TRUE ensures the binary always matches the current .stan file.
# Remove it after the simulation is running stably to save ~30 seconds at startup.
cat("Compiling Stan models...\n")
mod_sp_simplex <- cmdstan_model("03_stan/spatial_simplex_robust.stan",
                                force_recompile = TRUE)
mod_sp_beta    <- cmdstan_model("03_stan/spatial_beta_robust.stan",
                                force_recompile = TRUE)
cat("Done.\n\n")

# ==============================================================================
# 3. DATA-GENERATING FUNCTIONS
# ==============================================================================

rsimplex_true <- function(n, mu, sigma2) {
  y_out <- numeric(n)
  for (i in 1:n) {
    m <- max(1e-4, min(0.9999, mu[i])); s <- sigma2[i]
    dsimplex_val <- function(y) {
      if (y <= 0 || y >= 1) return(0)
      deviance <- (y - m)^2 / (y*(1-y) * m^2*(1-m)^2)
      (1/sqrt(2*pi*s*(y*(1-y))^3)) * exp(-deviance/(2*s))
    }
    # Robust grid-based envelope — safe for extreme mu values
    grid  <- seq(0.001, 0.999, length.out=500)
    max_d <- max(sapply(grid, dsimplex_val)) * 1.1
    found <- FALSE; att <- 0L
    while (!found) {
      prop <- runif(1)
      if (runif(1) < dsimplex_val(prop)/max_d) { y_out[i] <- prop; found <- TRUE }
      att <- att + 1L
      if (att %% 500L == 0L) max_d <- max_d * 1.5  # expand if struggling
    }
  }
  return(y_out)
}

rbeta_true <- function(n, mu, phi_prec) {
  y_out <- numeric(n)
  for (i in 1:n) {
    m <- max(1e-4, min(0.9999, mu[i]))
    y_out[i] <- rbeta(1, m*phi_prec[i], (1-m)*phi_prec[i])
  }
  pmin(pmax(y_out, 1e-6), 1-1e-6)
}

# ==============================================================================
# 4. DATASET GENERATOR
# ==============================================================================

make_dataset <- function(q, obs_per_region, tau_true, phi_true,
                         dgp_scenario, phi_prec=20) {
  N <- q * obs_per_region
  
  adj_i <- c(1:q, 1:q); adj_j <- c(2:q, 1, q, 1:(q-1))
  W_q   <- Matrix::sparseMatrix(i=adj_i, j=adj_j, x=1, dims=c(q,q))
  diag(W_q) <- 0; W_q <- Matrix::drop0((W_q + Matrix::t(W_q)) > 0)
  deg_q <- as.numeric(Matrix::rowSums(W_q))
  Q_adj <- Matrix::Diagonal(x=deg_q) - W_q
  Qs_q  <- Q_adj + 1e-5 * Matrix::Diagonal(q)
  Cs_q  <- Matrix::Cholesky(Qs_q, LDL=TRUE)
  rnorm_prec <- function(nr, cp) as.numeric(solve(cp, rnorm(nr)))
  
  spatial_eff <- if (tau_true == 0) {
    rep(0, q)
  } else {
    u_s <- as.numeric(scale(rnorm_prec(q, Cs_q)))
    v_i <- rnorm(q)
    tau_true * (sqrt(phi_true)*u_s + sqrt(1-phi_true)*v_i)
  }
  
  regions_df <- data.frame(
    region_id   = 1:q,
    spatial_eff = spatial_eff,
    arm = factor(
      sample(c("Control","TV","DFF","TV_DFF"), q, replace=TRUE),
      levels=c("Control","TV","DFF","TV_DFF")),
    settlement_type = factor(
      sample(c("Rural","PeriUrban","Urban"), q, replace=TRUE,
             prob=c(0.55,0.30,0.15)),
      levels=c("Rural","PeriUrban","Urban")),
    state = factor(
      sample(c("Kwara","Oyo"), q, replace=TRUE, prob=c(0.40,0.60)),
      levels=c("Kwara","Oyo"))
  )
  
  df <- data.frame(obs_id=1:N, region_id=rep(1:q, each=obs_per_region)) %>%
    left_join(regions_df, by="region_id") %>%
    mutate(
      female_infant    = rbinom(N, 1, 0.50),
      age_infant_weeks = round(runif(N, 6, 52)),
      household_size   = pmax(1L, as.integer(MASS::rnegbin(
        N,
        mu    = ifelse(settlement_type=="Urban", 4.5,
                       ifelse(settlement_type=="PeriUrban", 5.0, 5.5)),
        theta = 3))),
      asset_quintile = sapply(settlement_type, function(s) {
        p <- if (s=="Urban")          c(0.05,0.10,0.20,0.30,0.35)
        else if (s=="PeriUrban") c(0.10,0.20,0.30,0.25,0.15)
        else                     c(0.25,0.30,0.25,0.15,0.05)
        sample(1:5, 1, prob=p)
      }),
      travel_cat = {
        p_lt30 <- ifelse(settlement_type=="Urban", 0.75,
                         ifelse(settlement_type=="PeriUrban", 0.55, 0.35))
        p_3060 <- ifelse(settlement_type=="Urban", 0.18,
                         ifelse(settlement_type=="PeriUrban", 0.30, 0.35))
        sapply(1:N, function(i)
          sample(c("lt30","t3060","gt60"), 1,
                 prob=c(p_lt30[i], p_3060[i], 1-p_lt30[i]-p_3060[i])))
      },
      age_caregiver = pmin(pmax(round(rnorm(N, 28, 6)), 16), 55),
      educ_cat = {
        p_none <- pmax(0.05, 0.50 - 0.06*(asset_quintile-1))
        p_prim <- 0.20 + 0.02*(asset_quintile-1)
        p_sec  <- 0.15 + 0.04*(asset_quintile-1)
        p_tert <- pmax(0, 1-p_none-p_prim-p_sec)
        sapply(1:N, function(i) {
          p <- c(p_none[i],p_prim[i],p_sec[i],p_tert[i])
          p <- pmax(p,0); p <- p/sum(p)
          sample(c("None","Primary","Secondary","Tertiary"), 1, prob=p)
        })
      },
      yoruba = rbinom(N, 1, ifelse(state=="Oyo", 0.80, 0.30)),
      religion_cat = {
        p_chr <- ifelse(state=="Oyo", 0.55, 0.35)
        p_mus <- ifelse(state=="Oyo", 0.40, 0.60)
        sapply(1:N, function(i)
          sample(c("Christian","Muslim","Other"), 1,
                 prob=c(p_chr[i], p_mus[i], max(0.01,1-p_chr[i]-p_mus[i]))))
      }
    ) %>%
    mutate(
      travel_30_60   = as.integer(travel_cat=="t3060"),
      travel_gt60    = as.integer(travel_cat=="gt60"),
      educ_primary   = as.integer(educ_cat=="Primary"),
      educ_secondary = as.integer(educ_cat=="Secondary"),
      educ_tertiary  = as.integer(educ_cat=="Tertiary"),
      christian      = as.integer(religion_cat=="Christian"),
      muslim         = as.integer(religion_cat=="Muslim")
    )
  
  X <- model.matrix(
    ~ 1 + arm + settlement_type +
      female_infant + age_infant_weeks +
      state + household_size +
      travel_30_60 + travel_gt60 +
      age_caregiver +
      educ_primary + educ_secondary + educ_tertiary +
      yoruba + christian + muslim +
      asset_quintile,
    data=df)
  Z <- model.matrix(~1, data=df)
  
  beta_true <- setNames(rep(0, ncol(X)), colnames(X))
  beta_true["(Intercept)"]              <-  0.30
  beta_true["armTV"]                    <-  0.30
  beta_true["armDFF"]                   <-  0.35
  beta_true["armTV_DFF"]                <-  0.55
  beta_true["settlement_typePeriUrban"] <-  0.10
  beta_true["settlement_typeUrban"]     <-  0.20
  beta_true["female_infant"]            <- -0.05
  beta_true["age_infant_weeks"]         <-  0.01
  beta_true["stateOyo"]                 <-  0.15
  beta_true["household_size"]           <- -0.04
  beta_true["travel_30_60"]             <- -0.20
  beta_true["travel_gt60"]              <- -0.45
  beta_true["age_caregiver"]            <-  0.01
  beta_true["educ_primary"]             <-  0.15
  beta_true["educ_secondary"]           <-  0.30
  beta_true["educ_tertiary"]            <-  0.45
  beta_true["yoruba"]                   <-  0.10
  beta_true["christian"]                <-  0.05
  beta_true["muslim"]                   <-  0.10
  beta_true["asset_quintile"]           <-  0.12
  stopifnot(length(beta_true) == ncol(X))
  
  mu_true <- plogis(as.numeric(X %*% beta_true) + df$spatial_eff)
  
  sigma2_dgp <- 0.80
  y_raw <- switch(as.character(dgp_scenario),
                  "1" = rsimplex_true(N, mu_true, rep(sigma2_dgp, N)),
                  "2" = rbeta_true(N, mu_true, rep(phi_prec, N)),
                  "3" = rbeta_true(N, mu_true, rep(phi_prec, N))
  )
  df$y <- pmin(pmax(y_raw, 1e-6), 1-1e-6)
  
  list(df=df, X=X, Z=Z, Q_adj=Q_adj,
       beta_true=beta_true, mu_true=mu_true,
       spatial_eff=spatial_eff, N=N, q=q)
}

# ==============================================================================
# 5. SINGLE-REPLICATE FUNCTION
# ==============================================================================

dgp_labels <- c("1"="Simplex","2"="Beta_Mild","3"="Beta_Severe")

run_iteration <- function(rep_id, dgp_scenario, sample_label, spatial_label,
                          tau_true, phi_true, q, obs_per_region, phi_prec=20) {
  
  dgp_name <- dgp_labels[as.character(dgp_scenario)]
  cat(sprintf("  Rep %03d | DGP: %-12s | Sample: %-6s | Spatial: %s\n",
              rep_id, dgp_name, sample_label, spatial_label))
  
  dat <- tryCatch(
    make_dataset(q, obs_per_region, tau_true, phi_true, dgp_scenario, phi_prec),
    error=function(e) { cat("  Data gen error:", conditionMessage(e), "\n"); NULL })
  if (is.null(dat)) return(NULL)
  
  df <- dat$df; X <- dat$X; Z <- dat$Z; Q_adj <- dat$Q_adj
  beta_true <- dat$beta_true; spatial_eff_true <- dat$spatial_eff
  N <- dat$N
  
  test_idx  <- sample(1:N, size=floor(0.15*N))
  train_idx <- setdiff(1:N, test_idx)
  Qt <- as(Matrix::t(Q_adj), "dgCMatrix")
  
  stan_data <- list(
    N_train=length(train_idx), N_test=length(test_idx), Q_count=q,
    region_idx_train=df$region_id[train_idx],
    region_idx_test =df$region_id[test_idx],
    P=ncol(X), Kd=ncol(Z),
    y_train=df$y[train_idx], y_test=df$y[test_idx],
    X_train=X[train_idx,,drop=FALSE], X_test=X[test_idx,,drop=FALSE],
    Z_train=Z[train_idx,,drop=FALSE], Z_test=Z[test_idx,,drop=FALSE],
    Q_n=length(Qt@x), Q_x=as.vector(Qt@x),
    Q_v=as.integer(Qt@i+1L), Q_u=as.integer(Qt@p+1L)
  )
  
  # ---- Spatial Bayesian model fitter ----
  fit_spatial <- function(mod, model_name) {
    tictoc::tic(quiet=TRUE)
    fit <- tryCatch(
      mod$sample(data=stan_data, chains=CHAINS, parallel_chains=CHAINS,
                 iter_warmup=WARMUP, iter_sampling=ITER,
                 adapt_delta=0.97, max_treedepth=15,
                 refresh=0, show_messages=FALSE),
      error=function(e) { cat(sprintf("    [%s] Stan error: %s\n",
                                      model_name, conditionMessage(e))); NULL })
    t_info <- tictoc::toc(quiet=TRUE); elapsed <- t_info$toc - t_info$tic
    if (is.null(fit)) return(NULL)
    
    # Per-coefficient metrics
    bsumm <- fit$summary("beta", mean,
                         ~quantile(.x, probs=c(0.05,0.25,0.75,0.95)))
    bias_vec <- bsumm$mean - beta_true
    cov90  <- as.integer(beta_true >= bsumm$`5%`  & beta_true <= bsumm$`95%`)
    cov50  <- as.integer(beta_true >= bsumm$`25%` & beta_true <= bsumm$`75%`)
    
    # Spatial recovery
    sp_mean <- fit$summary("spatial_effect")$mean
    sp_cor  <- if (tau_true > 0) cor(spatial_eff_true, sp_mean) else NA_real_
    tau_est <- fit$summary("tau")$mean
    phi_est <- fit$summary("phi")$mean
    
    # Predictive
    loo_val <- tryCatch(
      fit$loo()$estimates["elpd_loo","Estimate"], error=function(e) NA_real_)
    y_pred_mean   <- fit$summary("y_pred")$mean
    mspr          <- mean((y_pred_mean - df$y[test_idx])^2)
    y_pred_draws  <- fit$draws("y_pred", format="matrix")
    crps_val      <- tryCatch(
      mean(scoringRules::crps_sample(df$y[test_idx], t(y_pred_draws))),
      error=function(e) NA_real_)
    
    # MCMC health
    dsumm <- fit$summary()
    pct_rhat <- mean(dsumm$rhat > 1.05,   na.rm=TRUE)*100
    pct_ess  <- mean(dsumm$ess_bulk < 400, na.rm=TRUE)*100
    
    coef_rows <- data.frame(
      Model=model_name, DGP=dgp_name, Sample=sample_label,
      Spatial_Cfg=spatial_label, tau_true=tau_true, Rep=rep_id,
      Coef=names(beta_true), True_Value=as.numeric(beta_true),
      Post_Mean=bsumm$mean, Bias=as.numeric(bias_vec),
      CI90_Lo=bsumm$`5%`, CI90_Hi=bsumm$`95%`,
      Cover90=cov90, Cover50=cov50)
    
    scalar_row <- data.frame(
      Model=model_name, DGP=dgp_name, Sample=sample_label,
      Spatial_Cfg=spatial_label, tau_true=tau_true, Rep=rep_id,
      RMSE=sqrt(mean(bias_vec^2)), Avg_Cover90=mean(cov90), Avg_Cover50=mean(cov50),
      ELPD=loo_val, MSPR=mspr, CRPS=crps_val,
      Spatial_Cor=sp_cor, Tau_Est=tau_est, Phi_Est=phi_est,
      Tau_Bias=tau_est-tau_true, Phi_Bias=phi_est-phi_true,
      Pct_Rhat_Bad=pct_rhat, Pct_ESS_Bad=pct_ess,
      Wall_Sec=as.numeric(elapsed))
    
    list(coef=coef_rows, scalar=scalar_row)
  }
  
  # ---- Non-spatial simplex via gamlss ----
  fit_ns <- function() {
    tictoc::tic(quiet=TRUE)
    fit_g <- tryCatch(
      gamlss::gamlss(
        formula = y ~ arm + settlement_type +
          female_infant + age_infant_weeks + state + household_size +
          travel_30_60 + travel_gt60 + age_caregiver +
          educ_primary + educ_secondary + educ_tertiary +
          yoruba + christian + muslim + asset_quintile,
        sigma.formula = ~1,
        family  = gamlss.dist::SIMPLEX(mu.link="logit", sigma.link="log"),
        data    = df[train_idx,],
        control = gamlss::gamlss.control(trace=FALSE, n.cyc=100)),
      error=function(e) { cat("    gamlss error:", conditionMessage(e), "\n"); NULL })
    t_info <- tictoc::toc(quiet=TRUE); elapsed <- t_info$toc - t_info$tic
    if (is.null(fit_g)) return(NULL)
    
    coef_g    <- coef(fit_g)
    coef_vals <- setNames(rep(NA_real_, length(beta_true)), names(beta_true))
    matched   <- intersect(names(coef_g), names(beta_true))
    coef_vals[matched] <- coef_g[matched]
    
    se_g  <- tryCatch(sqrt(diag(vcov(fit_g))), error=function(e) NULL)
    lo90  <- if (!is.null(se_g)) coef_vals - 1.645*se_g else rep(NA, length(beta_true))
    hi90  <- if (!is.null(se_g)) coef_vals + 1.645*se_g else rep(NA, length(beta_true))
    bias  <- coef_vals - beta_true
    cov90 <- as.integer(beta_true >= lo90 & beta_true <= hi90)
    
    mu_pred <- tryCatch(
      predict(fit_g, newdata=df[test_idx,], type="response", what="mu"),
      error=function(e) rep(NA_real_, length(test_idx)))
    mspr_ns <- mean((mu_pred - df$y[test_idx])^2, na.rm=TRUE)
    
    coef_rows <- data.frame(
      Model="NonSpatial_Simplex", DGP=dgp_name, Sample=sample_label,
      Spatial_Cfg=spatial_label, tau_true=tau_true, Rep=rep_id,
      Coef=names(beta_true), True_Value=as.numeric(beta_true),
      Post_Mean=as.numeric(coef_vals), Bias=as.numeric(bias),
      CI90_Lo=lo90, CI90_Hi=hi90, Cover90=cov90, Cover50=NA_integer_)
    
    scalar_row <- data.frame(
      Model="NonSpatial_Simplex", DGP=dgp_name, Sample=sample_label,
      Spatial_Cfg=spatial_label, tau_true=tau_true, Rep=rep_id,
      RMSE=sqrt(mean(bias^2, na.rm=TRUE)), Avg_Cover90=mean(cov90, na.rm=TRUE),
      Avg_Cover50=NA_real_, ELPD=NA_real_, MSPR=mspr_ns, CRPS=NA_real_,
      Spatial_Cor=NA_real_, Tau_Est=NA_real_, Phi_Est=NA_real_,
      Tau_Bias=NA_real_, Phi_Bias=NA_real_,
      Pct_Rhat_Bad=NA_real_, Pct_ESS_Bad=NA_real_,
      Wall_Sec=as.numeric(elapsed))
    
    list(coef=coef_rows, scalar=scalar_row)
  }
  
  # Run all models
  r1 <- fit_spatial(mod_sp_simplex, "Spatial_Simplex")
  r2 <- fit_spatial(mod_sp_beta,    "Spatial_Beta")
  r3 <- fit_ns()
  
  results <- Filter(Negate(is.null), list(r1, r2, r3))
  if (length(results) == 0) return(NULL)
  
  spatial_out <- data.frame(
    DGP=dgp_name, Sample=sample_label, Spatial_Cfg=spatial_label,
    Rep=rep_id, Region=1:q, True_Eff=spatial_eff_true)
  
  list(
    coef    = dplyr::bind_rows(lapply(results, `[[`, "coef")),
    scalar  = dplyr::bind_rows(lapply(results, `[[`, "scalar")),
    spatial = spatial_out
  )
}

# ==============================================================================
# 6. EXECUTION LOOP
# ==============================================================================

coef_file    <- "05_results/simulation/sim_coef_results.csv"
scalar_file  <- "05_results/simulation/sim_scalar_results.csv"
spatial_file <- "05_results/simulation/sim_spatial_effects.csv"

dgp_phi_map <- c("1"=20, "2"=20, "3"=5)

for (dgp_scen in SCENARIO_SET) {
  dgp_name <- dgp_labels[as.character(dgp_scen)]
  phi_prec <- dgp_phi_map[as.character(dgp_scen)]
  
  for (sp_label in names(SPATIAL_CONFIGS)) {
    sp_cfg <- SPATIAL_CONFIGS[[sp_label]]
    
    for (samp_label in names(SAMPLE_SIZES)) {
      samp_cfg <- SAMPLE_SIZES[[samp_label]]
      
      cat(sprintf("\n===== DGP: %-12s | Spatial: %-6s | Sample: %s =====\n",
                  dgp_name, sp_label, samp_label))
      
      for (rep_i in 1:N_REPS) {
        res <- tryCatch(
          run_iteration(
            rep_id=rep_i, dgp_scenario=dgp_scen,
            sample_label=samp_label, spatial_label=sp_label,
            tau_true=sp_cfg$tau, phi_true=sp_cfg$phi,
            q=samp_cfg$q, obs_per_region=samp_cfg$n,
            phi_prec=phi_prec),
          error=function(e) { cat("  Rep error:", conditionMessage(e), "\n"); NULL })
        
        if (!is.null(res)) {
          readr::write_csv(res$coef,    coef_file,    append=file.exists(coef_file))
          readr::write_csv(res$scalar,  scalar_file,  append=file.exists(scalar_file))
          readr::write_csv(res$spatial, spatial_file, append=file.exists(spatial_file))
        }
      }
    }
  }
}

cat("\n\nAll replications complete. Producing summaries and plots...\n\n")

# ==============================================================================
# 7. SUMMARIES
# ==============================================================================

coef_res    <- readr::read_csv(coef_file,    show_col_types=FALSE)
scalar_res  <- readr::read_csv(scalar_file,  show_col_types=FALSE)

coef_summary <- coef_res %>%
  group_by(Model, DGP, Sample, Spatial_Cfg, Coef, True_Value) %>%
  summarise(
    N_reps    = n(),
    Mean_Bias = mean(Bias,    na.rm=TRUE),
    SD_Bias   = sd(Bias,      na.rm=TRUE),
    RMSE      = sqrt(mean(Bias^2, na.rm=TRUE)),
    Cover90   = mean(Cover90, na.rm=TRUE),
    Cover50   = mean(Cover50, na.rm=TRUE),
    .groups   = "drop")
readr::write_csv(coef_summary, "05_results/simulation/sim_coef_summary.csv")

scalar_summary <- scalar_res %>%
  group_by(Model, DGP, Sample, Spatial_Cfg) %>%
  summarise(
    N_reps       = n(),
    Avg_RMSE     = mean(RMSE,        na.rm=TRUE),
    Avg_Cover90  = mean(Avg_Cover90, na.rm=TRUE),
    Avg_Cover50  = mean(Avg_Cover50, na.rm=TRUE),
    Avg_ELPD     = mean(ELPD,        na.rm=TRUE),
    Avg_MSPR     = mean(MSPR,        na.rm=TRUE),
    Avg_CRPS     = mean(CRPS,        na.rm=TRUE),
    Avg_SpatCor  = mean(Spatial_Cor, na.rm=TRUE),
    Avg_TauBias  = mean(Tau_Bias,    na.rm=TRUE),
    Avg_PhiBias  = mean(Phi_Bias,    na.rm=TRUE),
    Pct_Rhat_Bad = mean(Pct_Rhat_Bad,na.rm=TRUE),
    Pct_ESS_Bad  = mean(Pct_ESS_Bad, na.rm=TRUE),
    Avg_Wall_Sec = mean(Wall_Sec,    na.rm=TRUE),
    .groups="drop")
readr::write_csv(scalar_summary, "05_results/simulation/sim_scalar_summary.csv")

cat("Summary tables saved. Primary scenario snapshot:\n")
print(scalar_summary %>%
        filter(Sample==PRIMARY_SAMPLE, Spatial_Cfg==PRIMARY_SPATIAL) %>%
        select(Model, DGP, Avg_RMSE, Avg_Cover90, Avg_MSPR, Avg_CRPS, Avg_SpatCor),
      width=Inf)

# ==============================================================================
# 8. PLOTS
# ==============================================================================

model_colours <- c(
  "Spatial_Simplex"    = "#2c7bb6",
  "Spatial_Beta"       = "#d7191c",
  "NonSpatial_Simplex" = "#1a9641")

theme_sim <- theme_minimal(base_size=12) +
  theme(plot.title=element_text(face="bold", size=13),
        plot.subtitle=element_text(colour="grey40", size=10),
        strip.text=element_text(face="bold"),
        legend.position="bottom")

key_coefs <- c("armTV","armDFF","armTV_DFF",
               "travel_30_60","travel_gt60",
               "educ_primary","educ_secondary","educ_tertiary",
               "asset_quintile","stateOyo")

primary_coef   <- coef_res   %>% filter(Sample==PRIMARY_SAMPLE, Spatial_Cfg==PRIMARY_SPATIAL)
primary_scalar <- scalar_res %>% filter(Sample==PRIMARY_SAMPLE, Spatial_Cfg==PRIMARY_SPATIAL)

# Plot 1: Bias violin per key coefficient
cat("Plot 1: Bias violin...\n")
p1 <- primary_coef %>%
  filter(Coef %in% key_coefs, DGP=="Simplex") %>%
  mutate(Coef=factor(Coef, levels=rev(key_coefs))) %>%
  ggplot(aes(x=Bias, y=Coef, fill=Model, colour=Model)) +
  geom_violin(alpha=0.35, position=position_dodge(0.8)) +
  geom_boxplot(width=0.12, outlier.size=0.3, fill="white", alpha=0.7,
               position=position_dodge(0.8)) +
  geom_vline(xintercept=0, linetype="dashed", colour="grey30") +
  scale_fill_manual(values=model_colours) +
  scale_colour_manual(values=model_colours) +
  theme_sim +
  labs(title="Bias Distribution by Coefficient",
       subtitle="Simplex DGP | Medium sample | Strong spatial dependence",
       x="Bias (posterior mean − true value)", y=NULL)
ggsave("05_results/simulation/plot_01_bias_violin.png", p1,
       width=10, height=7, dpi=200)

# Plot 2: Coverage heatmap
cat("Plot 2: Coverage heatmap...\n")
p2 <- coef_summary %>%
  filter(Sample==PRIMARY_SAMPLE, Spatial_Cfg==PRIMARY_SPATIAL,
         Coef %in% key_coefs) %>%
  mutate(Coef=factor(Coef, levels=key_coefs)) %>%
  ggplot(aes(x=Model, y=Coef, fill=Cover90)) +
  geom_tile(colour="white", linewidth=0.5) +
  geom_text(aes(label=sprintf("%.2f", Cover90)), size=3, colour="grey10") +
  scale_fill_gradient2(low="firebrick", mid="lightyellow", high="steelblue",
                       midpoint=0.90, limits=c(0.70,1.00),
                       name="Coverage\n(90% CI)") +
  facet_wrap(~DGP) +
  theme_sim +
  theme(axis.text.x=element_text(angle=30, hjust=1)) +
  labs(title="Per-Coefficient Coverage of 90% Credible Intervals",
       subtitle="Target = 0.90 | Red = under-covered, Blue = over-covered",
       x=NULL, y=NULL)
ggsave("05_results/simulation/plot_02_coverage_heatmap.png", p2,
       width=11, height=7, dpi=200)

# Plot 3: Calibration curve (empirical vs nominal coverage)
cat("Plot 3: Calibration curve...\n")
cal_dat <- primary_coef %>%
  filter(DGP=="Simplex") %>%
  group_by(Model) %>%
  summarise(Cover50=mean(Cover50, na.rm=TRUE),
            Cover90=mean(Cover90, na.rm=TRUE), .groups="drop") %>%
  pivot_longer(c(Cover50,Cover90), names_to="Nominal", values_to="Empirical") %>%
  mutate(Nominal_val=ifelse(Nominal=="Cover50", 0.50, 0.90))

p3 <- ggplot(cal_dat, aes(x=Nominal_val, y=Empirical,
                          colour=Model, shape=Model)) +
  geom_abline(intercept=0, slope=1, linetype="dashed", colour="grey50") +
  geom_line(linewidth=0.9) + geom_point(size=4) +
  scale_x_continuous(limits=c(0.4,1.0), labels=scales::percent) +
  scale_y_continuous(limits=c(0.4,1.0), labels=scales::percent) +
  scale_colour_manual(values=model_colours) +
  scale_shape_manual(values=c(16,17,15)) +
  theme_sim +
  labs(title="Calibration: Empirical vs Nominal Coverage",
       subtitle="Points on the diagonal = perfectly calibrated posteriors",
       x="Nominal coverage level", y="Empirical coverage")
ggsave("05_results/simulation/plot_03_coverage_calibration.png", p3,
       width=7, height=6, dpi=200)

# Plot 4: Spatial recovery
cat("Plot 4: Spatial recovery...\n")
p4 <- primary_scalar %>%
  filter(Model %in% c("Spatial_Simplex","Spatial_Beta"),
         !is.na(Spatial_Cor)) %>%
  ggplot(aes(x=DGP, y=Spatial_Cor, fill=Model)) +
  geom_boxplot(alpha=0.7, outlier.size=0.5) +
  geom_hline(yintercept=1, linetype="dashed", colour="grey30") +
  scale_fill_manual(values=model_colours) +
  theme_sim +
  labs(title="Spatial Effect Recovery",
       subtitle="Correlation: true spatial effects vs posterior mean per ward",
       x="DGP scenario", y="Pearson correlation (higher = better)")
ggsave("05_results/simulation/plot_04_spatial_recovery.png", p4,
       width=9, height=5, dpi=200)

# Plot 5: MSPR across sample sizes (log scale)
cat("Plot 5: MSPR...\n")
p5 <- scalar_res %>%
  filter(Spatial_Cfg==PRIMARY_SPATIAL) %>%
  ggplot(aes(x=Model, y=MSPR, fill=Model)) +
  geom_boxplot(alpha=0.7, outlier.size=0.3) +
  scale_fill_manual(values=model_colours) +
  scale_y_log10() +
  facet_grid(Sample~DGP) +
  theme_sim +
  theme(axis.text.x=element_text(angle=30, hjust=1)) +
  labs(title="Out-of-Sample Prediction Error (MSPR)",
       subtitle="Log scale | Rows = sample size | Columns = DGP",
       x=NULL, y="MSPR (log scale, lower = better)")
ggsave("05_results/simulation/plot_05_mspr_boxplot.png", p5,
       width=11, height=9, dpi=200)

# Plot 6: RMSE by spatial dependence strength
cat("Plot 6: RMSE by scenario...\n")
p6 <- scalar_res %>%
  ggplot(aes(x=tau_true, y=RMSE, colour=Model, group=Model)) +
  stat_summary(fun=mean, geom="line",  linewidth=0.9) +
  stat_summary(fun=mean, geom="point", size=2.5) +
  stat_summary(fun.data=mean_se, geom="errorbar", width=0.02) +
  scale_colour_manual(values=model_colours) +
  facet_grid(Sample~DGP) +
  theme_sim +
  labs(title="Coefficient RMSE by Spatial Dependence Strength",
       subtitle="x-axis: true tau (0=none, 0.30=weak, 0.80=strong)",
       x="True spatial scale (tau)", y="RMSE of posterior means")
ggsave("05_results/simulation/plot_06_rmse_by_scenario.png", p6,
       width=11, height=9, dpi=200)

# Plot 7: Hyperparameter recovery
cat("Plot 7: Hyperparameter recovery...\n")
p7 <- scalar_res %>%
  filter(Model %in% c("Spatial_Simplex","Spatial_Beta"),
         Sample==PRIMARY_SAMPLE, !is.na(Tau_Est)) %>%
  select(Model, DGP, tau_true, Tau_Est, Phi_Est) %>%
  pivot_longer(c(Tau_Est, Phi_Est), names_to="Param", values_to="Est") %>%
  mutate(True_Val=ifelse(Param=="Tau_Est", tau_true, 0.70)) %>%
  ggplot(aes(x=factor(tau_true), y=Est, fill=Model)) +
  geom_boxplot(alpha=0.7, outlier.size=0.3) +
  geom_point(aes(y=True_Val), shape=4, size=3, colour="black",
             position=position_dodge(0.75)) +
  scale_fill_manual(values=model_colours) +
  facet_grid(Param~DGP, scales="free_y",
             labeller=labeller(Param=c(Tau_Est="tau (scale)",
                                       Phi_Est="phi (mixing)"))) +
  theme_sim +
  labs(title="BYM2 Hyperparameter Recovery",
       subtitle="X = true value | Boxes = posterior means across replicates",
       x="True tau", y="Posterior mean estimate")
ggsave("05_results/simulation/plot_07_hyperpar_recovery.png", p7,
       width=11, height=7, dpi=200)

# Plot 8: MCMC diagnostics
cat("Plot 8: MCMC diagnostics...\n")
p8 <- scalar_res %>%
  filter(Model %in% c("Spatial_Simplex","Spatial_Beta"),
         Sample==PRIMARY_SAMPLE) %>%
  select(Model, DGP, Spatial_Cfg, Pct_Rhat_Bad, Pct_ESS_Bad) %>%
  pivot_longer(c(Pct_Rhat_Bad,Pct_ESS_Bad), names_to="Diag", values_to="Pct") %>%
  mutate(Diag=recode(Diag,
                     Pct_Rhat_Bad="% params: Rhat > 1.05",
                     Pct_ESS_Bad ="% params: ESS < 400")) %>%
  ggplot(aes(x=Model, y=Pct, fill=Model)) +
  geom_boxplot(alpha=0.7, outlier.size=0.3) +
  geom_hline(yintercept=5, linetype="dashed", colour="red") +
  scale_fill_manual(values=model_colours) +
  facet_grid(Diag~DGP, scales="free_y") +
  theme_sim +
  theme(axis.text.x=element_text(angle=30, hjust=1)) +
  labs(title="MCMC Convergence Diagnostics Across Replicates",
       subtitle="Red line = 5% concern threshold",
       x=NULL, y="% of parameters flagged")
ggsave("05_results/simulation/plot_08_mcmc_diagnostics.png", p8,
       width=11, height=7, dpi=200)

# Plot 9: Computational cost
cat("Plot 9: Compute time...\n")
p9 <- scalar_res %>%
  filter(!is.na(Wall_Sec)) %>%
  ggplot(aes(x=Sample, y=Wall_Sec/60, fill=Model)) +
  geom_boxplot(alpha=0.7, outlier.size=0.3) +
  scale_fill_manual(values=model_colours) +
  facet_wrap(~DGP) +
  theme_sim +
  labs(title="Computational Cost per Model Fit",
       subtitle="Demonstrates feasibility at real-data scale",
       x="Sample size configuration", y="Wall-clock time (minutes)")
ggsave("05_results/simulation/plot_09_compute_time.png", p9,
       width=10, height=5, dpi=200)

cat("\n====== All outputs saved to 05_results/simulation/ ======\n")
cat("====== 03_sim_studies.r complete ======\n")