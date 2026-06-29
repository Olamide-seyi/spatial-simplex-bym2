# ==============================================================================
# FILE: 04_R/03a_sim_core.r
# PURPOSE: Core functions for the simulation study — sourced by all launchers
#          DO NOT run this file directly. Run one of:
#            03b_run_dgp1_simplex.r   (Laptop 1 — your MacBook)
#            03c_run_dgp2_beta_mild.r (Laptop 2)
#            03d_run_dgp3_beta_severe.r (Laptop 3, or run after DGP2 on Laptop 2)
#
# DESIGN:
#   Each launcher runs one DGP scenario across all spatial configs and sample
#   sizes. Results are written to CSV with identical column structure so they
#   can be combined at the end with a single rbind() call.
#
# TO COMBINE RESULTS AFTER ALL LAPTOPS FINISH:
#   source("04_R/03e_combine_and_plot.r")
# ==============================================================================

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
  library(scoringRules)
  library(tictoc)
})

# ==============================================================================
# SHARED CONFIGURATION (same on all laptops)
# ==============================================================================
# ==============================================================
# TRIAL RUN CONFIG — PC prior test (2 reps, Medium, Strong only)
# Change back to N_REPS=100, CHAINS=4 after trial confirms clean
# ==============================================================
N_REPS  <- 2     # TRIAL: 2 reps only
WARMUP  <- 2000
ITER    <- 2000
CHAINS  <- 2     # TRIAL: 2 chains to speed up

# Dropped 'Small' due to strict unidentifiability of BYM2 on Q=30 graphs
SAMPLE_SIZES <- list(
  # Small  = list(q = 30,  n = 8),
  Medium = list(q = 50,  n = 10)  # TRIAL: Medium only
  # Large  = list(q = 100, n = 12)  # Add back after trial
)

SPATIAL_CONFIGS <- list(
  # Weak   = list(tau = 0.30, phi = 0.70),  # Dropped due to strict unidentifiability
  Strong = list(tau = 0.80, phi = 0.70)
)

PRIMARY_SAMPLE  <- "Medium"
PRIMARY_SPATIAL <- "Strong"

dgp_labels  <- c("1"="Simplex", "2"="Beta_Mild", "3"="Beta_Severe")
dgp_phi_map <- c("1"=20, "2"=20, "3"=5)

# Safety guard
if (N_REPS < 10) {
  cat("⚠️  WARNING: N_REPS =", N_REPS, "— this is a TEST run, not the full publication run.\n")
} else {
  cat("🚀 FULL PUBLICATION RUN INITIALISED: N_REPS =", N_REPS, "\n")
}

# ==============================================================================
# DATA-GENERATING FUNCTIONS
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
    grid  <- seq(0.001, 0.999, length.out=500)
    max_d <- max(sapply(grid, dsimplex_val)) * 1.1
    found <- FALSE; att <- 0L
    while (!found) {
      prop <- runif(1)
      if (runif(1) < dsimplex_val(prop)/max_d) { y_out[i] <- prop; found <- TRUE }
      att <- att + 1L
      if (att %% 500L == 0L) max_d <- max_d * 1.5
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
# DATASET GENERATOR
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
# SINGLE-REPLICATE FUNCTION
# ==============================================================================

run_iteration <- function(rep_id, dgp_scenario, sample_label, spatial_label,
                          tau_true, phi_true, q, obs_per_region, phi_prec=20) {
  
  # Deterministic seed per replicate — ensures full reproducibility
  set.seed(rep_id * 1000 + dgp_scenario)
  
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
    
    fit_spatial <- function(mod, model_name) {
      tictoc::tic(quiet=TRUE)
      fit <- tryCatch(
        mod$sample(data=stan_data, chains=CHAINS, parallel_chains=CHAINS,
                   iter_warmup=WARMUP, iter_sampling=ITER,
                   adapt_delta=0.97, 
                   max_treedepth=12,  # Lowered from 15 to prevent 6-hour CPU stalls
                   init=0,            # Forces sensible starting values to avoid 'inf'
                   refresh=0, show_messages=FALSE),
        error=function(e) {
          cat(sprintf("    [%s] Stan error: %s\n", model_name, conditionMessage(e)))
          NULL })
      t_info <- tictoc::toc(quiet=TRUE); elapsed <- t_info$toc - t_info$tic
      if (is.null(fit)) return(NULL)
    
    
    bsumm    <- fit$summary("beta", mean, ~quantile(.x, probs=c(0.05,0.25,0.75,0.95)))
    bias_vec <- bsumm$mean - beta_true
    cov90    <- as.integer(beta_true >= bsumm$`5%`  & beta_true <= bsumm$`95%`)
    cov50    <- as.integer(beta_true >= bsumm$`25%` & beta_true <= bsumm$`75%`)
    
    sp_mean <- fit$summary("spatial_effect")$mean
    sp_cor  <- if (tau_true > 0) cor(spatial_eff_true, sp_mean) else NA_real_
    tau_est <- fit$summary("tau")$mean
    phi_est <- fit$summary("phi")$mean
    
    loo_val <- tryCatch(
      fit$loo()$estimates["elpd_loo","Estimate"], error=function(e) NA_real_)
    y_pred_mean  <- fit$summary("y_pred")$mean
    mspr         <- mean((y_pred_mean - df$y[test_idx])^2)
    y_pred_draws <- fit$draws("y_pred", format="matrix")
    crps_val     <- tryCatch(
      mean(scoringRules::crps_sample(df$y[test_idx], t(y_pred_draws))),
      error=function(e) NA_real_)
    
    dsumm    <- fit$summary()
    pct_rhat <- mean(dsumm$rhat > 1.05,    na.rm=TRUE)*100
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
# EXECUTION FUNCTION — called by each launcher with its own SCENARIO_SET
# ==============================================================================

run_simulation <- function(SCENARIO_SET, output_suffix) {
  # output_suffix: e.g. "dgp1", "dgp2", "dgp3"
  # Each laptop writes to its own CSV files to avoid conflicts
  # All CSVs have identical columns so they combine trivially at the end
  
  coef_file    <- sprintf("05_results/simulation/sim_coef_results_%s.csv",    output_suffix)
  scalar_file  <- sprintf("05_results/simulation/sim_scalar_results_%s.csv",  output_suffix)
  spatial_file <- sprintf("05_results/simulation/sim_spatial_effects_%s.csv", output_suffix)
  
  cat(sprintf("\n====== Running DGP scenario(s): %s ======\n",
              paste(dgp_labels[as.character(SCENARIO_SET)], collapse=", ")))
  cat(sprintf("Output suffix: %s\n", output_suffix))
  cat(sprintf("Results will be saved to:\n  %s\n  %s\n\n", coef_file, scalar_file))
  
  # Progress tracking
  total_reps <- length(SCENARIO_SET) * length(SPATIAL_CONFIGS) *
    length(SAMPLE_SIZES) * N_REPS
  completed  <- 0
  start_time <- Sys.time()
  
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
            error=function(e) {
              cat("  Rep error:", conditionMessage(e), "\n"); NULL })
          
          if (!is.null(res)) {
            readr::write_csv(res$coef,    coef_file,    append=file.exists(coef_file))
            readr::write_csv(res$scalar,  scalar_file,  append=file.exists(scalar_file))
            readr::write_csv(res$spatial, spatial_file, append=file.exists(spatial_file))
          }
          
          # Progress update with time estimate
          completed <- completed + 1
          elapsed   <- max(as.numeric(difftime(Sys.time(), start_time, units="hours")), 1e-6)
          rate      <- completed / elapsed
          remaining <- (total_reps - completed) / rate
          cat(sprintf("    Progress: %d/%d reps | Elapsed: %.1fh | Est. remaining: %.1fh\n",
                      completed, total_reps, elapsed, remaining))
        }
      }
    }
  }
  
  cat(sprintf("\n\nDGP scenario(s) %s complete.\n", output_suffix))
  cat(sprintf("Results saved to 05_results/simulation/ with suffix _%s\n", output_suffix))
  cat("When all laptops are done, run 04_R/03e_combine_and_plot.r\n\n")
}

cat("Core functions loaded. Ready to run.\n")