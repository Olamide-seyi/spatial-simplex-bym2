# ==============================================================================
# FILE: 04_R/03f_neutral_sim_core.r
# PURPOSE: NEUTRAL simulation study — tests fundamental statistical properties
#          of the spatial simplex model independent of any specific application
#
# DESIGN PHILOSOPHY:
#   A neutral simulation uses generic, application-free covariates so that
#   conclusions about model performance generalise beyond any single dataset.
#   This is the standard approach in methods papers (Ferrari & Cribari-Neto
#   2004, Zhang et al. 2016, Morris et al. 2019).
#
#   Contrast with 03a_sim_core.r (applied simulation) which uses 20
#   CRT-specific covariates mirroring the Oyo/Kwara immunisation context.
#
# COVARIATES (4 generic predictors — no application context):
#   x1 ~ N(0, 1)          continuous
#   x2 ~ Bernoulli(0.5)   binary
#   x3 ~ Uniform(0, 1)    continuous
#   x4 ~ N(0, 1)          continuous
#
# TRUE COEFFICIENTS:
#   intercept =  0.00  (centred — cleaner recovery assessment)
#   x1        =  0.50  (moderate positive)
#   x2        = -0.30  (moderate negative)
#   x3        =  0.40  (moderate positive)
#   x4        =  0.20  (small positive)
#
# DESIGN (fully crossed):
#   Models  : Spatial Simplex, Spatial Beta, Non-spatial Simplex
#   DGP     : 1=Simplex, 2=Beta mild (phi=20), 3=Beta severe (phi=5)
#   Spatial : Weak (tau=0.30), Strong (tau=0.80)
#   Sample  : Small (q=30,n=8), Medium (q=50,n=10), Large (q=100,n=12)
#   Reps    : 100 per cell
#
# WHY THIS IS FASTER THAN THE APPLIED SIMULATION:
#   4 covariates vs 20 — smaller design matrix, faster Stan gradients
#   No complex categorical sampling (education, religion, travel time)
#   Estimated ~5-8 min per rep vs ~25 min for applied simulation
#   Full run: ~4-5 days on one laptop vs weeks for applied simulation
#
# OUTPUTS (05_results/simulation/neutral/):
#   neutral_coef_results_dgp[1/2/3].csv
#   neutral_scalar_results_dgp[1/2/3].csv
#   neutral_spatial_effects_dgp[1/2/3].csv
#
# TO RUN:
#   source("04_R/03g_neutral_run_dgp1.r")   <- Laptop 1
#   source("04_R/03h_neutral_run_dgp2.r")   <- Laptop 2
#   source("04_R/03i_neutral_run_dgp3.r")   <- Laptop 3 or after DGP2
#
# TO COMBINE:
#   source("04_R/03j_neutral_combine_plot.r")
# ==============================================================================

suppressPackageStartupMessages({
  library(cmdstanr)
  library(Matrix)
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
# CONFIGURATION
# ==============================================================================
N_REPS  <- 100   # Full publication run
WARMUP  <- 2000
ITER    <- 2000
CHAINS  <- 4

SAMPLE_SIZES <- list(
  Small  = list(q = 30,  n = 8),    # N = 240
  Medium = list(q = 50,  n = 10),   # N = 500  — primary
  Large  = list(q = 100, n = 12)    # N = 1200
)

SPATIAL_CONFIGS <- list(
  Weak   = list(tau = 0.30, phi = 0.70),
  Strong = list(tau = 0.80, phi = 0.70)
)

PRIMARY_SAMPLE  <- "Medium"
PRIMARY_SPATIAL <- "Strong"

dgp_labels  <- c("1"="Simplex", "2"="Beta_Mild", "3"="Beta_Severe")
dgp_phi_map <- c("1"=20, "2"=20, "3"=5)

# True regression coefficients — generic, no application context
# These are the SAME across all DGP scenarios (only the outcome distribution changes)
BETA_TRUE_NEUTRAL <- c(
  "(Intercept)" =  0.00,   # centred intercept
  "x1"          =  0.50,   # continuous N(0,1) — moderate positive
  "x2"          = -0.30,   # binary Bernoulli(0.5) — moderate negative
  "x3"          =  0.40,   # continuous Uniform(0,1) — moderate positive
  "x4"          =  0.20    # continuous N(0,1) — small positive
)

SIGMA2_TRUE <- 0.80   # simplex dispersion (same as applied simulation)

if (N_REPS < 10) {
  cat("⚠️  WARNING: N_REPS =", N_REPS, "— TEST run\n\n")
} else {
  cat("🚀 NEUTRAL SIMULATION: N_REPS =", N_REPS, "\n\n")
}

# ==============================================================================
# DATA-GENERATING FUNCTIONS (same as applied simulation)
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
# NEUTRAL DATASET GENERATOR
# ==============================================================================

make_neutral_dataset <- function(q, obs_per_region, tau_true, phi_true,
                                 dgp_scenario, phi_prec=20) {
  N <- q * obs_per_region
  
  # --- Spatial structure (identical to applied simulation) ---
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
  
  # --- Region-level ID only (no application-specific variables) ---
  regions_df <- data.frame(
    region_id   = 1:q,
    spatial_eff = spatial_eff
  )
  
  # --- Observation-level: 4 generic covariates ---
  # x1, x4: continuous N(0,1) — drawn independently per observation
  # x2: binary Bernoulli(0.5) — drawn independently per observation
  # x3: continuous Uniform(0,1) — drawn independently per observation
  # No spatial structure in the covariates — this is deliberate and key
  # It means spatial confounding cannot occur and tau is cleanly identified
  df <- data.frame(
    obs_id    = 1:N,
    region_id = rep(1:q, each=obs_per_region)
  ) %>%
    left_join(regions_df, by="region_id") %>%
    mutate(
      x1 = rnorm(N,   mean=0, sd=1),      # continuous
      x2 = rbinom(N,  1, prob=0.5),        # binary
      x3 = runif(N,   min=0, max=1),       # continuous uniform
      x4 = rnorm(N,   mean=0, sd=1)        # continuous
    )
  
  # --- Design matrix: intercept + 4 generic covariates ---
  X <- model.matrix(~ 1 + x1 + x2 + x3 + x4, data=df)
  Z <- model.matrix(~ 1, data=df)
  
  # Verify column names match BETA_TRUE_NEUTRAL
  stopifnot(all(colnames(X) == names(BETA_TRUE_NEUTRAL)))
  beta_true <- BETA_TRUE_NEUTRAL
  
  # --- Generate outcome ---
  mu_true <- plogis(as.numeric(X %*% beta_true) + df$spatial_eff)
  
  y_raw <- switch(as.character(dgp_scenario),
                  "1" = rsimplex_true(N, mu_true, rep(SIGMA2_TRUE, N)),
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

run_neutral_iteration <- function(rep_id, dgp_scenario, sample_label,
                                  spatial_label, tau_true, phi_true,
                                  q, obs_per_region, phi_prec=20) {
  
  # Deterministic seed — reproducible across sessions
  # Offset by 9000 to avoid seed collision with applied simulation
  set.seed(rep_id * 1000 + dgp_scenario + 9000)
  
  dgp_name <- dgp_labels[as.character(dgp_scenario)]
  cat(sprintf("  Rep %03d | DGP: %-12s | Sample: %-6s | Spatial: %s\n",
              rep_id, dgp_name, sample_label, spatial_label))
  
  dat <- tryCatch(
    make_neutral_dataset(q, obs_per_region, tau_true, phi_true,
                         dgp_scenario, phi_prec),
    error=function(e) { cat("  Data gen error:", conditionMessage(e), "\n"); NULL })
  if (is.null(dat)) return(NULL)
  
  df           <- dat$df
  X            <- dat$X; Z <- dat$Z; Q_adj <- dat$Q_adj
  beta_true    <- dat$beta_true
  spatial_true <- dat$spatial_eff
  N            <- dat$N
  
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
                 adapt_delta=0.95, max_treedepth=12,
                 refresh=0, show_messages=TRUE),
      error=function(e) {
        cat(sprintf("    [%s] Stan error: %s\n", model_name, conditionMessage(e)))
        NULL })
    t_info <- tictoc::toc(quiet=TRUE); elapsed <- t_info$toc - t_info$tic
    if (is.null(fit)) return(NULL)
    
    bsumm    <- fit$summary("beta", mean,
                            ~quantile(.x, probs=c(0.05,0.25,0.75,0.95)))
    bias_vec <- bsumm$mean - beta_true
    cov90    <- as.integer(beta_true >= bsumm$`5%`  & beta_true <= bsumm$`95%`)
    cov50    <- as.integer(beta_true >= bsumm$`25%` & beta_true <= bsumm$`75%`)
    
    sp_mean <- fit$summary("spatial_effect")$mean
    sp_cor  <- if (tau_true > 0) cor(spatial_true, sp_mean) else NA_real_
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
      RMSE=sqrt(mean(bias_vec^2)), Avg_Cover90=mean(cov90),
      Avg_Cover50=mean(cov50),
      ELPD=loo_val, MSPR=mspr, CRPS=crps_val,
      Spatial_Cor=sp_cor, Tau_Est=tau_est, Phi_Est=phi_est,
      Tau_Bias=tau_est-tau_true, Phi_Bias=phi_est-phi_true,
      Pct_Rhat_Bad=pct_rhat, Pct_ESS_Bad=pct_ess,
      Wall_Sec=as.numeric(elapsed))
    
    list(coef=coef_rows, scalar=scalar_row)
  }
  
  # ---- Non-spatial simplex via gamlss ----
  # ---- Non-spatial simplex via gamlss ----
  fit_ns <- function(df, train_idx, test_idx) {
    tictoc::tic(quiet=TRUE)
    # THE FIX: Use <<- to temporarily push the data to the Global Environment
    # This completely bypasses the gamlss scoping bug.
    train_df_global <<- df[train_idx, ]
    test_df_global  <<- df[test_idx,  ]
    fit_g <- tryCatch(
      gamlss::gamlss(
        formula       = y ~ x1 + x2 + x3 + x4,
        sigma.formula = ~1,
        family        = gamlss.dist::SIMPLEX(mu.link="logit", sigma.link="log"),
        data          = train_df_global,  # Points to the global object
        control       = gamlss::gamlss.control(trace=FALSE, n.cyc=100)),
      error=function(e) {
        cat("    gamlss error:", conditionMessage(e), "\n"); NULL })
    t_info <- tictoc::toc(quiet=TRUE); elapsed <- t_info$toc - t_info$tic
    if (is.null(fit_g)) {
      # Cleanup if it fails
      suppressWarnings(rm(list = c("train_df_global", "test_df_global"), envir = .GlobalEnv))
      return(NULL)
    }
    coef_g    <- coef(fit_g)
    coef_vals <- setNames(rep(NA_real_, length(beta_true)), names(beta_true))
    matched   <- intersect(names(coef_g), names(beta_true))
    coef_vals[matched] <- coef_g[matched]
    # vcov will now find train_df_global successfully
    se_g <- tryCatch(
      sqrt(diag(vcov(fit_g))),
      error=function(e) {
        cat("    gamlss vcov error:", conditionMessage(e), "\n"); NULL })
    lo90 <- if (!is.null(se_g) && length(se_g)==length(coef_vals))
      coef_vals - 1.645*se_g else rep(NA_real_, length(beta_true))
    hi90 <- if (!is.null(se_g) && length(se_g)==length(coef_vals))
      coef_vals + 1.645*se_g else rep(NA_real_, length(beta_true))
    bias  <- coef_vals - beta_true
    cov90 <- as.integer(beta_true >= lo90 & beta_true <= hi90)
    # predict will now find test_df_global successfully
    mu_pred <- tryCatch(
      predict(fit_g, newdata=test_df_global, type="response", what="mu"), 
      error=function(e) {
        cat("    gamlss predict error:", conditionMessage(e), "\n")
        rep(NA_real_, length(test_idx)) })
    mspr_ns <- if (all(is.na(mu_pred))) NA_real_ else
      mean((mu_pred - test_df_global$y)^2, na.rm=TRUE)
    coef_rows <- data.frame(
      Model="NonSpatial_Simplex", DGP=dgp_name, Sample=sample_label,
      Spatial_Cfg=spatial_label, tau_true=tau_true, Rep=rep_id,
      Coef=names(beta_true), True_Value=as.numeric(beta_true),
      Post_Mean=as.numeric(coef_vals), Bias=as.numeric(bias),
      CI90_Lo=lo90, CI90_Hi=hi90, Cover90=cov90, Cover50=NA_integer_)
    scalar_row <- data.frame(
      Model="NonSpatial_Simplex", DGP=dgp_name, Sample=sample_label,
      Spatial_Cfg=spatial_label, tau_true=tau_true, Rep=rep_id,
      RMSE=sqrt(mean(bias^2, na.rm=TRUE)),
      Avg_Cover90=mean(cov90, na.rm=TRUE),
      Avg_Cover50=NA_real_, ELPD=NA_real_, MSPR=mspr_ns, CRPS=NA_real_,
      Spatial_Cor=NA_real_, Tau_Est=NA_real_, Phi_Est=NA_real_,
      Tau_Bias=NA_real_, Phi_Bias=NA_real_,
      Pct_Rhat_Bad=NA_real_, Pct_ESS_Bad=NA_real_,
      Wall_Sec=as.numeric(elapsed))
    # THE CLEANUP: Remove the temporary global variables
    suppressWarnings(rm(list = c("train_df_global", "test_df_global"), envir = .GlobalEnv))
    list(coef=coef_rows, scalar=scalar_row)
  }
  
  r1 <- fit_spatial(mod_sp_simplex, "Spatial_Simplex")
  r2 <- fit_spatial(mod_sp_beta,    "Spatial_Beta")
  r3 <- fit_ns(df, train_idx, test_idx)
  
  results <- Filter(Negate(is.null), list(r1, r2, r3))
  if (length(results)==0) return(NULL)
  
  spatial_out <- data.frame(
    DGP=dgp_name, Sample=sample_label, Spatial_Cfg=spatial_label,
    Rep=rep_id, Region=1:q, True_Eff=spatial_true)
  
  list(
    coef    = dplyr::bind_rows(lapply(results, `[[`, "coef")),
    scalar  = dplyr::bind_rows(lapply(results, `[[`, "scalar")),
    spatial = spatial_out
  )
}

# ==============================================================================
# EXECUTION FUNCTION
# ==============================================================================

run_neutral_simulation <- function(SCENARIO_SET, output_suffix) {
  
  # Separate output folder to keep neutral and applied results distinct
  dir.create("05_results/simulation/neutral", showWarnings=FALSE)
  
  coef_file    <- sprintf("05_results/simulation/neutral/neutral_coef_%s.csv",    output_suffix)
  scalar_file  <- sprintf("05_results/simulation/neutral/neutral_scalar_%s.csv",  output_suffix)
  spatial_file <- sprintf("05_results/simulation/neutral/neutral_spatial_%s.csv", output_suffix)
  
  cat(sprintf("\n====== NEUTRAL SIM: DGP %s ======\n",
              paste(dgp_labels[as.character(SCENARIO_SET)], collapse=", ")))
  cat(sprintf("Output: %s\n\n", output_suffix))
  
  total_reps <- length(SCENARIO_SET) * length(SPATIAL_CONFIGS) *
    length(SAMPLE_SIZES) * N_REPS
  # Count already completed reps across all scenario cells
  already_done <- 0
  if (file.exists(scalar_file)) {
    already_done <- readr::read_csv(scalar_file, show_col_types=FALSE) %>%
      dplyr::filter(Model=="Spatial_Simplex") %>%
      dplyr::pull(Rep) %>% length()
  }
  completed  <- already_done
  start_time <- Sys.time()
  cat(sprintf("  Already completed: %d/%d reps\n  Resuming...\n\n",
              already_done, total_reps))
  
  for (dgp_scen in SCENARIO_SET) {
    dgp_name <- dgp_labels[as.character(dgp_scen)]
    phi_prec <- dgp_phi_map[as.character(dgp_scen)]
    
    for (sp_label in names(SPATIAL_CONFIGS)) {
      sp_cfg <- SPATIAL_CONFIGS[[sp_label]]
      
      for (samp_label in names(SAMPLE_SIZES)) {
        samp_cfg <- SAMPLE_SIZES[[samp_label]]
        
        cat(sprintf("\n===== DGP: %-12s | Spatial: %-6s | Sample: %s =====\n",
                    dgp_name, sp_label, samp_label))
        
        # Auto-resume: detect completed reps
        start_rep <- 1
        if (file.exists(scalar_file)) {
          done <- readr::read_csv(scalar_file, show_col_types=FALSE) %>%
            dplyr::filter(DGP==dgp_name, Sample==samp_label,
                          Spatial_Cfg==sp_label, Model=="Spatial_Simplex") %>%
            dplyr::pull(Rep) %>% unique()
          if (length(done) > 0) {
            start_rep <- max(done) + 1
            cat(sprintf("  Resuming from rep %d (%d already done)\n",
                        start_rep, length(done)))
          }
        }
        # Skip scenario entirely if already complete
        if (start_rep > N_REPS) {
          cat(sprintf("  ✅ All %d reps complete — skipping\n", N_REPS))
          next
        }
        for (rep_i in start_rep:N_REPS) {
          res <- tryCatch(
            run_neutral_iteration(
              rep_id=rep_i, dgp_scenario=dgp_scen,
              sample_label=samp_label, spatial_label=sp_label,
              tau_true=sp_cfg$tau, phi_true=sp_cfg$phi,
              q=samp_cfg$q, obs_per_region=samp_cfg$n,
              phi_prec=phi_prec),
            error=function(e) {
              cat("  Rep error:", conditionMessage(e), "\n"); NULL })
          
          if (!is.null(res)) {
            readr::write_csv(res$coef,    coef_file,
                             append=file.exists(coef_file))
            readr::write_csv(res$scalar,  scalar_file,
                             append=file.exists(scalar_file))
            readr::write_csv(res$spatial, spatial_file,
                             append=file.exists(spatial_file))
          }
          
          completed <- completed + 1
          elapsed   <- max(as.numeric(difftime(Sys.time(),
                                               start_time, units="hours")), 1e-6)
          rate      <- completed / elapsed
          remaining <- (total_reps - completed) / rate
          cat(sprintf("    Progress: %d/%d | Elapsed: %.1fh | Remaining: %.1fh\n",
                      completed, total_reps, elapsed, remaining))
        }
      }
    }
  }
  
  cat(sprintf("\n\nNeutral simulation %s complete.\n", output_suffix))
  cat("Results in 05_results/simulation/neutral/\n")
  cat("Run 03j_neutral_combine_plot.r when all DGPs are done.\n\n")
}

cat("Neutral simulation core loaded. Ready to run.\n")