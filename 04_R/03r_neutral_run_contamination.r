# ==============================================================================
# FILE: 04_R/03r_neutral_run_contamination.r
# PURPOSE: Neutral simulation — OUTLIER CONTAMINATION scenario
#          Run on any available machine
#
# SCIENTIFIC RATIONALE:
#   Real proportion data often contains anomalous observations — wards with
#   data entry errors, extreme one-off events, or boundary violations.
#   This scenario tests whether the spatial simplex model is robust to
#   a realistic level of contamination (5% of observations).
#
#   Two contamination types are run in separate cells:
#
#   TYPE A — Random contamination (5%):
#     5% of observations replaced with Uniform(0,1) draws.
#     Mimics pure random errors or data entry problems.
#     These are completely uninformative outliers.
#
#   TYPE B — Boundary contamination (5%):
#     5% of observations replaced with Beta(0.5, 0.5) draws.
#     Produces a bimodal contaminating distribution pushing values
#     toward 0 and 1. Mimics systematic measurement problems at
#     the boundaries — e.g., wards reported as 0% or 100% coverage
#     when the true coverage is moderate.
#
# DESIGN:
#   DGP1 (Simplex) only — contamination on top of correctly specified data
#   Standard intercept (0.00, mu≈0.50) — isolates contamination effect
#   Medium sample, both spatial configs — targeted sensitivity analysis
#   100 reps per cell
#   Two contamination types = 4 cells total (2 spatial × 2 types)
#
# OUTPUT:
#   05_results/simulation/neutral/neutral_*_contamination_random.csv
#   05_results/simulation/neutral/neutral_*_contamination_boundary.csv
#
# ESTIMATED RUNTIME: ~1 day (only Medium sample)
# ==============================================================================

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
setwd("..")   # move up to project root
system("caffeinate -i", wait=FALSE, ignore.stdout=TRUE, ignore.stderr=TRUE)

source("04_R/03f_neutral_sim_core.r")

# Standard intercept — isolates contamination effect
BETA_TRUE_NEUTRAL <- c(
  "(Intercept)" =  0.00,
  "x1"          =  0.50,
  "x2"          = -0.30,
  "x3"          =  0.40,
  "x4"          =  0.20
)

# Contamination fraction
CONTAM_FRAC <- 0.05   # 5% of observations

# Run only Medium sample for targeted sensitivity analysis
SAMPLE_SIZES <- list(Medium = list(q=50, n=10))

# ==============================================================================
# CONTAMINATION WRAPPER
# Applies contamination on top of the standard DGP1 data generation
# ==============================================================================
apply_contamination <- function(y_raw, contam_type, N) {
  n_contam <- floor(CONTAM_FRAC * N)
  idx <- sample(1:N, size=n_contam, replace=FALSE)

  if (contam_type == "random") {
    # Type A: pure random uniform contamination
    y_raw[idx] <- runif(n_contam, min=0.001, max=0.999)
  } else if (contam_type == "boundary") {
    # Type B: bimodal boundary contamination — Beta(0.5, 0.5)
    # Pushes contaminated obs toward 0 and 1
    y_raw[idx] <- rbeta(n_contam, 0.5, 0.5)
    # Clip to avoid exact 0 or 1
    y_raw[idx] <- pmin(pmax(y_raw[idx], 1e-6), 1-1e-6)
  }

  return(y_raw)
}

# ==============================================================================
# OVERRIDE make_neutral_dataset to inject contamination
# ==============================================================================
make_contaminated_dataset <- function(q, obs_per_region, tau_true, phi_true,
                                      contam_type) {
  N <- q * obs_per_region

  # Spatial structure
  adj_i <- c(1:q, 1:q); adj_j <- c(2:q, 1, q, 1:(q-1))
  W_q   <- Matrix::sparseMatrix(i=adj_i, j=adj_j, x=1, dims=c(q,q))
  diag(W_q) <- 0
  W_q   <- Matrix::drop0((W_q + Matrix::t(W_q)) > 0)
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

  regions_df <- data.frame(region_id=1:q, spatial_eff=spatial_eff)

  df <- data.frame(
    obs_id    = 1:N,
    region_id = rep(1:q, each=obs_per_region)
  ) %>%
    left_join(regions_df, by="region_id") %>%
    mutate(
      x1 = rnorm(N, 0, 1),
      x2 = rbinom(N, 1, 0.5),
      x3 = runif(N, 0, 1),
      x4 = rnorm(N, 0, 1)
    )

  X <- model.matrix(~ 1 + x1 + x2 + x3 + x4, data=df)
  Z <- model.matrix(~ 1, data=df)
  stopifnot(all(colnames(X) == names(BETA_TRUE_NEUTRAL)))

  mu_true <- plogis(as.numeric(X %*% BETA_TRUE_NEUTRAL) + df$spatial_eff)

  # Generate clean simplex data
  y_raw <- rsimplex_true(N, mu_true, rep(SIGMA2_TRUE, N))

  # Apply contamination
  y_raw <- apply_contamination(y_raw, contam_type, N)
  df$y  <- pmin(pmax(y_raw, 1e-6), 1-1e-6)

  list(df=df, X=X, Z=Z, Q_adj=Q_adj,
       beta_true=BETA_TRUE_NEUTRAL, mu_true=mu_true,
       spatial_eff=spatial_eff, N=N, q=q)
}

# ==============================================================================
# RUN BOTH CONTAMINATION TYPES
# ==============================================================================
cat("Compiling Stan models...\n")
mod_sp_simplex <- cmdstan_model("03_stan/spatial_simplex_robust.stan",
                                force_recompile=TRUE)
mod_sp_beta    <- cmdstan_model("03_stan/spatial_beta_robust.stan",
                                force_recompile=TRUE)
cat("Done.\n\n")

for (contam_type in c("random", "boundary")) {

  cat(strrep("=", 50), "\n", sep="")
  cat(sprintf("CONTAMINATION SCENARIO — Type: %s (%.0f%%)\n",
              toupper(contam_type), CONTAM_FRAC*100))
  if (contam_type == "random") {
    cat("  Contaminating distribution: Uniform(0,1)\n")
    cat("  Represents: random data entry errors\n")
  } else {
    cat("  Contaminating distribution: Beta(0.5, 0.5)\n")
    cat("  Represents: boundary measurement problems\n")
  }
  cat(sprintf("N_REPS=%d | WARMUP=%d | ITER=%d | CHAINS=%d\n",
              N_REPS, WARMUP, ITER, CHAINS))
  cat(sprintf("Spatial: %s\n\n",
              paste(names(SPATIAL_CONFIGS), collapse=", ")))
  cat(strrep("=", 50), "\n\n", sep="")

  output_suffix <- paste0("contamination_", contam_type)

  dir.create("05_results/simulation/neutral", showWarnings=FALSE)
  scalar_file  <- sprintf("05_results/simulation/neutral/neutral_scalar_%s.csv",
                          output_suffix)
  coef_file    <- sprintf("05_results/simulation/neutral/neutral_coef_%s.csv",
                          output_suffix)
  spatial_file <- sprintf("05_results/simulation/neutral/neutral_spatial_%s.csv",
                          output_suffix)

  total_reps <- length(SPATIAL_CONFIGS) * N_REPS
  already_done <- 0
  if (file.exists(scalar_file)) {
    already_done <- readr::read_csv(scalar_file, show_col_types=FALSE) %>%
      dplyr::filter(Model=="Spatial_Simplex") %>% nrow()
  }
  completed  <- already_done
  start_time <- Sys.time()

  cat(sprintf("Already completed: %d/%d\n\n", already_done, total_reps))

  for (sp_label in names(SPATIAL_CONFIGS)) {
    sp_cfg   <- SPATIAL_CONFIGS[[sp_label]]
    samp_cfg <- SAMPLE_SIZES[["Medium"]]

    cat(sprintf("===== Contamination: %-8s | Spatial: %s =====\n",
                contam_type, sp_label))

    # Auto-resume
    start_rep <- 1
    if (file.exists(scalar_file)) {
      done_reps <- readr::read_csv(scalar_file, show_col_types=FALSE) %>%
        dplyr::filter(Spatial_Cfg==sp_label, Model=="Spatial_Simplex") %>%
        dplyr::pull(Rep) %>% unique()
      if (length(done_reps) > 0) {
        start_rep <- max(done_reps) + 1
        cat(sprintf("  Resuming from rep %d\n", start_rep))
      }
    }
    if (start_rep > N_REPS) {
      cat("  All reps complete — skipping\n")
      next
    }

    for (rep_i in start_rep:N_REPS) {
      set.seed(rep_i * 1000 + 27000 +
               which(names(SPATIAL_CONFIGS)==sp_label))

      cat(sprintf("  Rep %03d | Contam: %-8s | Spatial: %s\n",
                  rep_i, contam_type, sp_label))

      dat <- tryCatch(
        make_contaminated_dataset(
          q=samp_cfg$q, obs_per_region=samp_cfg$n,
          tau_true=sp_cfg$tau, phi_true=sp_cfg$phi,
          contam_type=contam_type),
        error=function(e) { cat("  Data error:", conditionMessage(e), "\n"); NULL })
      if (is.null(dat)) next

      # Standard run_neutral_iteration structure
      dgp_name <- paste0("Simplex_Contam_", tools::toTitleCase(contam_type))
      df           <- dat$df
      X            <- dat$X; Z <- dat$Z; Q_adj <- dat$Q_adj
      beta_true    <- dat$beta_true
      spatial_true <- dat$spatial_eff
      N            <- dat$N

      test_idx  <- sample(1:N, size=floor(0.15*N))
      train_idx <- setdiff(1:N, test_idx)
      Qt <- as(Matrix::t(Q_adj), "dgCMatrix")

      stan_data <- list(
        N_train=length(train_idx), N_test=length(test_idx), Q_count=samp_cfg$q,
        region_idx_train=df$region_id[train_idx],
        region_idx_test =df$region_id[test_idx],
        P=ncol(X), Kd=ncol(Z),
        y_train=df$y[train_idx], y_test=df$y[test_idx],
        X_train=X[train_idx,,drop=FALSE], X_test=X[test_idx,,drop=FALSE],
        Z_train=Z[train_idx,,drop=FALSE], Z_test=Z[test_idx,,drop=FALSE],
        Q_n=length(Qt@x), Q_x=as.vector(Qt@x),
        Q_v=as.integer(Qt@i+1L), Q_u=as.integer(Qt@p+1L)
      )

      fit_one <- function(mod, model_name) {
        tictoc::tic(quiet=TRUE)
        fit <- tryCatch(
          mod$sample(data=stan_data, chains=CHAINS, parallel_chains=CHAINS,
                     iter_warmup=WARMUP, iter_sampling=ITER,
                     adapt_delta=0.97, max_treedepth=15,
                     refresh=0, show_messages=FALSE),
          error=function(e) NULL)
        t_info <- tictoc::toc(quiet=TRUE)
        elapsed <- t_info$toc - t_info$tic
        if (is.null(fit)) return(NULL)

        bsumm    <- fit$summary("beta", mean,
                                 ~quantile(.x, probs=c(0.05,0.25,0.75,0.95)))
        bias_vec <- bsumm$mean - beta_true
        cov90    <- as.integer(beta_true>=bsumm$`5%` & beta_true<=bsumm$`95%`)
        cov50    <- as.integer(beta_true>=bsumm$`25%` & beta_true<=bsumm$`75%`)
        sp_mean  <- fit$summary("spatial_effect")$mean
        sp_cor   <- cor(spatial_true, sp_mean)
        tau_est  <- fit$summary("tau")$mean
        phi_est  <- fit$summary("phi")$mean
        loo_val  <- tryCatch(
          fit$loo()$estimates["elpd_loo","Estimate"],
          error=function(e) NA_real_)
        y_pred_mean <- fit$summary("y_pred")$mean
        mspr <- mean((y_pred_mean - df$y[test_idx])^2)
        y_pred_draws <- fit$draws("y_pred", format="matrix")
        crps_val <- tryCatch(
          mean(scoringRules::crps_sample(df$y[test_idx], t(y_pred_draws))),
          error=function(e) NA_real_)
        dsumm    <- fit$summary()
        pct_rhat <- mean(dsumm$rhat > 1.05, na.rm=TRUE)*100
        pct_ess  <- mean(dsumm$ess_bulk < 400, na.rm=TRUE)*100

        coef_rows <- data.frame(
          Model=model_name, DGP=dgp_name, Sample="Medium",
          Spatial_Cfg=sp_label, tau_true=sp_cfg$tau, Rep=rep_i,
          Coef=names(beta_true), True_Value=as.numeric(beta_true),
          Post_Mean=bsumm$mean, Bias=as.numeric(bias_vec),
          CI90_Lo=bsumm$`5%`, CI90_Hi=bsumm$`95%`,
          Cover90=cov90, Cover50=cov50)

        scalar_row <- data.frame(
          Model=model_name, DGP=dgp_name, Sample="Medium",
          Spatial_Cfg=sp_label, tau_true=sp_cfg$tau, Rep=rep_i,
          RMSE=sqrt(mean(bias_vec^2)), Avg_Cover90=mean(cov90),
          Avg_Cover50=mean(cov50), ELPD=loo_val,
          MSPR=mspr, CRPS=crps_val,
          Spatial_Cor=sp_cor, Tau_Est=tau_est, Phi_Est=phi_est,
          Tau_Bias=tau_est-sp_cfg$tau, Phi_Bias=phi_est-sp_cfg$phi,
          Pct_Rhat_Bad=pct_rhat, Pct_ESS_Bad=pct_ess,
          Wall_Sec=as.numeric(elapsed))

        list(coef=coef_rows, scalar=scalar_row)
      }

      r1  <- fit_one(mod_sp_simplex, "Spatial_Simplex")
      r2  <- fit_one(mod_sp_beta,    "Spatial_Beta")

      # Non-spatial gamlss
      train_df_global <<- df[train_idx,]
      test_df_global  <<- df[test_idx,]
      fit_g <- tryCatch(
        gamlss::gamlss(
          y ~ x1+x2+x3+x4, sigma.formula=~1,
          family=gamlss.dist::SIMPLEX(mu.link="logit",sigma.link="log"),
          data=train_df_global,
          control=gamlss::gamlss.control(trace=FALSE, n.cyc=100)),
        error=function(e) NULL)
      suppressWarnings(rm(train_df_global, test_df_global, envir=.GlobalEnv))

      results <- Filter(Negate(is.null), list(r1, r2))
      if (length(results)==0) next

      spatial_out <- data.frame(
        DGP=dgp_name, Sample="Medium", Spatial_Cfg=sp_label,
        Rep=rep_i, Region=1:samp_cfg$q, True_Eff=spatial_true)

      res <- list(
        coef    = dplyr::bind_rows(lapply(results, `[[`, "coef")),
        scalar  = dplyr::bind_rows(lapply(results, `[[`, "scalar")),
        spatial = spatial_out)

      readr::write_csv(res$coef,    coef_file,    append=file.exists(coef_file))
      readr::write_csv(res$scalar,  scalar_file,  append=file.exists(scalar_file))
      readr::write_csv(res$spatial, spatial_file, append=file.exists(spatial_file))

      completed <- completed + 1
      elapsed_h <- as.numeric(difftime(Sys.time(), start_time, units="hours"))
      rate      <- completed / max(elapsed_h, 1e-6)
      remaining <- (total_reps - completed) / rate
      cat(sprintf("    Progress: %d/%d | Elapsed: %.1fh | Remaining: %.1fh\n",
                  completed, total_reps, elapsed_h, remaining))
    }
  }
  cat(sprintf("\nContamination type '%s' complete.\n\n", contam_type))
}

cat("All contamination scenarios complete.\n")
cat("Results in 05_results/simulation/neutral/\n")
