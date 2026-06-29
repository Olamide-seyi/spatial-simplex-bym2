# ==============================================================================
# FILE: 04_R/03h_rerun_rhat_failures_dgp2.r
# PURPOSE: Targeted rerun of Spatial_Simplex reps with Rhat > 1.05 in DGP2
#
# BACKGROUND:
#   Once the main DGP2 run (03h_neutral_run_dgp2.r) is complete, any
#   Spatial_Simplex reps with Pct_Rhat_Bad > 0 are identified automatically
#   from the CSV and rerun with boosted sampler settings:
#     adapt_delta   : 0.95 → 0.99
#     max_treedepth : 12   → 15
#
# STRATEGY:
#   - Failing reps are detected at runtime from neutral_scalar_dgp2.csv
#   - Same deterministic seeds as original (rep_id * 1000 + 2 + 9000)
#     → same dataset, better sampler push
#   - Only Spatial_Simplex rows are replaced; Beta and NonSpatial untouched
#   - Replace logic: read CSV → drop bad row → append new result
#
# TO RUN (after 03h_neutral_run_dgp2.r finishes):
#   source("04_R/03h_rerun_rhat_failures_dgp2.r")
#
# If running on Laptop 2, setwd below is already correct.
# If running on MacBook after copying results back, adjust setwd.
# ==============================================================================

setwd("~/Documents/PhD_Spatial_Simplex_Updated_v3")   # Laptop 2 path
system("caffeinate -i -w $PPID &", wait=FALSE,
       ignore.stdout=TRUE, ignore.stderr=TRUE)

source("04_R/03f_neutral_sim_core.r")

cat("Compiling Stan models...\n")
mod_sp_simplex <- cmdstan_model("03_stan/spatial_simplex_robust.stan",
                                force_recompile=FALSE)
mod_sp_beta    <- cmdstan_model("03_stan/spatial_beta_robust.stan",
                                force_recompile=FALSE)
cat("Done.\n\n")

# ==============================================================================
# AUTO-DETECT FAILING REPS FROM CSV
# ==============================================================================

DGP_SCENARIO  <- 2L
DGP_NAME      <- "Beta_Mild"
OUTPUT_SUFFIX <- "dgp2"
PHI_PREC      <- 20L   # dgp_phi_map["2"] = 20

scalar_file <- sprintf("05_results/simulation/neutral/neutral_scalar_%s.csv", OUTPUT_SUFFIX)
coef_file   <- sprintf("05_results/simulation/neutral/neutral_coef_%s.csv",   OUTPUT_SUFFIX)

if (!file.exists(scalar_file)) {
  stop(sprintf(
    "Cannot find %s\nRun 03h_neutral_run_dgp2.r first, then rerun this script.",
    scalar_file))
}

sc_all <- readr::read_csv(scalar_file, show_col_types=FALSE)
bad    <- sc_all %>%
  dplyr::filter(Model == "Spatial_Simplex", Pct_Rhat_Bad > 0) %>%
  dplyr::select(Sample, Spatial_Cfg, Rep) %>%
  dplyr::arrange(Sample, Spatial_Cfg, Rep)

if (nrow(bad) == 0) {
  cat("✅ No Rhat failures found in", scalar_file, "— nothing to rerun.\n")
  stop("Exiting cleanly.")
}

cat(sprintf("Found %d Spatial_Simplex reps with Pct_Rhat_Bad > 0:\n", nrow(bad)))
print(bad, n=100)
cat("\n")

# Convert to the list structure used by the loop
FAILING_REPS <- bad %>%
  dplyr::group_by(Sample, Spatial_Cfg) %>%
  dplyr::summarise(reps=list(Rep), .groups="drop") %>%
  purrr::pmap(function(Sample, Spatial_Cfg, reps)
    list(sample=Sample, spatial=Spatial_Cfg, reps=reps))

# ==============================================================================
# REPLACE HELPER
# ==============================================================================

replace_rows <- function(file, new_df, model_name, dgp_name,
                         sample_label, spatial_label, rep_id) {
  if (file.exists(file)) {
    existing <- readr::read_csv(file, show_col_types=FALSE)
    existing <- dplyr::filter(existing,
      !(Model       == model_name   &
        DGP         == dgp_name     &
        Sample      == sample_label &
        Spatial_Cfg == spatial_label &
        Rep         == rep_id))
    combined <- dplyr::bind_rows(existing, new_df)
  } else {
    combined <- new_df
  }
  readr::write_csv(combined, file)
}

# ==============================================================================
# SINGLE-REP RERUN
# ==============================================================================

rerun_one_rep <- function(rep_id, sample_label, spatial_label) {

  samp_cfg       <- SAMPLE_SIZES[[sample_label]]
  sp_cfg         <- SPATIAL_CONFIGS[[spatial_label]]
  tau_true       <- sp_cfg$tau
  phi_true       <- sp_cfg$phi
  q              <- samp_cfg$q
  obs_per_region <- samp_cfg$n

  # IDENTICAL seed to original run
  set.seed(rep_id * 1000 + DGP_SCENARIO + 9000)

  cat(sprintf("\n  [RERUN-DGP2] Rep %03d | Sample: %-6s | Spatial: %s\n",
              rep_id, sample_label, spatial_label))

  dat <- tryCatch(
    make_neutral_dataset(q, obs_per_region, tau_true, phi_true,
                         DGP_SCENARIO, phi_prec=PHI_PREC),
    error=function(e) { cat("  Data gen error:", conditionMessage(e), "\n"); NULL })
  if (is.null(dat)) return(invisible(NULL))

  df           <- dat$df
  X            <- dat$X;  Z <- dat$Z;  Q_adj <- dat$Q_adj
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

  tictoc::tic(quiet=TRUE)
  fit <- tryCatch(
    mod_sp_simplex$sample(
      data            = stan_data,
      chains          = CHAINS,
      parallel_chains = CHAINS,
      iter_warmup     = WARMUP,
      iter_sampling   = ITER,
      adapt_delta     = 0.99,
      max_treedepth   = 15,
      refresh         = 0,
      show_messages   = TRUE),
    error=function(e) {
      cat(sprintf("    Stan error: %s\n", conditionMessage(e))); NULL })
  t_info <- tictoc::toc(quiet=TRUE)
  elapsed <- as.numeric(t_info$toc - t_info$tic)

  if (is.null(fit)) {
    cat("    ❌ Stan failed again with boosted settings — leaving original row\n")
    return(invisible(NULL))
  }

  bsumm    <- fit$summary("beta", mean,
                           ~quantile(.x, probs=c(0.05, 0.25, 0.75, 0.95)))
  bias_vec <- bsumm$mean - beta_true
  cov90    <- as.integer(beta_true >= bsumm$`5%`  & beta_true <= bsumm$`95%`)
  cov50    <- as.integer(beta_true >= bsumm$`25%` & beta_true <= bsumm$`75%`)

  sp_mean <- fit$summary("spatial_effect")$mean
  sp_cor  <- if (tau_true > 0) cor(spatial_true, sp_mean) else NA_real_
  tau_est <- fit$summary("tau")$mean
  phi_est <- fit$summary("phi")$mean

  loo_val <- tryCatch(
    fit$loo()$estimates["elpd_loo", "Estimate"], error=function(e) NA_real_)
  y_pred_mean  <- fit$summary("y_pred")$mean
  mspr         <- mean((y_pred_mean - df$y[test_idx])^2)
  y_pred_draws <- fit$draws("y_pred", format="matrix")
  crps_val     <- tryCatch(
    mean(scoringRules::crps_sample(df$y[test_idx], t(y_pred_draws))),
    error=function(e) NA_real_)

  dsumm    <- fit$summary()
  pct_rhat <- mean(dsumm$rhat > 1.05,    na.rm=TRUE) * 100
  pct_ess  <- mean(dsumm$ess_bulk < 400, na.rm=TRUE) * 100

  coef_new <- data.frame(
    Model="Spatial_Simplex", DGP=DGP_NAME, Sample=sample_label,
    Spatial_Cfg=spatial_label, tau_true=tau_true, Rep=rep_id,
    Coef=names(beta_true), True_Value=as.numeric(beta_true),
    Post_Mean=bsumm$mean, Bias=as.numeric(bias_vec),
    CI90_Lo=bsumm$`5%`, CI90_Hi=bsumm$`95%`,
    Cover90=cov90, Cover50=cov50)

  scalar_new <- data.frame(
    Model="Spatial_Simplex", DGP=DGP_NAME, Sample=sample_label,
    Spatial_Cfg=spatial_label, tau_true=tau_true, Rep=rep_id,
    RMSE=sqrt(mean(bias_vec^2)), Avg_Cover90=mean(cov90),
    Avg_Cover50=mean(cov50),
    ELPD=loo_val, MSPR=mspr, CRPS=crps_val,
    Spatial_Cor=sp_cor, Tau_Est=tau_est, Phi_Est=phi_est,
    Tau_Bias=tau_est - tau_true, Phi_Bias=phi_est - phi_true,
    Pct_Rhat_Bad=pct_rhat, Pct_ESS_Bad=pct_ess,
    Wall_Sec=as.numeric(elapsed))

  rhat_flag <- if (pct_rhat == 0) "✅ CONVERGED" else
    sprintf("⚠️  Still %.1f%% bad Rhat", pct_rhat)
  cat(sprintf("    %s | RMSE=%.4f | Tau_Est=%.3f\n",
              rhat_flag, scalar_new$RMSE, tau_est))

  replace_rows(scalar_file, scalar_new, "Spatial_Simplex",
               DGP_NAME, sample_label, spatial_label, rep_id)
  replace_rows(coef_file, coef_new, "Spatial_Simplex",
               DGP_NAME, sample_label, spatial_label, rep_id)

  invisible(scalar_new)
}

# ==============================================================================
# MAIN LOOP
# ==============================================================================

cat("============================================================\n")
cat("RHAT FAILURE RERUN — DGP2 (Beta Mild Misspecification)\n")
cat("Boosted: adapt_delta=0.99 | max_treedepth=15\n")
cat("============================================================\n\n")

total_reruns <- sum(sapply(FAILING_REPS, function(x) length(x$reps)))
cat(sprintf("Total reps to rerun: %d\n\n", total_reruns))

completed  <- 0
start_time <- Sys.time()

for (cell in FAILING_REPS) {
  cat(sprintf("\n===== Sample: %-6s | Spatial: %s (%d reps) =====\n",
              cell$sample, cell$spatial, length(cell$reps)))
  for (rep_i in cell$reps) {
    rerun_one_rep(rep_id=rep_i,
                  sample_label=cell$sample,
                  spatial_label=cell$spatial)
    completed <- completed + 1
    elapsed   <- max(as.numeric(difftime(Sys.time(), start_time, units="hours")), 1e-6)
    rate      <- completed / elapsed
    remaining <- (total_reruns - completed) / rate
    cat(sprintf("    Overall: %d/%d | Elapsed: %.1fh | Remaining: %.1fh\n",
                completed, total_reruns, elapsed, remaining))
  }
}

cat("\n\n============================================================\n")
cat("DGP2 rerun complete.\n")
cat("Run this in R to verify:\n")
cat("  sc <- read.csv('05_results/simulation/neutral/neutral_scalar_dgp2.csv')\n")
cat("  subset(sc, Model=='Spatial_Simplex' & Pct_Rhat_Bad > 0)\n")
cat("============================================================\n")
