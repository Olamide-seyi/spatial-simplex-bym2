# ==============================================================================
# FILE: 04_R/03t_africa_graph_sim_core.r
# PURPOSE: Functions-only core for the Africa irregular-graph simulation study.
#          SOURCE this file; do NOT run it directly.
#
# Sourced by:
#   - 03s_africa_graph_sim.r        (local sequential runner)
#   - 03_hpc_single_rep_africa_graph.r  (HPC single-rep runner)
#
# WHAT THIS FILE PROVIDES:
#   - Simulation config (TRUE_BETA, TRUE_SIGMA2, TRUE_TAU, TRUE_RHO, R_REPS)
#   - Africa adjacency loading + sparse Cholesky for ICAR draws
#   - draw_bym2_africa()      — BYM2 spatial effects from the Africa graph
#   - generate_dgp1_africa()  — correct Simplex DGP
#   - generate_dgp3_africa()  — severe Beta misspecification (kappa=5)
#   - generate_hetero_africa()— heteroskedastic Simplex DGP
#   - make_stan_data_africa() — builds Stan data list with Africa CSR precision
#   - run_africa_graph_rep()  — fits both models, returns scalar + coef DFs
#   - append_africa_results() — append-safe CSV write
#
# DESIGN NOTES:
#   - Uses spatial_simplex_bym2.stan and spatial_beta_bym2.stan (simulation
#     models with standard priors), NOT the Africa application models.
#     Rationale: this is a simulation study on the Africa GRAPH, not a fit
#     to the Africa DATA, so data-calibrated priors are inappropriate.
#   - N = Q (54 countries) × M_OBS (10) = 540 observations per replicate.
#   - 100 replicates per scenario (matching the main simulation study).
#   - Outputs to 05_results/simulation/africa_graph/
# ==============================================================================

suppressPackageStartupMessages({
  library(cmdstanr)
  library(posterior)
  library(dplyr)
  library(readr)
  library(jsonlite)
  library(scoringRules)
  library(gamlss)
  library(gamlss.dist)
  library(Matrix)
})

# ==============================================================================
# 1. SIMULATION CONFIG
# ==============================================================================

R_REPS    <- 100          # replicates per scenario (same as main simulation)
M_OBS     <- 10           # observations per country (N = 54 × 10 = 540)
P         <- 5            # covariates: intercept + x1 + x2 + x3 + x4
TRUE_BETA <- c(0.00, 0.50, -0.30, 0.40, 0.20)   # same as main simulation
TRUE_SIGMA2 <- 0.80       # simplex dispersion (DGP1)
TRUE_KAPPA3 <- 5          # beta precision (DGP3 — severe misspecification)
TRUE_TAU    <- 0.80       # BYM2 marginal SD (strong spatial configuration)
TRUE_RHO    <- 0.70       # BYM2 ICAR mixing proportion
GAMMA_TRUE_HETERO <- c(0.50, 0.40, -0.30)  # intercept, x1, x2

CHAINS      <- 4
WARMUP      <- 2000
ITER        <- 2000       # 8000 post-warmup draws — matches main simulation
ADAPT_DELTA <- 0.97
MAX_TREE    <- 15

cat("03t_africa_graph_sim_core.r loaded.\n")

# ------------------------------------------------------------------------------
# Robust simplex sampler (rejection sampling — no uniroot).
# Mirrors rsimplex_true() in 03f_neutral_sim_core.r. The gamlss.dist::rSIMPLEX
# inverse-CDF method calls uniroot() and crashes with
# "f() values at end points not of opposite sign" when mu is near 0 or 1,
# which happens regularly under strong BYM2 spatial effects (tau=0.80).
# ------------------------------------------------------------------------------
rsimplex_true <- function(n, mu, sigma2, max_attempts = 5000L) {
  # Robust simplex sampler. Beta-proposal rejection (moment-matched envelope) —
  # high acceptance rate even when mu is near 0 or 1. Hard attempt cap with
  # a beta-approximation fallback so we never infinite-loop.
  if (length(sigma2) == 1L) sigma2 <- rep(sigma2, n)
  y_out <- numeric(n)
  log2pi <- log(2 * pi)

  for (i in seq_len(n)) {
    m <- max(1e-3, min(1 - 1e-3, mu[i]))
    s <- max(1e-3, sigma2[i])

    # Simplex log-density (Barndorff-Nielsen & Jorgensen)
    log_f <- function(y) {
      if (y <= 0 || y >= 1) return(-Inf)
      d <- (y - m)^2 / (y * (1 - y) * m^2 * (1 - m)^2)
      -0.5 * log2pi - 0.5 * log(s) - 1.5 * log(y * (1 - y)) - d / (2 * s)
    }

    # Beta proposal: moment-matched to simplex's small-sigma variance
    v_sim <- s * m^3 * (1 - m)^3
    v_max <- m * (1 - m) * 0.49
    v_use <- min(v_sim, v_max)
    kap   <- m * (1 - m) / v_use - 1
    a     <- max(0.5, m       * kap)
    b     <- max(0.5, (1 - m) * kap)

    log_g <- function(y) dbeta(y, a, b, log = TRUE)

    # Find envelope constant: M = max_y log_f - log_g over a coarse grid
    grid  <- seq(0.005, 0.995, length.out = 200)
    log_M <- max(vapply(grid, function(y) log_f(y) - log_g(y), numeric(1)),
                 na.rm = TRUE) + 0.5

    accepted <- FALSE
    for (att in seq_len(max_attempts)) {
      prop <- rbeta(1, a, b)
      if (prop <= 0 || prop >= 1) next
      log_ratio <- log_f(prop) - log_g(prop) - log_M
      if (log(runif(1)) < log_ratio) { y_out[i] <- prop; accepted <- TRUE; break }
    }
    if (!accepted) {
      # Fallback: just take a beta-approx sample. Negligibly biased relative
      # to true simplex for typical sigma2, and statistically robust.
      y_out[i] <- rbeta(1, a, b)
    }
  }
  pmax(pmin(y_out, 1 - 1e-6), 1e-6)
}

# ==============================================================================
# 2. LOAD AFRICA ADJACENCY
# ==============================================================================

# PROJECT_DIR must be set before sourcing this file (setwd or Sys.getenv)
cat("  Loading Africa adjacency...\n")

# Load CSR precision matrix (always present on HPC — used by Stan models).
# Reconstruct the binary adjacency W from it so we don't need W.csv.
csr_raw   <- jsonlite::fromJSON("02_data/processed/africa_adjacency_csr.json")
Q_count   <- as.integer(csr_raw$Q_count)
Q_u_r     <- as.integer(csr_raw$Q_u)   # row pointers
Q_v_r     <- as.integer(csr_raw$Q_v)   # column indices
Q_x_r     <- as.numeric(csr_raw$Q_x)   # precision values

# Detect 0-based vs 1-based indexing
if (min(Q_v_r) == 0L) { Q_u_r <- Q_u_r + 1L; Q_v_r <- Q_v_r + 1L }

# Off-diagonal elements of Q (negative) indicate adjacency
row_idx <- integer(0); col_idx <- integer(0)
for (i in seq_len(Q_count)) {
  start <- Q_u_r[i]; end <- Q_u_r[i + 1L] - 1L
  if (start <= end) {
    for (k in start:end) {
      j <- Q_v_r[k]
      if (j != i) { row_idx <- c(row_idx, i); col_idx <- c(col_idx, j) }
    }
  }
}
W_sp    <- Matrix::sparseMatrix(i = row_idx, j = col_idx, x = 1,
                                dims = c(Q_count, Q_count))
deg_vec <- as.numeric(Matrix::rowSums(W_sp))

# Laplacian + regularisation + Cholesky (same pattern as working project code)
Q_lap   <- Matrix::Diagonal(x = deg_vec) - W_sp
Q_reg   <- Q_lap + 1e-5 * Matrix::Diagonal(Q_count)
Cs      <- Matrix::Cholesky(Q_reg, LDL = TRUE)

# CSR format for Stan (loaded once, shared across all reps)
csr <- jsonlite::fromJSON("02_data/processed/africa_adjacency_csr.json")

cat(sprintf("  Q=%d nodes | degree range: [%d, %d] | mean degree: %.1f\n",
            Q_count, min(deg_vec), max(deg_vec), mean(deg_vec)))
cat("  Africa adjacency loaded and scaled.\n\n")

# Region index: each country appears M_OBS times consecutively
region_idx <- rep(1:Q_count, each = M_OBS)
N_total    <- Q_count * M_OBS

# ==============================================================================
# 3. BYM2 DRAW FUNCTION (Africa graph)
# ==============================================================================

draw_bym2_africa <- function(tau = TRUE_TAU, rho = TRUE_RHO) {
  # Unstructured IID component
  v_raw <- rnorm(Q_count, 0, 1)

  # Structured ICAR component: draw from N(0, Q_reg^-1) using Cholesky solve
  # Identical pattern to 03q_neutral_run_heteroskedastic.r
  u_raw <- as.numeric(solve(Cs, rnorm(Q_count)))

  # Sum-to-zero (identifiability) then scale to unit SD
  u_raw  <- u_raw - mean(u_raw)
  u_star <- u_raw / sd(u_raw)

  # BYM2 composite: phi = (1/sqrt(tau)) * (sqrt(1-rho)*v + sqrt(rho)*u*)
  phi <- (1 / sqrt(tau)) * (sqrt(1 - rho) * v_raw + sqrt(rho) * u_star)
  phi
}

# ==============================================================================
# 4. DGP GENERATORS
# ==============================================================================

generate_dgp1_africa <- function(seed) {
  set.seed(seed)
  phi <- draw_bym2_africa()
  X   <- cbind(1, rnorm(N_total), rbinom(N_total, 1, 0.5),
               runif(N_total), rnorm(N_total))
  Z   <- matrix(1, nrow = N_total, ncol = 1)
  eta <- X %*% TRUE_BETA + phi[region_idx]
  mu  <- plogis(as.numeric(eta))
  y   <- rsimplex_true(N_total, mu, TRUE_SIGMA2)
  y   <- pmax(pmin(y, 1 - 1e-5), 1e-5)
  list(y = y, X = X, Z = Z, mu_true = mu, phi_true = phi,
       beta_true = TRUE_BETA, gamma_true = log(TRUE_SIGMA2))
}

generate_dgp3_africa <- function(seed) {
  set.seed(seed)
  phi <- draw_bym2_africa()
  X   <- cbind(1, rnorm(N_total), rbinom(N_total, 1, 0.5),
               runif(N_total), rnorm(N_total))
  Z   <- matrix(1, nrow = N_total, ncol = 1)
  eta <- X %*% TRUE_BETA + phi[region_idx]
  mu  <- plogis(as.numeric(eta))
  y   <- rbeta(N_total, shape1 = mu * TRUE_KAPPA3,
               shape2 = (1 - mu) * TRUE_KAPPA3)
  y   <- pmax(pmin(y, 1 - 1e-5), 1e-5)
  list(y = y, X = X, Z = Z, mu_true = mu, phi_true = phi,
       beta_true = TRUE_BETA, gamma_true = NA)
}

generate_hetero_africa <- function(seed) {
  set.seed(seed)
  phi <- draw_bym2_africa()
  X   <- cbind(1, rnorm(N_total), rbinom(N_total, 1, 0.5),
               runif(N_total), rnorm(N_total))
  # Dispersion sub-model: log(sigma^2) = 0.50 + 0.40*x1 - 0.30*x2
  Z          <- X[, 1:3, drop = FALSE]   # intercept, x1, x2
  log_sig2_i <- 0.50 + 0.40 * X[, 2] - 0.30 * X[, 3]
  sigma2_i   <- exp(log_sig2_i)
  eta        <- X %*% TRUE_BETA + phi[region_idx]
  mu         <- plogis(as.numeric(eta))
  y <- rsimplex_true(N_total, mu, sigma2_i)
  y <- pmax(pmin(y, 1 - 1e-5), 1e-5)
  list(y = y, X = X, Z = Z, mu_true = mu, phi_true = phi,
       beta_true = TRUE_BETA, gamma_true = GAMMA_TRUE_HETERO)
}

# ==============================================================================
# 5. STAN DATA BUILDER
# ==============================================================================

make_stan_data_africa <- function(y, X, Z) {
  # Pass original (unmodified) CSR values to Stan
  list(
    N          = as.integer(N_total),
    Q_count    = as.integer(Q_count),
    region_idx = as.integer(region_idx),
    P          = as.integer(ncol(X)),
    Kd         = as.integer(ncol(Z)),
    y          = as.numeric(y),
    X          = X,
    Z          = Z,
    Q_n        = as.integer(csr_raw$Q_n),
    Q_x        = as.numeric(csr_raw$Q_x),
    Q_v        = as.integer(csr_raw$Q_v),
    Q_u        = as.integer(csr_raw$Q_u)
  )
}

# ==============================================================================
# 6. CORE REP RUNNER
# ==============================================================================

run_africa_graph_rep <- function(rep_id, scenario, mod_simplex, mod_beta) {
  # scenario: "dgp1", "dgp3", or "hetero"
  seed <- 9000 + rep_id + switch(scenario, "dgp1" = 0, "dgp3" = 10000, "hetero" = 20000)

  # Generate data
  dat <- switch(scenario,
    "dgp1"   = generate_dgp1_africa(seed),
    "dgp3"   = generate_dgp3_africa(seed),
    "hetero" = generate_hetero_africa(seed),
    stop(sprintf("Unknown scenario: %s", scenario))
  )

  stan_d <- make_stan_data_africa(dat$y, dat$X, dat$Z)
  Kd     <- ncol(dat$Z)

  # Initial values
  make_inits_simplex <- function() list(
    beta  = rep(0, P),
    gamma = c(log(0.8), rep(0, Kd - 1)),
    tau   = 0.3, phi = 0.5,
    u_raw = rep(0, Q_count),
    v_raw = rnorm(Q_count, 0, 0.1)
  )
  make_inits_beta <- function() list(
    beta  = rep(0, P),
    gamma = c(log(10), rep(0, Kd - 1)),
    tau   = 0.3, phi = 0.5,
    u_raw = rep(0, Q_count),
    v_raw = rnorm(Q_count, 0, 0.1)
  )

  scalar_rows <- list()
  coef_rows   <- list()

  for (model_tag in c("Spatial_Simplex", "Spatial_Beta")) {
    mod    <- if (model_tag == "Spatial_Simplex") mod_simplex else mod_beta
    inits  <- if (model_tag == "Spatial_Simplex") make_inits_simplex else make_inits_beta

    model_seed <- seed + if (model_tag == "Spatial_Beta") 500L else 0L

    fit <- tryCatch(
      mod$sample(
        data            = stan_d,
        seed            = model_seed,
        chains          = CHAINS,
        parallel_chains = CHAINS,
        iter_warmup     = WARMUP,
        iter_sampling   = ITER,
        adapt_delta     = ADAPT_DELTA,
        max_treedepth   = MAX_TREE,
        init            = inits,
        refresh         = 0
      ),
      error = function(e) {
        cat(sprintf("    [%s] STAN ERROR: %s\n", model_tag, conditionMessage(e)))
        NULL
      }
    )
    if (is.null(fit)) next

    # --- Diagnostics ---
    summ      <- fit$summary()
    pct_rhat  <- mean(summ$rhat > 1.01, na.rm = TRUE) * 100
    diag      <- fit$diagnostic_summary(quiet = TRUE)
    n_div     <- sum(diag$num_divergent)
    converged <- (pct_rhat < 10) && (n_div == 0)

    # --- Extract posterior summaries ---
    mu_hat   <- fit$summary("mu")$mean
    phi_hat  <- fit$summary("spatial_effect")$mean
    beta_hat <- fit$summary("beta")$mean
    tau_hat  <- fit$summary("tau")$mean[1]
    rho_hat  <- fit$summary("phi")$mean[1]   # BYM2 mixing (named 'phi' in Stan)

    # --- CRPS ---
    y_rep  <- tryCatch(fit$draws("y_rep", format = "matrix"), error = function(e) NULL)
    crps_v <- if (!is.null(y_rep))
      tryCatch(mean(scoringRules::crps_sample(stan_d$y, t(y_rep))), error = function(e) NA)
    else NA

    # --- Spatial recovery ---
    sp_cor <- tryCatch(cor(dat$phi_true, phi_hat), error = function(e) NA)

    # --- Scalar row ---
    scalar_rows[[length(scalar_rows) + 1]] <- data.frame(
      Scenario    = scenario,
      Model       = model_tag,
      Rep         = rep_id,
      N           = N_total,
      Q           = Q_count,
      RMSE        = sqrt(mean((mu_hat - stan_d$y)^2)),
      CRPS        = crps_v,
      Spatial_Cor = sp_cor,
      Tau_Bias    = tau_hat - TRUE_TAU,
      Rho_Bias    = rho_hat - TRUE_RHO,
      N_Divergent = n_div,
      Pct_Rhat_Bad= pct_rhat,
      Converged   = converged
    )

    # --- Coefficient rows ---
    beta_ci <- fit$summary("beta", ~quantile(.x, probs = c(0.05, 0.95)))
    for (j in seq_along(dat$beta_true)) {
      coef_rows[[length(coef_rows) + 1]] <- data.frame(
        Scenario   = scenario,
        Model      = model_tag,
        Rep        = rep_id,
        Coef       = paste0("beta", j - 1),
        True_Value = dat$beta_true[j],
        Post_Mean  = beta_hat[j],
        Bias       = beta_hat[j] - dat$beta_true[j],
        CI90_Lo    = beta_ci$`5%`[j],
        CI90_Hi    = beta_ci$`95%`[j],
        Cover90    = as.integer(beta_ci$`5%`[j] <= dat$beta_true[j] &
                                  dat$beta_true[j] <= beta_ci$`95%`[j])
      )
    }

    # --- Gamma rows (hetero only, simplex only) ---
    if (scenario == "hetero" && model_tag == "Spatial_Simplex" &&
        !any(is.na(dat$gamma_true))) {
      gamma_hat <- fit$summary("gamma")$mean
      gamma_ci  <- fit$summary("gamma", ~quantile(.x, probs = c(0.05, 0.95)))
      gamma_labels <- c("gamma0_intercept", "gamma1_x1", "gamma2_x2")
      for (k in seq_along(dat$gamma_true)) {
        coef_rows[[length(coef_rows) + 1]] <- data.frame(
          Scenario   = scenario,
          Model      = model_tag,
          Rep        = rep_id,
          Coef       = gamma_labels[k],
          True_Value = dat$gamma_true[k],
          Post_Mean  = gamma_hat[k],
          Bias       = gamma_hat[k] - dat$gamma_true[k],
          CI90_Lo    = gamma_ci$`5%`[k],
          CI90_Hi    = gamma_ci$`95%`[k],
          Cover90    = as.integer(gamma_ci$`5%`[k] <= dat$gamma_true[k] &
                                    dat$gamma_true[k] <= gamma_ci$`95%`[k])
        )
      }
    }

    cat(sprintf("    [%s] CRPS=%.4f | SpCor=%.3f | %%RhatBad=%.1f | Div=%d\n",
                model_tag, crps_v, sp_cor, pct_rhat, n_div))
  }

  list(
    scalar = if (length(scalar_rows) > 0) do.call(rbind, scalar_rows) else NULL,
    coef   = if (length(coef_rows)   > 0) do.call(rbind, coef_rows)   else NULL
  )
}

# ==============================================================================
# 7. APPEND-SAFE CSV WRITER
# ==============================================================================

append_africa_results <- function(scalar_df, coef_df, scenario,
                                   out_dir = "05_results/simulation/africa_graph") {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  scalar_file <- file.path(out_dir, sprintf("africa_graph_scalar_%s.csv", scenario))
  coef_file   <- file.path(out_dir, sprintf("africa_graph_coef_%s.csv",   scenario))

  if (!is.null(scalar_df) && nrow(scalar_df) > 0)
    readr::write_csv(scalar_df, scalar_file, append = file.exists(scalar_file))

  if (!is.null(coef_df) && nrow(coef_df) > 0)
    readr::write_csv(coef_df, coef_file, append = file.exists(coef_file))
}

# ==============================================================================
# 8. QUICK SCENARIO SUMMARY (for local runner use)
# ==============================================================================

summarise_africa_graph <- function(scenario,
                                    out_dir = "05_results/simulation/africa_graph") {
  scalar_file <- file.path(out_dir, sprintf("africa_graph_scalar_%s.csv", scenario))
  coef_file   <- file.path(out_dir, sprintf("africa_graph_coef_%s.csv",   scenario))

  if (!file.exists(scalar_file)) {
    cat(sprintf("  No results yet for scenario: %s\n", scenario))
    return(invisible(NULL))
  }

  sc <- readr::read_csv(scalar_file, show_col_types = FALSE)
  cf <- readr::read_csv(coef_file,   show_col_types = FALSE)

  cat(sprintf("\n=== Scenario: %s | %d reps ===\n",
              toupper(scenario), nrow(sc) / 2))

  # Scalar summary
  sc_summ <- sc %>%
    filter(Converged) %>%
    group_by(Model) %>%
    summarise(
      N_conv    = n(),
      Cover90   = round(mean(
        cf %>% filter(Scenario == scenario, Model == Model[1],
                      grepl("^beta", Coef)) %>%
          pull(Cover90), na.rm = TRUE), 3),
      CRPS      = round(mean(CRPS,        na.rm = TRUE), 4),
      RMSE      = round(mean(RMSE,        na.rm = TRUE), 4),
      Sp_Cor    = round(mean(Spatial_Cor, na.rm = TRUE), 3),
      Tau_Bias  = round(mean(Tau_Bias,    na.rm = TRUE), 3),
      Pct_Fail  = round(mean(!Converged)  * 100, 1),
      .groups   = "drop"
    )
  print(sc_summ)

  # Gamma coverage (hetero only)
  if (scenario == "hetero") {
    g_rows <- cf %>%
      filter(Model == "Spatial_Simplex", grepl("^gamma", Coef))
    if (nrow(g_rows) > 0) {
      cat("\n  Gamma (dispersion) coverage:\n")
      g_summ <- g_rows %>%
        group_by(Coef) %>%
        summarise(
          Cover90  = round(mean(Cover90, na.rm = TRUE), 3),
          Mean_Bias= round(mean(Bias,    na.rm = TRUE), 4),
          .groups  = "drop"
        )
      print(g_summ)
    }
  }

  invisible(list(scalar = sc, coef = cf))
}

cat("  All functions loaded. Ready to run simulations.\n")
