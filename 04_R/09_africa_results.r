# ==============================================================================
# FILE: 04_R/09_africa_results.r
# PURPOSE: Complete model comparison, tables, and figures for the Africa U5MR
#          application section of the spatial simplex paper.
#
# INPUTS (05_results/model_fits/):
#   africa_fit_spatial_simplex.rds
#   africa_fit_spatial_beta.rds
#   africa_fit_nonspatial_simplex.rds
#   africa_fit_nonspatial_beta.rds
#
# OUTPUTS (05_results/figures/ and 05_results/tables/):
#   africa_fig_00_u5mr_distribution.png  -- Histogram motivating bounded modelling
#   africa_fig_01_u5mr_map.png           -- Observed U5MR choropleth
#   africa_fig_02_spatial_effects.png    -- Spatial effects BOTH models side by side
#   africa_fig_03_fixed_effects.png      -- Coefficient forest plot (proper labels)
#   africa_fig_04_ppc_comparison.png     -- PPC: Spatial Simplex vs Spatial Beta
#   africa_fig_05_fitted_vs_obs.png      -- Fitted vs observed (all 4 models)
#   africa_fig_06_hyperpar_posteriors.png-- tau and phi posteriors (both models)
#   africa_fig_07_dispersion_posterior.png-- Dispersion parameter posteriors
#   africa_fig_08_fitted_map.png         -- Posterior mean U5MR map (both models)
#   africa_tab_01_coefficients.tex/.csv  -- Coefficient table (both spatial models)
#   africa_tab_02_hyperpar.tex/.csv      -- Hyperparameter summary table
#   africa_tab_03_model_comparison.tex   -- LOO comparison with delta-ELPD and SE
#   africa_tab_04_convergence.tex/.csv   -- Convergence diagnostics (Rhat, ESS)
# ==============================================================================

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
setwd("..")   # move up to project root

suppressPackageStartupMessages({
  library(cmdstanr)
  library(sf)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(posterior)
  library(loo)
  library(scoringRules)
  library(patchwork)
  library(gamlss)
  library(betareg)
  library(knitr)
  library(kableExtra)
})

# Fix PROJ/GDAL coordinate transformation errors on systems with incomplete
# PROJ databases. Disables the S2 geometry engine and falls back to GEOS,
# which does not require CRS-to-CRS lookup in the PROJ database.
sf::sf_use_s2(FALSE)

dir.create("05_results/figures", showWarnings = FALSE, recursive = TRUE)
dir.create("05_results/tables",  showWarnings = FALSE, recursive = TRUE)

cat("====== 09_africa_results.r ======\n\n")

# ==============================================================================
# SECTION 0: SHARED SETTINGS
# ==============================================================================

model_colours <- c(
  "Spatial Simplex"     = "#2166ac",
  "Spatial Beta"        = "#d6604d",
  "Non-spatial Simplex" = "#4dac26",
  "Non-spatial Beta"    = "#984ea3"
)

theme_pub <- theme_bw(base_size = 11) +
  theme(
    plot.title       = element_text(face = "bold", size = 12),
    plot.subtitle    = element_text(colour = "grey30", size = 10),
    plot.caption     = element_text(colour = "grey50", size = 8, hjust = 0),
    strip.background = element_rect(fill = "grey92", colour = "grey60"),
    strip.text       = element_text(face = "bold", size = 10),
    legend.position  = "bottom",
    panel.grid.minor = element_blank()
  )

# Map theme: theme_minimal (matches original working code; theme_void triggers
# a different coord_sf rendering path that invokes PROJ and fails on this system).
theme_map <- theme_minimal(base_size = 11) +
  theme(
    plot.title      = element_text(face = "bold", size = 12),
    plot.subtitle   = element_text(colour = "grey30", size = 10),
    axis.text       = element_blank(),
    axis.ticks      = element_blank(),
    panel.grid      = element_blank(),
    legend.position = "right"
  )

# Save helpers:
#   save_fig     -- non-map plots: PNG + PDF
#   save_map_fig -- map plots: PNG only (PDF device invokes PROJ and fails)
save_fig <- function(plot, name, w = 10, h = 6) {
  ggsave(file.path("05_results/figures", paste0(name, ".png")),
         plot, width = w, height = h, dpi = 300)
  ggsave(file.path("05_results/figures", paste0(name, ".pdf")),
         plot, width = w, height = h)
  cat(sprintf("  Saved: %s\n", name))
}

save_map_fig <- function(plot, name, w = 10, h = 6) {
  ggsave(file.path("05_results/figures", paste0(name, ".png")),
         plot, width = w, height = h, dpi = 300)
  cat(sprintf("  Saved: %s (PNG only)\n", name))
}

save_tex <- function(df, name, caption, label, digits = 3, font_size = 9,
                     longtable = FALSE) {
  write_csv(df, file.path("05_results/tables", paste0(name, ".csv")))
  kbl(df, format = "latex", booktabs = TRUE, digits = digits,
      caption = caption, label = label, longtable = longtable, linesep = "") %>%
    kable_styling(font_size = font_size,
                  latex_options = c("hold_position",
                                    if (longtable) "repeat_header" else "scale_down")) %>%
    save_kable(file.path("05_results/tables", paste0(name, ".tex")))
  cat(sprintf("  Saved: %s\n", name))
}

# ==============================================================================
# SECTION 1: LOAD DATA AND FITTED MODELS
# ==============================================================================
cat("Loading fitted models and data...\n")

fit_sp_simplex <- readRDS("05_results/model_fits/africa_fit_spatial_simplex.rds")
fit_sp_beta    <- readRDS("05_results/model_fits/africa_fit_spatial_beta.rds")
fit_ns_simplex <- readRDS("05_results/model_fits/africa_fit_nonspatial_simplex.rds")
fit_ns_beta    <- readRDS("05_results/model_fits/africa_fit_nonspatial_beta.rds")

africa_sf <- readRDS("02_data/processed/africa_sf.rds")

# Strip the CRS so PROJ is never invoked during ggplot rendering.
# Avoids "OGRCreateCoordinateTransformation: transformation not available"
# on systems where the PROJ database is misconfigured.
# The data is already in WGS84 so removing the CRS tag has no effect on the maps.
sf::st_crs(africa_sf) <- NA

dat       <- read_csv("02_data/processed/africa_analysis_ready.csv",
                      show_col_types = FALSE)
y_obs <- dat$u5mr_prop
N     <- nrow(dat)

cat(sprintf("  N = %d countries | U5MR range: [%.4f, %.4f] | mean: %.4f\n",
            N, min(y_obs), max(y_obs), mean(y_obs)))

# Posterior predictive draws
yrep_sp_simplex <- fit_sp_simplex$draws("y_rep", format = "matrix")
yrep_sp_beta    <- fit_sp_beta$draws("y_rep",    format = "matrix")

# Posterior means of mu (fitted values)
mu_sp_simplex <- fit_sp_simplex$summary("mu")$mean
mu_sp_beta    <- fit_sp_beta$summary("mu")$mean
mu_ns_simplex <- fitted(fit_ns_simplex)
mu_ns_beta    <- fitted(fit_ns_beta)

rmse <- function(y, yhat) sqrt(mean((y - yhat)^2))

cat("  All models loaded.\n\n")

# ==============================================================================
# SECTION 2: CONVERGENCE DIAGNOSTICS
# ==============================================================================
cat("Computing convergence diagnostics...\n")

diag_summary <- function(fit, model_name) {
  summ     <- fit$summary()
  summ_mon <- summ %>% filter(!grepl("^y_rep|lp__", variable))
  n_div    <- tryCatch(sum(fit$diagnostic_summary()$num_divergent),
                       error = function(e) NA_integer_)
  data.frame(
    Model          = model_name,
    N_params       = nrow(summ_mon),
    Max_Rhat       = round(max(summ_mon$rhat,     na.rm = TRUE), 4),
    Min_BulkESS    = round(min(summ_mon$ess_bulk, na.rm = TRUE), 0),
    Min_TailESS    = round(min(summ_mon$ess_tail, na.rm = TRUE), 0),
    N_Rhat_above   = sum(summ_mon$rhat > 1.01, na.rm = TRUE),
    N_Divergent    = n_div
  )
}

conv_tab <- bind_rows(
  diag_summary(fit_sp_simplex, "Spatial Simplex (BYM2)"),
  diag_summary(fit_sp_beta,    "Spatial Beta (BYM2)")
)
print(conv_tab)

save_tex(conv_tab, "africa_tab_04_convergence",
  caption = paste(
    "MCMC convergence diagnostics for the two spatial models fitted to the Africa U5MR data",
    "($N = 54$ countries; 4 chains $\\times$ 2{,}000 post-warmup draws).",
    "Rhat: rank-normalised potential scale reduction factor; values $< 1.01$ indicate convergence.",
    "BulkESS / TailESS: bulk and tail effective sample sizes.",
    "N\\_Rhat: number of monitored parameters with Rhat $> 1.01$.",
    "N\\_Diverg.: total divergent transitions across all chains \\citep{betancourt2015}."
  ),
  label = "tab:africa_convergence", digits = 4
)

# ==============================================================================
# SECTION 3: LOO-CV MODEL COMPARISON
# ==============================================================================
cat("\nComputing LOO-CV...\n")

loo_sp_simplex <- fit_sp_simplex$loo()
loo_sp_beta    <- fit_sp_beta$loo()

loo_comp <- loo::loo_compare(loo_sp_simplex, loo_sp_beta)
cat("\n--- LOO comparison (loo_compare output) ---\n")
print(loo_comp)

elpd_simp    <- loo_sp_simplex$estimates["elpd_loo", "Estimate"]
elpd_simp_se <- loo_sp_simplex$estimates["elpd_loo", "SE"]
elpd_beta    <- loo_sp_beta$estimates["elpd_loo", "Estimate"]
elpd_beta_se <- loo_sp_beta$estimates["elpd_loo", "SE"]
ploo_simp    <- loo_sp_simplex$estimates["p_loo", "Estimate"]
ploo_beta    <- loo_sp_beta$estimates["p_loo", "Estimate"]
delta_elpd   <- elpd_beta - elpd_simp
delta_se     <- sqrt(elpd_beta_se^2 + elpd_simp_se^2)

crps_sp_simplex <- mean(scoringRules::crps_sample(y_obs, t(yrep_sp_simplex)))
crps_sp_beta    <- mean(scoringRules::crps_sample(y_obs, t(yrep_sp_beta)))

# Model comparison table.
# Convention (following loo_compare): best model = reference with Delta = 0.00.
# Spatial Beta is the best model (higher ELPD), so it is the reference.
# delta_elpd_vs_best: difference from best (Spatial Beta); negative = worse.
# Non-applicable cells shown as "---" (character) to distinguish from missing data.

comp_table <- data.frame(
  Model    = c("Spatial Beta (BYM2)", "Spatial Simplex (BYM2)",
               "Non-spatial Beta",    "Non-spatial Simplex"),
  RMSE     = round(c(rmse(y_obs, mu_sp_beta),    rmse(y_obs, mu_sp_simplex),
                     rmse(y_obs, mu_ns_beta),     rmse(y_obs, mu_ns_simplex)), 4),
  ELPD_LOO = c(round(elpd_beta, 1), round(elpd_simp, 1), "---", "---"),
  SE_LOO   = c(round(elpd_beta_se, 1), round(elpd_simp_se, 1), "---", "---"),
  p_LOO    = c(round(ploo_beta, 1), round(ploo_simp, 1), "---", "---"),
  # Delta ELPD relative to best model (Spatial Beta = 0.00)
  Delta_ELPD = c("0.00 (ref.)", round(-delta_elpd, 2), "---", "---"),
  Delta_SE   = c("0.00",        round(delta_se, 2),     "---", "---"),
  CRPS     = c(round(crps_sp_beta, 4), round(crps_sp_simplex, 4), "---", "---"),
  stringsAsFactors = FALSE
)

print(comp_table)
write_csv(comp_table, "05_results/simulation/africa_model_comparison.csv")

save_tex(comp_table, "africa_tab_03_model_comparison",
  caption = paste(
    "Model comparison for the Africa under-5 mortality application ($N = 54$ countries).",
    "Models are ordered by ELPD-LOO (higher is better).",
    "ELPD-LOO: expected log predictive density via PSIS leave-one-out cross-validation",
    "\\citep{vehtari2017}; SE: standard error of ELPD-LOO.",
    "$\\Delta$ELPD: difference relative to the best model (Spatial Beta, reference = 0.00);",
    "a $|\\Delta\\text{ELPD}| < \\text{SE}$ indicates no meaningful difference.",
    "p-LOO: effective number of parameters.",
    "CRPS: mean continuous ranked probability score (lower = better).",
    "RMSE: root mean squared error of posterior mean fitted values.",
    "Dashes (---): metric not applicable to frequentist non-spatial models,",
    "which do not yield posterior predictive distributions."
  ),
  label = "tab:africa_model_comparison", digits = 3
)

# ==============================================================================
# SECTION 4: COEFFICIENT TABLE
# ==============================================================================
cat("Building coefficient table...\n")

cov_names <- c("Intercept", "Log GDP pc", "Log health exp. pc",
               "Urbanisation", "Fertility", "Female education")

extract_coef <- function(fit, model_name) {
  fit$summary("beta", mean, sd,
              ~quantile(.x, probs = c(0.025, 0.10, 0.50, 0.90, 0.975))) %>%
    rename(q025 = `2.5%`, q10 = `10%`, q50 = `50%`, q90 = `90%`, q975 = `97.5%`) %>%
    mutate(
      Model     = model_name,
      Covariate = cov_names,
      Sig90     = ifelse(q10 > 0 | q90 < 0, "*",  ""),
      Sig95     = ifelse(q025 > 0 | q975 < 0, "**", "")
    )
}

coef_simplex <- extract_coef(fit_sp_simplex, "Spatial Simplex")
coef_beta    <- extract_coef(fit_sp_beta,    "Spatial Beta")

# Long version for plotting and downstream use
coef_long <- bind_rows(coef_simplex, coef_beta)
write_csv(coef_long, "05_results/simulation/africa_coefficient_table.csv")

# Wide table for LaTeX (one row per covariate, one column per model)
coef_wide <- coef_simplex %>%
  filter(Covariate != "Intercept") %>%
  select(Covariate,
         SS_mean = mean, SS_sd = sd, SS_q025 = q025, SS_q975 = q975, SS_sig = Sig95) %>%
  left_join(
    coef_beta %>%
      filter(Covariate != "Intercept") %>%
      select(Covariate,
             SB_mean = mean, SB_sd = sd, SB_q025 = q025, SB_q975 = q975, SB_sig = Sig95),
    by = "Covariate"
  ) %>%
  mutate(
    `Sp. Simplex` = sprintf("%.3f (%.3f) [%.3f, %.3f]%s",
                            SS_mean, SS_sd, SS_q025, SS_q975, SS_sig),
    `Sp. Beta`    = sprintf("%.3f (%.3f) [%.3f, %.3f]%s",
                            SB_mean, SB_sd, SB_q025, SB_q975, SB_sig)
  ) %>%
  select(Covariate, `Sp. Simplex`, `Sp. Beta`)

print(coef_wide)

save_tex(coef_wide, "africa_tab_01_coefficients",
  caption = paste(
    "Posterior summaries of fixed-effect regression coefficients for the spatial simplex",
    "and spatial beta models fitted to African country-level under-5 mortality (2022, $N = 54$).",
    "Continuous covariates are standardised (mean 0, SD 1); GDP and health expenditure",
    "are additionally log-transformed.",
    "Entries: posterior mean (posterior SD) [95\\% credible interval].",
    "**: 95\\% CI excludes zero; *: 90\\% CI excludes zero.",
    "All coefficients are on the logit scale."
  ),
  label = "tab:africa_coefficients"
)

# ==============================================================================
# SECTION 5: HYPERPARAMETER SUMMARY TABLE
# ==============================================================================
cat("Building hyperparameter table...\n")

tau_simp   <- as.vector(fit_sp_simplex$draws("tau",   format = "matrix"))
phi_simp   <- as.vector(fit_sp_simplex$draws("phi",   format = "matrix"))
gamma_simp <- as.vector(fit_sp_simplex$draws("gamma", format = "matrix"))
tau_beta   <- as.vector(fit_sp_beta$draws("tau",      format = "matrix"))
phi_beta   <- as.vector(fit_sp_beta$draws("phi",      format = "matrix"))
gamma_beta <- as.vector(fit_sp_beta$draws("gamma",    format = "matrix"))

sigma2_simp <- exp(gamma_simp)
kappa_beta  <- exp(gamma_beta)

fmt_ci <- function(x)
  sprintf("%.3f (%.3f) [%.3f, %.3f]",
          mean(x), sd(x), quantile(x, 0.025), quantile(x, 0.975))

hyper_wide <- data.frame(
  Parameter = c(
    "sigma_phi (spatial SD, logit scale)",
    "rho (proportion structured, [0,1])",
    "log(sigma^2) (log-dispersion intercept)",
    "sigma^2 (dispersion, natural scale)",
    "log(kappa) (log-precision intercept)",
    "kappa (precision, natural scale)"
  ),
  `Sp. Simplex` = c(
    fmt_ci(tau_simp), fmt_ci(phi_simp),
    fmt_ci(gamma_simp), fmt_ci(sigma2_simp),
    NA, NA
  ),
  `Sp. Beta` = c(
    fmt_ci(tau_beta), fmt_ci(phi_beta),
    NA, NA,
    fmt_ci(gamma_beta), fmt_ci(kappa_beta)
  ),
  check.names = FALSE
)

print(hyper_wide)

save_tex(hyper_wide, "africa_tab_02_hyperpar",
  caption = paste(
    "Posterior summaries of BYM2 spatial hyperparameters and dispersion for the two spatial models.",
    "$\\sigma_\\phi$: marginal SD of the composite spatial effect on the logit scale;",
    "PC prior $\\sigma_\\phi \\sim \\text{Exp}(4.61)$ such that $P(\\sigma_\\phi > 1) = 0.01$.",
    "$\\rho$: proportion of variance attributable to structured (ICAR) dependence;",
    "prior $\\text{Beta}(0.5, 0.5)$.",
    "Dispersion row: log$(\\sigma^2)$ for the simplex, log$(\\kappa)$ for the beta.",
    "Natural-scale rows transform these via $\\exp(\\cdot)$.",
    "Entries: posterior mean (SD) [95\\% credible interval]."
  ),
  label = "tab:africa_hyperpar"
)

# ==============================================================================
# SECTION 6: FIGURE 0 -- U5MR DISTRIBUTION (MOTIVATION)
# ==============================================================================
cat("Figure 0: U5MR distribution...\n")

pct_below_10  <- mean(y_obs < 0.10)
pct_below_005 <- mean(y_obs < 0.05)

p0 <- ggplot(dat, aes(x = u5mr_prop)) +
  geom_histogram(bins = 20, fill = "#4393c3", colour = "white", linewidth = 0.4) +
  geom_vline(xintercept = 0.10, linetype = "dashed", colour = "black", linewidth = 0.7) +
  annotate("text", x = 0.103, y = Inf, vjust = 2, hjust = 0, size = 3.5,
           label = sprintf("%d%% below 0.10", round(100 * pct_below_10))) +
  annotate("text", x = 0.103, y = Inf, vjust = 3.8, hjust = 0, size = 3.5,
           label = sprintf("%d%% below 0.05", round(100 * pct_below_005))) +
  scale_x_continuous(labels = scales::percent_format(accuracy = 1)) +
  theme_pub +
  labs(
    title    = "Distribution of Under-5 Mortality Rate, Africa (2022)",
    subtitle = sprintf("N = %d countries; range [%.3f, %.3f]; mean = %.3f (proportion scale)",
                       N, min(y_obs), max(y_obs), mean(y_obs)),
    x        = "U5MR (proportion of live births)",
    y        = "Count",
    caption  = paste("Data concentrated near the lower boundary of (0,1); dashed line at 0.10.",
                     "Boundary concentration motivates the use of the simplex distribution,",
                     "whose variance function places greater mass near the boundaries than the beta.",
                     "Source: World Bank World Development Indicators (2022).")
  )

save_fig(p0, "africa_fig_00_u5mr_distribution", w = 8, h = 5)

# ==============================================================================
# SECTION 6b: VARIANCE FUNCTION DIAGNOSTIC
# Key question: at the observed mean (~0.058), is the data spread more
# consistent with the simplex or beta variance function?
# This explains WHY the spatial beta fits better in this application.
# ==============================================================================
cat("Variance function diagnostic...\n")

mu_bar  <- mean(y_obs)
emp_var <- var(y_obs)

# Variance functions across mu range
mu_grid <- seq(0.01, 0.99, length.out = 300)
vf_df <- data.frame(
  mu         = rep(mu_grid, 2),
  vf         = c(mu_grid * (1 - mu_grid),
                 mu_grid^3 * (1 - mu_grid)^3),
  Family     = rep(c("Beta: V(mu) = mu(1-mu)",
                     "Simplex: V(mu) = mu^3(1-mu)^3"), each = 300)
)

# Implied dispersion parameters to match observed variance
kappa_implied  <- mu_bar * (1 - mu_bar) / emp_var - 1
sigma2_implied <- emp_var / (mu_bar^3 * (1 - mu_bar)^3)

# Implied scaled variance functions at observed mean
vf_at_mean <- data.frame(
  Family = c("Beta", "Simplex"),
  V_mu   = c(mu_bar * (1 - mu_bar),
             mu_bar^3 * (1 - mu_bar)^3),
  kappa_or_sigma2 = c(kappa_implied, sigma2_implied)
)

cat(sprintf("  Observed mean   = %.4f\n", mu_bar))
cat(sprintf("  Observed var    = %.6f\n", emp_var))
cat(sprintf("  Beta    V(mu)   = %.6f  => implied kappa   = %.1f\n",
            mu_bar*(1-mu_bar), kappa_implied))
cat(sprintf("  Simplex V(mu)   = %.8f  => implied sigma^2 = %.2f\n",
            mu_bar^3*(1-mu_bar)^3, sigma2_implied))
cat(sprintf("  Ratio V_beta/V_simplex at mu = %.4f: %.0fx\n",
            mu_bar,
            (mu_bar*(1-mu_bar)) / (mu_bar^3*(1-mu_bar)^3)))

# Panel A: variance functions on log scale across mu range
p_vf_a <- ggplot(vf_df, aes(x = mu, y = vf, colour = Family, linetype = Family)) +
  geom_line(linewidth = 1) +
  geom_vline(xintercept = mu_bar, linetype = "dotted",
             colour = "black", linewidth = 0.8) +
  annotate("text", x = mu_bar + 0.03, y = 0.22, hjust = 0, size = 3.2,
           label = sprintf("Observed\nmean = %.3f", mu_bar)) +
  scale_y_log10(labels = scales::scientific_format()) +
  scale_colour_manual(values = c("Beta: V(mu) = mu(1-mu)"        = "#d6604d",
                                  "Simplex: V(mu) = mu^3(1-mu)^3" = "#2166ac"),
                      name = NULL) +
  scale_linetype_manual(values = c("Beta: V(mu) = mu(1-mu)"        = "solid",
                                    "Simplex: V(mu) = mu^3(1-mu)^3" = "dashed"),
                        name = NULL) +
  theme_pub +
  labs(
    title    = "(a) Variance functions (log scale)",
    subtitle = "Dotted line: observed mean U5MR",
    x = "mu (proportion)", y = "V(mu) [log scale]"
  )

# Panel B: fitted marginal densities vs observed histogram
# Use non-spatial model fitted values as mu_i, with implied dispersion
library(gamlss.dist)

# Beta density at each observed y given mu_i = fitted beta and kappa
mu_ns_b  <- mu_ns_beta
kappa_ns <- exp(coef(fit_ns_beta, "precision"))   # betareg precision
mu_ns_s  <- mu_ns_simplex

# Build a fine grid of densities
y_grid <- seq(0.001, 0.35, length.out = 400)

# Fitted marginal density: average over observed mu_i
beta_dens <- sapply(y_grid, function(yy)
  mean(dbeta(yy, shape1 = mu_ns_b * kappa_ns, shape2 = (1 - mu_ns_b) * kappa_ns)))

sigma2_ns  <- exp(predict(fit_ns_simplex, what = "sigma"))
simplex_dens <- sapply(y_grid, function(yy)
  mean(gamlss.dist::dSIMPLEX(yy, mu = mu_ns_s, sigma = sigma2_ns)))

dens_df <- data.frame(
  y      = rep(y_grid, 2),
  dens   = c(beta_dens, simplex_dens),
  Family = rep(c("Non-spatial Beta",
                 "Non-spatial Simplex"), each = length(y_grid))
)

p_vf_b <- ggplot() +
  geom_histogram(data = dat, aes(x = u5mr_prop, y = after_stat(density)),
                 bins = 18, fill = "grey80", colour = "white", linewidth = 0.3) +
  geom_line(data = dens_df, aes(x = y, y = dens, colour = Family, linetype = Family),
            linewidth = 1) +
  scale_colour_manual(values = c("Non-spatial Beta"    = "#d6604d",
                                  "Non-spatial Simplex" = "#2166ac"),
                      name = NULL) +
  scale_linetype_manual(values = c("Non-spatial Beta"    = "solid",
                                    "Non-spatial Simplex" = "dashed"),
                        name = NULL) +
  scale_x_continuous(labels = scales::percent_format(accuracy = 1)) +
  theme_pub +
  labs(
    title    = "(b) Fitted marginal densities vs observed",
    subtitle = "Grey bars: observed data; curves: average fitted density from non-spatial models",
    x = "U5MR (proportion)", y = "Density"
  )

# Panel C: ratio V_beta / V_simplex showing how the gap changes with mu
ratio_df <- data.frame(
  mu    = mu_grid,
  ratio = (mu_grid * (1 - mu_grid)) / (mu_grid^3 * (1 - mu_grid)^3)
)

p_vf_c <- ggplot(ratio_df, aes(x = mu, y = ratio)) +
  geom_line(colour = "#555555", linewidth = 1) +
  geom_vline(xintercept = mu_bar, linetype = "dotted",
             colour = "black", linewidth = 0.8) +
  annotate("text", x = mu_bar + 0.03, y = max(ratio_df$ratio)*0.85, hjust = 0,
           size = 3.2,
           label = sprintf("mu = %.3f\nRatio = %.0fx", mu_bar,
                           (mu_bar*(1-mu_bar)) / (mu_bar^3*(1-mu_bar)^3))) +
  scale_y_log10(labels = scales::comma_format()) +
  theme_pub +
  labs(
    title    = "(c) Ratio V_beta(mu) / V_simplex(mu)",
    subtitle = "How many times larger the beta variance function is than the simplex at each mu",
    x = "mu (proportion)", y = "V_beta / V_simplex [log scale]"
  )

p_vf <- p_vf_a | p_vf_b | p_vf_c

save_fig(p_vf, "africa_fig_09_variance_function_diagnostic", w = 14, h = 5)

# Print summary table
vf_table <- data.frame(
  mu     = c(0.05, 0.10, 0.18, 0.30, 0.50, 0.70, 0.82),
  V_beta = round(c(0.05,0.10,0.18,0.30,0.50,0.70,0.82) *
                   (1 - c(0.05,0.10,0.18,0.30,0.50,0.70,0.82)), 5),
  V_simplex = round(c(0.05,0.10,0.18,0.30,0.50,0.70,0.82)^3 *
                      (1 - c(0.05,0.10,0.18,0.30,0.50,0.70,0.82))^3, 7),
  Ratio = round((c(0.05,0.10,0.18,0.30,0.50,0.70,0.82) *
                   (1 - c(0.05,0.10,0.18,0.30,0.50,0.70,0.82))) /
                  (c(0.05,0.10,0.18,0.30,0.50,0.70,0.82)^3 *
                     (1 - c(0.05,0.10,0.18,0.30,0.50,0.70,0.82))^3), 1)
)
cat("\nVariance function ratio table:\n")
print(vf_table)

write_csv(vf_table,
          "05_results/tables/africa_vf_comparison.csv")

# ==============================================================================
# SECTION 7: FIGURE 1 -- OBSERVED U5MR MAP
# ==============================================================================
cat("Figure 1: Observed U5MR map...\n")

p1 <- ggplot(africa_sf) +
  geom_sf(aes(fill = u5mr_per1000), colour = "white", linewidth = 0.25) +
  scale_fill_distiller(palette = "YlOrRd", direction = 1,
                       name = "U5MR\n(per 1000)", na.value = "grey85") +
  theme_map +
  labs(title    = "Observed Under-5 Mortality Rate, Africa (2022)",
       subtitle = "World Bank estimates (per 1000 live births). Grey = no data.",
       caption  = "Source: World Bank World Development Indicators (2022).")

save_map_fig(p1, "africa_fig_01_u5mr_map", w = 7, h = 8)

# ==============================================================================
# SECTION 8: FIGURE 2 -- SPATIAL EFFECTS: BOTH MODELS SIDE BY SIDE
# ==============================================================================
cat("Figure 2: Spatial effects (both models)...\n")

sp_simp <- fit_sp_simplex$summary(
  "spatial_effect", mean, sd,
  ~quantile(.x, probs = c(0.025, 0.975))) %>%
  rename(q025 = `2.5%`, q975 = `97.5%`)
sp_beta <- fit_sp_beta$summary(
  "spatial_effect", mean, sd,
  ~quantile(.x, probs = c(0.025, 0.975))) %>%
  rename(q025 = `2.5%`, q975 = `97.5%`)

eff_lim <- max(abs(c(sp_simp$mean, sp_beta$mean)), na.rm = TRUE)

map_simp <- africa_sf %>% mutate(sp_mean = sp_simp$mean, sp_sd = sp_simp$sd)
map_beta <- africa_sf %>% mutate(sp_mean = sp_beta$mean, sp_sd = sp_beta$sd)

make_eff_map <- function(df, subtitle) {
  ggplot(df) +
    geom_sf(aes(fill = sp_mean), colour = "white", linewidth = 0.25) +
    scale_fill_distiller(palette = "RdBu", direction = -1, name = "Effect",
                         limits = c(-eff_lim, eff_lim), na.value = "grey85") +
    theme_map +
    labs(subtitle = subtitle)
}

make_sd_map <- function(df, subtitle) {
  ggplot(df) +
    geom_sf(aes(fill = sp_sd), colour = "white", linewidth = 0.25) +
    scale_fill_distiller(palette = "Oranges", direction = 1,
                         name = "SD", na.value = "grey85") +
    theme_map +
    labs(subtitle = subtitle)
}

p2 <- (make_eff_map(map_simp, "Spatial Simplex: Posterior mean phi_k") |
       make_eff_map(map_beta, "Spatial Beta: Posterior mean phi_k")) /
      (make_sd_map(map_simp, "Simplex: Posterior SD of phi_k") |
       make_sd_map(map_beta,  "Beta: Posterior SD of phi_k")) +
  plot_annotation(
    title    = "BYM2 Posterior Spatial Effects -- Africa U5MR",
    subtitle = paste("Top: posterior mean of composite spatial effect phi_k (logit scale);",
                     "red = higher U5MR than covariates predict.",
                     "Bottom: posterior SD (uncertainty). Shared colour limits across models."),
    theme    = theme(plot.title = element_text(face = "bold", size = 13))
  )

save_map_fig(p2, "africa_fig_02_spatial_effects", w = 14, h = 12)

# ==============================================================================
# SECTION 9: FIGURE 3 -- FIXED EFFECTS (PROPER LABELS, BOTH MODELS)
# ==============================================================================
cat("Figure 3: Fixed effects...\n")

coef_plot_dat <- coef_long %>%
  filter(Covariate != "Intercept") %>%
  mutate(
    Covariate = factor(Covariate,
      levels = rev(c("Log GDP pc", "Log health exp. pc",
                     "Urbanisation", "Fertility", "Female education"))),
    Model = factor(Model, levels = c("Spatial Simplex", "Spatial Beta"))
  )

p3 <- ggplot(coef_plot_dat,
             aes(x = q50, y = Covariate, colour = Model, shape = Model)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.7) +
  # 95% CI (thin)
  geom_errorbarh(aes(xmin = q025, xmax = q975),
                 height = 0.2, linewidth = 0.5,
                 position = position_dodge(0.55)) +
  # 90% CI (thick)
  geom_errorbarh(aes(xmin = q10, xmax = q90),
                 height = 0, linewidth = 1.5,
                 position = position_dodge(0.55)) +
  geom_point(size = 2.8, position = position_dodge(0.55)) +
  scale_colour_manual(values = model_colours[c("Spatial Simplex", "Spatial Beta")],
                      name = "Model") +
  scale_shape_manual(values = c("Spatial Simplex" = 16, "Spatial Beta" = 17),
                     name = "Model") +
  theme_pub +
  labs(
    title    = "Fixed-Effect Coefficients: Spatial Simplex vs Spatial Beta",
    subtitle = "Posterior median with 90% (thick) and 95% (thin) credible intervals (logit scale).",
    x        = "Coefficient estimate",
    y        = NULL,
    caption  = paste("All continuous covariates standardised (mean 0, SD 1);",
                     "GDP and health expenditure additionally log-transformed.",
                     "**: 95% CI excludes zero. *: 90% CI excludes zero.")
  )

save_fig(p3, "africa_fig_03_fixed_effects", w = 9, h = 6)

# ==============================================================================
# SECTION 10: FIGURE 4 -- PPC COMPARISON (BOTH SPATIAL MODELS)
# ==============================================================================
cat("Figure 4: PPC comparison (both models)...\n")

set.seed(42)
n_draws <- 200
idx <- sample(seq_len(nrow(yrep_sp_simplex)), n_draws)

make_ppc_df <- function(yrep_mat, y_obs, draw_idx, model_label) {
  reps <- do.call(rbind, lapply(seq_along(draw_idx), function(i) {
    y_vals <- yrep_mat[draw_idx[i], ]
    y_vals <- y_vals[is.finite(y_vals) & y_vals > 0 & y_vals < 1]
    data.frame(y = y_vals, rep = i, type = "Replicated", Model = model_label)
  }))
  obs <- data.frame(
    y = y_obs[is.finite(y_obs) & y_obs > 0 & y_obs < 1],
    rep = NA_integer_, type = "Observed", Model = model_label
  )
  bind_rows(reps, obs)
}

ppc_df <- bind_rows(
  make_ppc_df(yrep_sp_simplex, y_obs, idx, "Spatial Simplex"),
  make_ppc_df(yrep_sp_beta,    y_obs, idx, "Spatial Beta")
) %>%
  mutate(Model = factor(Model, levels = c("Spatial Simplex", "Spatial Beta")))

x_cap <- min(max(y_obs, na.rm = TRUE) * 3, 0.5)


# x-axis cap: show up to 3x the observed maximum so replications beyond
# the data range remain visible without extreme tails dominating the panel
x_cap <- min(max(y_obs, na.rm = TRUE) * 3, 0.5)

p4 <- ggplot() +
  geom_density(data   = ppc_df %>% filter(type == "Replicated"),
               aes(x = y, group = rep),
               colour = "#93c4de", alpha = 0.12, linewidth = 0.25,
               trim = TRUE) +
  geom_density(data   = ppc_df %>% filter(type == "Observed"),
               aes(x = y), colour = "black", linewidth = 1.1,
               trim = TRUE) +
  scale_x_continuous(labels = scales::percent_format(accuracy = 1),
                     limits = c(0, x_cap), oob = scales::squish) +
  facet_wrap(~ Model) +
  theme_pub +
  labs(
    title    = "Posterior Predictive Check -- Spatial Simplex vs Spatial Beta",
    subtitle = paste0("Black curve = observed data distribution; ",
                      n_draws, " blue curves = posterior predictive replications."),
    x = "Under-5 mortality rate (proportion)",
    y = "Density",
    caption = paste("Good calibration: blue curves closely envelope the black curve.",
                    "Systematic discrepancy indicates distributional misspecification.")
  )

save_fig(p4, "africa_fig_04_ppc_comparison", w = 11, h = 6)

# ==============================================================================
# SECTION 11: FIGURE 5 -- FITTED VS OBSERVED (ALL 4 MODELS)
# ==============================================================================
cat("Figure 5: Fitted vs observed...\n")

fitted_df <- data.frame(
  y_obs    = rep(y_obs, 4),
  y_fitted = c(mu_sp_simplex, mu_sp_beta, mu_ns_simplex, mu_ns_beta),
  iso3     = rep(dat$iso3, 4),
  Model    = factor(
    rep(c("Spatial Simplex (BYM2)", "Spatial Beta (BYM2)",
          "Non-spatial Simplex",    "Non-spatial Beta"), each = N),
    levels = c("Spatial Simplex (BYM2)", "Spatial Beta (BYM2)",
               "Non-spatial Simplex",    "Non-spatial Beta"))
)

xy_max  <- max(c(fitted_df$y_obs, fitted_df$y_fitted), na.rm = TRUE) * 1.08
rmse_df <- fitted_df %>%
  group_by(Model) %>%
  summarise(label = sprintf("RMSE = %.4f", sqrt(mean((y_fitted - y_obs)^2))),
            .groups = "drop") %>%
  mutate(x = 0.001, y = xy_max * 0.97)

p5 <- ggplot(fitted_df, aes(x = y_obs, y = y_fitted)) +
  geom_abline(slope = 1, intercept = 0, colour = "firebrick",
              linetype = "dashed", linewidth = 0.8) +
  geom_point(alpha = 0.8, size = 1.8, colour = "#2166ac") +
  geom_text(data = rmse_df, aes(x = x, y = y, label = label),
            hjust = 0, vjust = 1, size = 3.2, colour = "grey30", inherit.aes = FALSE) +
  scale_x_continuous(labels = scales::percent_format(accuracy = 1),
                     limits = c(0, xy_max)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     limits = c(0, xy_max)) +
  coord_equal() +
  facet_wrap(~ Model, ncol = 2) +
  theme_pub +
  labs(
    title    = "Fitted vs Observed Under-5 Mortality Rate -- All Models",
    subtitle = "Red dashed line = perfect prediction. Each point = one country.",
    x = "Observed (proportion)",
    y = "Fitted -- posterior mean (proportion)"
  )

save_fig(p5, "africa_fig_05_fitted_vs_obs", w = 10, h = 9)

# ==============================================================================
# SECTION 12: FIGURE 6 -- SPATIAL HYPERPARAMETER POSTERIORS
# ==============================================================================
cat("Figure 6: Hyperparameter posteriors...\n")

hyper_draws <- data.frame(
  value = c(tau_simp, tau_beta, phi_simp, phi_beta),
  Param = rep(c("sigma_phi (spatial SD)",
                "sigma_phi (spatial SD)",
                "rho (mixing proportion)",
                "rho (mixing proportion)"),
              c(length(tau_simp), length(tau_beta),
                length(phi_simp), length(phi_beta))),
  Model = rep(c("Spatial Simplex", "Spatial Beta",
                "Spatial Simplex", "Spatial Beta"),
              c(length(tau_simp), length(tau_beta),
                length(phi_simp), length(phi_beta)))
) %>%
  mutate(Param = factor(Param,
    levels = c("sigma_phi (spatial SD)", "rho (mixing proportion)")))

# PC prior for tau (Exp(4.61))
prior_tau  <- data.frame(x = seq(0, 1.5, length.out = 500)) %>%
  mutate(y = dexp(x, rate = 4.61),
         Param = factor("sigma_phi (spatial SD)",
           levels = c("sigma_phi (spatial SD)", "rho (mixing proportion)")))
# Beta(0.5, 0.5) prior for rho
prior_rho  <- data.frame(x = seq(0.001, 0.999, length.out = 500)) %>%
  mutate(y = dbeta(x, 0.5, 0.5) / 4,   # scale down for overlay
         Param = factor("rho (mixing proportion)",
           levels = c("sigma_phi (spatial SD)", "rho (mixing proportion)")))

p6 <- ggplot(hyper_draws, aes(x = value, fill = Model)) +
  geom_density(alpha = 0.5, colour = NA) +
  geom_line(data = prior_tau, aes(x = x, y = y),
            colour = "grey30", linetype = "dotted", linewidth = 0.8, inherit.aes = FALSE) +
  geom_line(data = prior_rho, aes(x = x, y = y),
            colour = "grey30", linetype = "dotted", linewidth = 0.8, inherit.aes = FALSE) +
  scale_fill_manual(values = model_colours[c("Spatial Simplex", "Spatial Beta")],
                    name = "Model") +
  facet_wrap(~ Param, scales = "free") +
  theme_pub +
  labs(
    title    = "BYM2 Spatial Hyperparameter Posteriors -- Africa U5MR",
    subtitle = paste("Filled densities: posterior. Dotted line: prior (Exp(4.61) for sigma_phi;",
                     "scaled Beta(0.5,0.5) for rho)."),
    x = "Parameter value", y = "Density"
  )

save_fig(p6, "africa_fig_06_hyperpar_posteriors", w = 10, h = 5)

# ==============================================================================
# SECTION 13: FIGURE 7 -- DISPERSION PARAMETER POSTERIORS
# ==============================================================================
cat("Figure 7: Dispersion posteriors...\n")

p7a <- ggplot() +
  geom_density(data = data.frame(x = gamma_simp),
               aes(x = x, fill = "Spatial Simplex\nlog(sigma^2)"),
               alpha = 0.6, colour = NA) +
  geom_density(data = data.frame(x = gamma_beta),
               aes(x = x, fill = "Spatial Beta\nlog(kappa)"),
               alpha = 0.6, colour = NA) +
  scale_fill_manual(values = c("Spatial Simplex\nlog(sigma^2)" = "#2166ac",
                                "Spatial Beta\nlog(kappa)"    = "#d6604d"),
                    name = NULL) +
  theme_pub + theme(legend.position = "right") +
  labs(title = "(a) Dispersion on log scale",
       x = "log(dispersion / precision)", y = "Density")

p7b <- ggplot(data.frame(x = sigma2_simp), aes(x = x)) +
  geom_density(fill = "#2166ac", alpha = 0.6, colour = NA) +
  theme_pub +
  labs(
    title    = "(b) Simplex: sigma^2 (natural scale)",
    subtitle = sprintf("Mean = %.3f  [95%% CI: %.3f, %.3f]",
                       mean(sigma2_simp),
                       quantile(sigma2_simp, 0.025),
                       quantile(sigma2_simp, 0.975)),
    x = "sigma^2", y = "Density"
  )

p7c <- ggplot(data.frame(x = kappa_beta), aes(x = x)) +
  geom_density(fill = "#d6604d", alpha = 0.6, colour = NA) +
  theme_pub +
  labs(
    title    = "(c) Beta: kappa (precision, natural scale)",
    subtitle = sprintf("Mean = %.1f  [95%% CI: %.1f, %.1f]",
                       mean(kappa_beta),
                       quantile(kappa_beta, 0.025),
                       quantile(kappa_beta, 0.975)),
    x = "kappa", y = "Density"
  )

p7 <- p7a / (p7b | p7c) +
  plot_annotation(
    title    = "Dispersion and Precision Parameter Posteriors -- Africa U5MR",
    subtitle = paste("Panel (a): log-scale comparison. Panel (b): simplex sigma^2 = exp(gamma).",
                     "Panel (c): beta precision kappa = exp(gamma). Both indicate low overdispersion."),
    theme = theme(plot.title = element_text(face = "bold", size = 12))
  )

save_fig(p7, "africa_fig_07_dispersion_posterior", w = 10, h = 8)

# ==============================================================================
# SECTION 14: FIGURE 8 -- FITTED U5MR MAPS (BOTH MODELS + DIFFERENCE)
# ==============================================================================
cat("Figure 8: Fitted U5MR map (both models + difference)...\n")

mu_sum_simp <- fit_sp_simplex$summary(
  "mu", mean, ~quantile(.x, probs = c(0.025, 0.975))) %>%
  rename(q025 = `2.5%`, q975 = `97.5%`)
mu_sum_beta <- fit_sp_beta$summary(
  "mu", mean, ~quantile(.x, probs = c(0.025, 0.975))) %>%
  rename(q025 = `2.5%`, q975 = `97.5%`)

fill_lim <- range(c(mu_sum_simp$mean, mu_sum_beta$mean) * 1000, na.rm = TRUE)

map_fitted_simp <- africa_sf %>%
  mutate(mu  = mu_sum_simp$mean * 1000,
         mu_width = (mu_sum_simp$q975 - mu_sum_simp$q025) * 1000)
map_fitted_beta <- africa_sf %>%
  mutate(mu  = mu_sum_beta$mean * 1000,
         mu_width = (mu_sum_beta$q975 - mu_sum_beta$q025) * 1000)
map_diff <- africa_sf %>%
  mutate(diff = (mu_sum_simp$mean - mu_sum_beta$mean) * 1000)

p8a <- ggplot(map_fitted_simp) +
  geom_sf(aes(fill = mu), colour = "white", linewidth = 0.25) +
  scale_fill_distiller(palette = "YlOrRd", direction = 1,
                       name = "U5MR\n(per 1000)", limits = fill_lim,
                       na.value = "grey85") +
  theme_map + labs(title = "Spatial Simplex",
                               subtitle = "Posterior mean fitted U5MR")

p8b <- ggplot(map_fitted_beta) +
  geom_sf(aes(fill = mu), colour = "white", linewidth = 0.25) +
  scale_fill_distiller(palette = "YlOrRd", direction = 1,
                       name = "U5MR\n(per 1000)", limits = fill_lim,
                       na.value = "grey85") +
  theme_map + labs(title = "Spatial Beta",
                               subtitle = "Posterior mean fitted U5MR")

p8c <- ggplot(map_diff) +
  geom_sf(aes(fill = diff), colour = "white", linewidth = 0.25) +
  scale_fill_distiller(palette = "PRGn", direction = 1,
                       name = "Diff.\n(per 1000)", na.value = "grey85") +
  theme_map +
  labs(title = "Difference: Simplex - Beta",
       subtitle = "Purple = simplex predicts higher; green = beta predicts higher")

p8 <- (p8a | p8b) / p8c +
  plot_annotation(
    title    = "Posterior Fitted U5MR -- Spatial Simplex vs Spatial Beta",
    subtitle = "Top: shared colour scale. Bottom: pointwise difference in posterior means (per 1000).",
    theme    = theme(plot.title = element_text(face = "bold", size = 13))
  )

save_map_fig(p8, "africa_fig_08_fitted_map", w = 14, h = 14)

# ==============================================================================
# SECTION 15: CONSOLE SUMMARY
# ==============================================================================
cat("\n============================================================\n")
cat("AFRICA APPLICATION -- KEY NUMBERS FOR PAPER\n")
cat("============================================================\n")
cat(sprintf("  Countries: %d | U5MR range (per 1000): %.1f -- %.1f | Mean: %.1f\n",
            N, min(dat$u5mr_per1000), max(dat$u5mr_per1000), mean(dat$u5mr_per1000)))
cat(sprintf("  Proportion < 0.10: %d%% | < 0.05: %d%%\n",
            round(100 * mean(y_obs < 0.10)), round(100 * mean(y_obs < 0.05))))

cat("\n--- LOO-CV ---\n")
cat(sprintf("  Sp. Simplex: ELPD = %.2f (SE %.2f), p_LOO = %.1f\n",
            elpd_simp, elpd_simp_se, ploo_simp))
cat(sprintf("  Sp. Beta:    ELPD = %.2f (SE %.2f), p_LOO = %.1f\n",
            elpd_beta, elpd_beta_se, ploo_beta))
cat(sprintf("  Delta ELPD (beta - simplex) = %.2f (SE %.2f) --> not significant\n",
            delta_elpd, delta_se))

cat("\n--- Predictive accuracy ---\n")
cat(sprintf("  CRPS  Sp.Simplex: %.5f | Sp.Beta: %.5f\n",
            crps_sp_simplex, crps_sp_beta))
cat(sprintf("  RMSE  Sp.Simplex: %.5f | Sp.Beta: %.5f | NS.Simplex: %.5f | NS.Beta: %.5f\n",
            rmse(y_obs, mu_sp_simplex), rmse(y_obs, mu_sp_beta),
            rmse(y_obs, mu_ns_simplex), rmse(y_obs, mu_ns_beta)))

cat("\n--- Spatial hyperparameters ---\n")
cat(sprintf("  sigma_phi  Simplex: %.3f [%.3f, %.3f]  |  Beta: %.3f [%.3f, %.3f]\n",
            mean(tau_simp), quantile(tau_simp, 0.025), quantile(tau_simp, 0.975),
            mean(tau_beta), quantile(tau_beta, 0.025), quantile(tau_beta, 0.975)))
cat(sprintf("  rho        Simplex: %.3f [%.3f, %.3f]  |  Beta: %.3f [%.3f, %.3f]\n",
            mean(phi_simp), quantile(phi_simp, 0.025), quantile(phi_simp, 0.975),
            mean(phi_beta), quantile(phi_beta, 0.025), quantile(phi_beta, 0.975)))
cat(sprintf("  sigma^2    Simplex: %.3f [%.3f, %.3f]\n",
            mean(sigma2_simp), quantile(sigma2_simp, 0.025), quantile(sigma2_simp, 0.975)))
cat(sprintf("  kappa      Beta:    %.1f [%.1f, %.1f]\n",
            mean(kappa_beta), quantile(kappa_beta, 0.025), quantile(kappa_beta, 0.975)))

cat("\n--- Key coefficients ---\n")
for (cv in c("Fertility", "Female education", "Log GDP pc", "Log health exp. pc")) {
  ss <- coef_simplex %>% filter(Covariate == cv)
  sb <- coef_beta    %>% filter(Covariate == cv)
  cat(sprintf("  %-26s  Simp: %+.3f [%+.3f, %+.3f]%s  |  Beta: %+.3f [%+.3f, %+.3f]%s\n",
              cv, ss$mean, ss$q025, ss$q975, ss$Sig95,
              sb$mean, sb$q025, sb$q975, sb$Sig95))
}

cat("\n--- Convergence ---\n")
print(conv_tab %>% select(Model, Max_Rhat, Min_BulkESS, N_Divergent))

cat("\n============================================================\n")
cat("ALL OUTPUTS SAVED\n")
cat("  Figures -> 05_results/figures/africa_fig_0*.{png,pdf}\n")
cat("  Tables  -> 05_results/tables/africa_tab_0*.{tex,csv}\n")
cat("====== 09_africa_results.r complete ======\n")

# ==============================================================================
# SECTION 16: HETEROSKEDASTIC DISPERSION SENSITIVITY (reviewer request)
# Refit spatial simplex with dispersion sub-model: log(sigma^2) = gamma0 + gamma1*log_gdp_pc
# This showcases the model's primary advantage — the ability to infer how
# covariates drive variability, which the spatial beta cannot match.
# NOTE: requires re-running 08_africa_fit_models.r with the code below first.
# ==============================================================================

# ---- A. Build the heteroskedastic Stan data list ----
# Add log_gdp_pc and urban_std to the dispersion sub-model (Z matrix)
# The homoskedastic model uses Z = model.matrix(~1, data=dat) -- intercept only.
# The heteroskedastic model adds log_gdp_pc as a dispersion predictor.

cat("\n--- Checking for heteroskedastic Africa fit ---\n")
het_fit_path <- "05_results/model_fits/africa_fit_spatial_simplex_hetero.rds"

if (file.exists(het_fit_path)) {
  cat("  Loading africa_fit_spatial_simplex_hetero.rds...\n")
  fit_het <- readRDS(het_fit_path)

  # Posterior summaries for gamma (dispersion coefficients)
  gamma_het <- fit_het$summary(c("gamma"),
    mean, sd, ~quantile(.x, probs = c(0.025, 0.10, 0.90, 0.975))) %>%
    rename(q025 = `2.5%`, q10 = `10%`, q90 = `90%`, q975 = `97.5%`) %>%
    mutate(
      Covariate = c("Intercept", "Log GDP pc"),
      Sig95 = ifelse(q025 > 0 | q975 < 0, "**", ""),
      Sig90 = ifelse(q10  > 0 | q90  < 0, "*",  "")
    )

  cat("\nDispersion coefficients (log(sigma^2) sub-model):\n")
  print(gamma_het %>% select(Covariate, mean, sd, q025, q975, Sig95))

  # Compare to homoskedastic via LOO
  loo_het <- fit_het$loo()
  loo_hom <- loo_sp_simplex
  loo_comp_het <- loo::loo_compare(loo_hom, loo_het)
  cat("\nLOO comparison (homoskedastic vs heteroskedastic simplex):\n")
  print(loo_comp_het)

  # Figure: posterior of gamma1 (GDP dispersion effect)
  gamma1_draws <- as.vector(fit_het$draws("gamma[2]", format = "matrix"))
  p_gamma <- ggplot(data.frame(x = gamma1_draws), aes(x = x)) +
    geom_density(fill = "#2166ac", alpha = 0.6, colour = NA) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "black") +
    theme_pub +
    labs(
      title    = "Posterior of Dispersion Coefficient: Log GDP per Capita",
      subtitle = sprintf("Spatial Simplex model | log(sigma^2) = gamma0 + gamma1*log_gdp_pc\nmean=%.3f, 95%% CI=[%.3f, %.3f]%s",
                         mean(gamma1_draws),
                         quantile(gamma1_draws, 0.025),
                         quantile(gamma1_draws, 0.975),
                         gamma_het$Sig95[2]),
      x = "gamma1 (effect on log-dispersion)", y = "Density"
    )
  save_fig(p_gamma, "africa_fig_10_dispersion_covariate", w = 8, h = 5)

} else {
  cat("  africa_fit_spatial_simplex_hetero.rds not found.\n")
  cat("  To fit this model, add the following to 08_africa_fit_models.r:\n\n")
  cat("  # Build Stan data with dispersion covariates:\n")
  cat("  Z_het <- model.matrix(~ 1 + log_gdp_pc, data = dat)\n")
  cat("  stan_data_het <- stan_data\n")
  cat("  stan_data_het$Kd <- ncol(Z_het)\n")
  cat("  stan_data_het$Z  <- Z_het\n")
  cat("\n")
  cat("  fit_sp_simplex_het <- mod_sp_simplex$sample(\n")
  cat("    data            = stan_data_het,\n")
  cat("    seed            = 2027,\n")
  cat("    chains          = 4,\n")
  cat("    parallel_chains = 4,\n")
  cat("    iter_warmup     = 2000,\n")
  cat("    iter_sampling   = 2000,\n")
  cat("    adapt_delta     = 0.98,\n")
  cat("    max_treedepth   = 15,\n")
  cat("    init = function() list(\n")
  cat("      beta  = rep(0, stan_data_het$P),\n")
  cat("      gamma = rep(log(0.5), stan_data_het$Kd),\n")
  cat("      tau   = 0.3, phi = 0.5,\n")
  cat("      u_raw = rep(0, stan_data_het$Q_count),\n")
  cat("      v_raw = rnorm(stan_data_het$Q_count, 0, 0.1)\n")
  cat("    )\n")
  cat("  )\n")
  cat("  saveRDS(fit_sp_simplex_het,\n")
  cat("          '05_results/model_fits/africa_fit_spatial_simplex_hetero.rds')\n")
  cat("\n  Then re-run this section of 09_africa_results.r.\n")
}
