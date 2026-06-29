# ==============================================================================
# FILE: 04_R/06_plots.r
# PURPOSE: All publication-quality figures for the thesis and papers
#
# FIGURES PRODUCED:
#   fig_01_coverage_map.png        <- Observed ward-level immunisation coverage
#   fig_02_fitted_vs_observed.png  <- Fitted vs observed for all 4 models
#   fig_03_spatial_effects.png     <- Posterior mean spatial effects (simplex)
#   fig_04_residuals.png           <- Residual diagnostics (4 panels)
#   fig_05_ppc.png                 <- Posterior predictive check (simplex)
#   fig_06_fixed_effects.png       <- Coefficient plot (simplex vs beta)
#   fig_07_tau_phi_posterior.png   <- Spatial hyperparameter posteriors
#
# INPUTS: Fitted model objects from 05_results/model_fits/
#         Cleaned data from 02_data/processed/
# OUTPUTS: All figures to 05_results/figures/
# ==============================================================================

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
setwd("..")

suppressPackageStartupMessages({
  library(cmdstanr)
  library(sf)
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(tidyr)
  library(posterior)
  library(patchwork)    # install.packages("patchwork") for multi-panel figures
})

cat("====== 06_plots.r ======\n\n")

# Theme for all plots
theme_phd <- theme_minimal(base_size = 12) +
  theme(
    plot.title    = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(colour = "grey40", size = 10),
    strip.text    = element_text(face = "bold"),
    legend.position = "right"
  )

# ------------------------------------------------------------------------------
# 1. Load data and models
# ------------------------------------------------------------------------------
cat("Loading data and fitted models...\n")

wards          <- readr::read_csv("02_data/processed/wards_clean.csv",
                                  show_col_types = FALSE)
wards_sf       <- sf::st_read("02_data/raw/Oyo_Kwara_Wards 1.shp", quiet = TRUE)
fit_sp_simplex <- readRDS("05_results/model_fits/fit_spatial_simplex.rds")
fit_sp_beta    <- readRDS("05_results/model_fits/fit_spatial_beta.rds")
fit_ns_simplex <- readRDS("05_results/model_fits/fit_nonspatial_simplex.rds")
fit_ns_beta    <- readRDS("05_results/model_fits/fit_nonspatial_beta.rds")

y_obs <- wards$coverage
cat("  Loaded.\n\n")

# Posterior means
mu_sp_simplex <- fit_sp_simplex$summary("mu")$mean
mu_sp_beta    <- fit_sp_beta$summary("mu")$mean
mu_ns_simplex <- fitted(fit_ns_simplex)
mu_ns_beta    <- fitted(fit_ns_beta)

# ------------------------------------------------------------------------------
# Figure 1: Observed coverage map
# ------------------------------------------------------------------------------
cat("Producing Figure 1: Observed coverage map...\n")

map_data <- wards_sf %>%
  left_join(wards %>% select(region_id, coverage, arm), by = "region_id")

fig1 <- ggplot(map_data) +
  geom_sf(aes(fill = coverage), colour = "white", linewidth = 0.1) +
  scale_fill_distiller(
    palette  = "RdYlGn",
    direction = 1,
    name     = "Coverage",
    labels   = scales::percent_format(accuracy = 1)
  ) +
  theme_phd +
  theme(axis.text = element_blank(), axis.ticks = element_blank(),
        panel.grid = element_blank()) +
  labs(
    title    = "Ward-Level Routine Immunisation Coverage",
    subtitle = "Oyo and Kwara States, Nigeria (CRT data)"
  )

ggsave("05_results/figures/fig_01_coverage_map.png", fig1,
       width = 8, height = 7, dpi = 200)
cat("  Saved: fig_01_coverage_map.png\n")

# ------------------------------------------------------------------------------
# Figure 2: Fitted vs observed (all 4 models)
# ------------------------------------------------------------------------------
cat("Producing Figure 2: Fitted vs observed...\n")

fitted_df <- data.frame(
  y_obs     = rep(y_obs, 4),
  y_fitted  = c(mu_sp_simplex, mu_sp_beta, mu_ns_simplex, mu_ns_beta),
  Model     = rep(
    c("Spatial Simplex (BYM2)", "Spatial Beta (BYM2)",
      "Non-spatial Simplex",    "Non-spatial Beta"),
    each = length(y_obs)
  )
) %>%
  mutate(Model = factor(Model, levels = c(
    "Spatial Simplex (BYM2)", "Non-spatial Simplex",
    "Spatial Beta (BYM2)",    "Non-spatial Beta"
  )))

fig2 <- ggplot(fitted_df, aes(x = y_obs, y = y_fitted)) +
  geom_point(alpha = 0.4, size = 0.8, colour = "#2c7bb6") +
  geom_abline(intercept = 0, slope = 1, colour = "red", linetype = "dashed") +
  facet_wrap(~ Model, ncol = 2) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  theme_phd +
  labs(
    title    = "Fitted vs Observed Immunisation Coverage",
    subtitle = "Red dashed line = perfect prediction",
    x        = "Observed coverage",
    y        = "Posterior mean (fitted)"
  )

ggsave("05_results/figures/fig_02_fitted_vs_observed.png", fig2,
       width = 8, height = 7, dpi = 200)
cat("  Saved: fig_02_fitted_vs_observed.png\n")

# ------------------------------------------------------------------------------
# Figure 3: Spatial effects map (spatial simplex model)
# ------------------------------------------------------------------------------
cat("Producing Figure 3: Spatial effects map...\n")

spatial_eff_mean <- fit_sp_simplex$summary("spatial_effect")$mean
spatial_eff_sd   <- fit_sp_simplex$summary("spatial_effect")$sd

map_spatial <- wards_sf %>%
  mutate(
    spatial_eff_mean = spatial_eff_mean,
    spatial_eff_sd   = spatial_eff_sd
  )

fig3a <- ggplot(map_spatial) +
  geom_sf(aes(fill = spatial_eff_mean), colour = "white", linewidth = 0.1) +
  scale_fill_distiller(palette = "RdBu", name = "Effect") +
  theme_phd +
  theme(axis.text = element_blank(), panel.grid = element_blank()) +
  labs(title = "Posterior Mean Spatial Effects", subtitle = "Spatial Simplex model")

fig3b <- ggplot(map_spatial) +
  geom_sf(aes(fill = spatial_eff_sd), colour = "white", linewidth = 0.1) +
  scale_fill_distiller(palette = "Oranges", direction = 1, name = "SD") +
  theme_phd +
  theme(axis.text = element_blank(), panel.grid = element_blank()) +
  labs(title = "Posterior SD of Spatial Effects", subtitle = "Uncertainty map")

fig3 <- fig3a + fig3b
ggsave("05_results/figures/fig_03_spatial_effects.png", fig3,
       width = 12, height = 6, dpi = 200)
cat("  Saved: fig_03_spatial_effects.png\n")

# ------------------------------------------------------------------------------
# Figure 4: Residual diagnostics (spatial simplex)
# ------------------------------------------------------------------------------
cat("Producing Figure 4: Residual diagnostics...\n")

sigma2_est <- exp(fit_sp_simplex$summary("gamma")$mean[1])
resid_sp   <- (y_obs - mu_sp_simplex) /
              sqrt(sigma2_est * mu_sp_simplex^3 * (1 - mu_sp_simplex)^3)

resid_df <- data.frame(
  fitted   = mu_sp_simplex,
  residual = resid_sp,
  y_obs    = y_obs
)

fig4a <- ggplot(resid_df, aes(x = fitted, y = residual)) +
  geom_point(alpha = 0.4, size = 0.9) +
  geom_hline(yintercept = 0, colour = "red", linetype = "dashed") +
  theme_phd + labs(title = "Residuals vs Fitted", x = "Fitted", y = "Pearson residual")

fig4b <- ggplot(resid_df, aes(x = residual)) +
  geom_histogram(bins = 30, fill = "#2c7bb6", colour = "white", alpha = 0.8) +
  theme_phd + labs(title = "Residual Histogram", x = "Pearson residual", y = "Count")

fig4c <- ggplot(resid_df, aes(sample = residual)) +
  stat_qq() + stat_qq_line(colour = "red") +
  theme_phd + labs(title = "Normal Q-Q Plot", x = "Theoretical", y = "Sample")

fig4d <- ggplot(resid_df, aes(x = y_obs, y = residual)) +
  geom_point(alpha = 0.4, size = 0.9) +
  geom_hline(yintercept = 0, colour = "red", linetype = "dashed") +
  theme_phd + labs(title = "Residuals vs Observed", x = "Observed y", y = "Pearson residual")

fig4 <- (fig4a + fig4b) / (fig4c + fig4d)
ggsave("05_results/figures/fig_04_residuals.png", fig4,
       width = 10, height = 8, dpi = 200)
cat("  Saved: fig_04_residuals.png\n")

# ------------------------------------------------------------------------------
# Figure 5: Posterior predictive check (spatial simplex)
# ------------------------------------------------------------------------------
cat("Producing Figure 5: Posterior predictive check...\n")

y_rep_draws <- fit_sp_simplex$draws("y_rep", format = "matrix")
# Use 100 random draws for the PPC overlay
set.seed(42)
draw_idx <- sample(1:nrow(y_rep_draws), 100)

ppc_df <- data.frame(y = y_obs, type = "Observed")
for (i in draw_idx) {
  ppc_df <- rbind(ppc_df,
    data.frame(y = y_rep_draws[i, ], type = "Replicated"))
}

fig5 <- ggplot() +
  geom_density(data = ppc_df %>% filter(type == "Replicated"),
               aes(x = y, group = interaction(type)),
               colour = "#a6cee3", alpha = 0.05, linewidth = 0.3) +
  geom_density(data = ppc_df %>% filter(type == "Observed"),
               aes(x = y), colour = "black", linewidth = 1) +
  theme_phd +
  labs(
    title    = "Posterior Predictive Check — Spatial Simplex Model",
    subtitle = "Black = observed; blue lines = 100 posterior replications",
    x        = "Coverage (y)",
    y        = "Density"
  )

ggsave("05_results/figures/fig_05_ppc.png", fig5,
       width = 8, height = 5, dpi = 200)
cat("  Saved: fig_05_ppc.png\n")

# ------------------------------------------------------------------------------
# Figure 6: Fixed effects coefficient plot (simplex vs beta)
# ------------------------------------------------------------------------------
cat("Producing Figure 6: Fixed effects comparison...\n")

coef_simplex <- fit_sp_simplex$summary("beta",
    ~quantile(.x, probs = c(0.025, 0.5, 0.975))) %>%
  mutate(Model = "Spatial Simplex",
         var   = colnames(wards %>% select(starts_with("arm"), starts_with("settle"),
                                           ends_with("_std")))[1:n()])

coef_beta <- fit_sp_beta$summary("beta",
    ~quantile(.x, probs = c(0.025, 0.5, 0.975))) %>%
  mutate(Model = "Spatial Beta",
         var   = coef_simplex$var)

coef_all <- bind_rows(coef_simplex, coef_beta)

fig6 <- ggplot(coef_all, aes(x = `50%`, y = var, colour = Model)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_errorbarh(aes(xmin = `2.5%`, xmax = `97.5%`),
                 height = 0.2, position = position_dodge(0.5)) +
  geom_point(size = 2.5, position = position_dodge(0.5)) +
  scale_colour_manual(values = c("Spatial Simplex" = "#2c7bb6",
                                  "Spatial Beta"    = "#d7191c")) +
  theme_phd +
  labs(
    title    = "Fixed Effects: Spatial Simplex vs Spatial Beta",
    subtitle = "Posterior median with 95% credible intervals",
    x        = "Coefficient estimate (logit scale)",
    y        = NULL
  )

ggsave("05_results/figures/fig_06_fixed_effects.png", fig6,
       width = 9, height = 6, dpi = 200)
cat("  Saved: fig_06_fixed_effects.png\n")

# ------------------------------------------------------------------------------
# Figure 7: Spatial hyperparameter posteriors (tau and phi)
# ------------------------------------------------------------------------------
cat("Producing Figure 7: Spatial hyperparameter posteriors...\n")

tau_draws_s <- as.vector(fit_sp_simplex$draws("tau", format = "matrix"))
phi_draws_s <- as.vector(fit_sp_simplex$draws("phi", format = "matrix"))
tau_draws_b <- as.vector(fit_sp_beta$draws("tau",    format = "matrix"))
phi_draws_b <- as.vector(fit_sp_beta$draws("phi",    format = "matrix"))

hyper_df <- data.frame(
  value = c(tau_draws_s, tau_draws_b, phi_draws_s, phi_draws_b),
  param = rep(c("tau (scale)", "tau (scale)", "phi (mixing)", "phi (mixing)"),
              c(length(tau_draws_s), length(tau_draws_b),
                length(phi_draws_s), length(phi_draws_b))),
  Model = rep(c("Spatial Simplex", "Spatial Beta",
                "Spatial Simplex", "Spatial Beta"),
              c(length(tau_draws_s), length(tau_draws_b),
                length(phi_draws_s), length(phi_draws_b)))
)

fig7 <- ggplot(hyper_df, aes(x = value, fill = Model)) +
  geom_density(alpha = 0.5) +
  facet_wrap(~ param, scales = "free") +
  scale_fill_manual(values = c("Spatial Simplex" = "#2c7bb6",
                                 "Spatial Beta"   = "#d7191c")) +
  theme_phd +
  labs(
    title    = "Posterior Distributions of BYM2 Spatial Hyperparameters",
    subtitle = "tau = overall spatial scale;  phi = fraction of structured variation",
    x        = "Parameter value",
    y        = "Density"
  )

ggsave("05_results/figures/fig_07_tau_phi_posterior.png", fig7,
       width = 9, height = 5, dpi = 200)
cat("  Saved: fig_07_tau_phi_posterior.png\n")

cat("\nAll figures saved to 05_results/figures/\n")
cat("====== 06_plots.r complete ======\n")
