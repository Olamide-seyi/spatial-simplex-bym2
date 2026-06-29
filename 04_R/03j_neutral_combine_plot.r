# ==============================================================================
# FILE: 04_R/03j_neutral_combine_plot.r
# PURPOSE: Combine neutral simulation results, clean unconverged replicates,
#          and produce ALL publication-ready figures and tables for paper + thesis.
#
# BASED ON: Morris, White & Crowther (2019) ADEMP framework for simulation studies.
# Typical outputs for new spatial model papers follow: Riebler et al. (2016),
# Michal et al. (2025), Kalhori et al. (2018), Espinheira et al. (2019).
#
# FIGURES saved to 05_results/figures/
#   paper_fig_01_coverage_by_dgp       -- Main: 90% CI coverage across DGPs x models
#   paper_fig_02_coef_bias_rmse        -- Fixed-effect bias and RMSE by coefficient
#   paper_fig_03_hyperpar_recovery     -- Tau bias, phi bias, spatial correlation
#   paper_fig_04_boundary_coverage     -- Boundary scenario coverage
#   paper_fig_05_heteroskedastic       -- Beta & gamma recovery (key simplex advantage)
#   paper_fig_06_contamination         -- Contamination robustness
#   paper_fig_07_crps                  -- Predictive accuracy (CRPS)
#   supp_fig_01_spatial_cor            -- Spatial effect recovery heatmap
#   supp_fig_02_rmse_full              -- Full RMSE across all scenarios
#   supp_fig_03_convergence            -- Convergence rates (% Rhat failures)
#
# TABLES saved to 05_results/tables/
#   paper_tab_01_main.tex / .csv       -- Main performance: coverage, RMSE, CRPS
#   paper_tab_02_hyperpar.tex / .csv   -- Hyperparameter recovery: tau & phi bias
#   paper_tab_03_sensitivity.tex / .csv-- Sensitivity: heteroskedastic + contamination
#   supp_tab_01_coef_detail.tex / .csv -- Per-coefficient detail table
# ==============================================================================

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
setwd("..")   # move up to project root

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(ggplot2)
  library(patchwork); library(scales); library(knitr); library(kableExtra)
})

dir.create("05_results/simulation/neutral", showWarnings = FALSE, recursive = TRUE)
dir.create("05_results/figures",            showWarnings = FALSE, recursive = TRUE)
dir.create("05_results/tables",             showWarnings = FALSE, recursive = TRUE)

cat("====== 03j_neutral_combine_plot.r ======\n\n")

# ==============================================================================
# SECTION 0: HELPERS & SHARED SETTINGS
# ==============================================================================

# ---- Factor levels (consistent ordering throughout) ----
dgp_levels    <- c("Simplex", "Beta_Mild", "Beta_Severe")
dgp_labels    <- c("DGP1: Simplex\n(Correct spec.)",
                   "DGP2: Beta mild\n(kappa = 20)",
                   "DGP3: Beta severe\n(kappa = 5)")
dgp_short     <- c("DGP1\n(Simplex)", "DGP2\n(Beta mild)", "DGP3\n(Beta severe)")
sample_levels <- c("Small", "Medium", "Large")
spatial_levels<- c("Weak", "Strong")
model_levels  <- c("Spatial_Simplex", "Spatial_Beta", "NonSpatial_Simplex")
model_labels  <- c("Spatial Simplex", "Spatial Beta", "Non-spatial Simplex")

# ---- Colour palette (colour-blind friendly) ----
model_colours <- c(
  "Spatial_Simplex"    = "#2166ac",   # blue
  "Spatial_Beta"       = "#d6604d",   # red-orange
  "NonSpatial_Simplex" = "#4dac26"    # green
)
model_shapes  <- c("Spatial_Simplex" = 16, "Spatial_Beta" = 17,
                   "NonSpatial_Simplex" = 15)

# ---- Publication theme ----
theme_pub <- theme_bw(base_size = 11) +
  theme(
    plot.title       = element_text(face = "bold", size = 12),
    plot.subtitle    = element_text(colour = "grey30", size = 10),
    plot.caption     = element_text(colour = "grey50", size = 8, hjust = 0),
    strip.background = element_rect(fill = "grey92", colour = "grey60"),
    strip.text       = element_text(face = "bold", size = 10),
    legend.position  = "bottom",
    legend.title     = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "grey88"),
    axis.text        = element_text(size = 9)
  )

# ---- Save helper: saves both PNG (for submission) and PDF (for thesis) ----
save_fig <- function(plot, name, w = 10, h = 6) {
  base <- file.path("05_results/figures", name)
  ggsave(paste0(base, ".png"), plot, width = w, height = h, dpi = 300)
  ggsave(paste0(base, ".pdf"), plot, width = w, height = h)
  cat(sprintf("  Saved: %s.png / .pdf\n", name))
}

# ---- LaTeX table helper ----
save_tex <- function(df, name, caption, label, digits = 3,
                     font_size = 9, longtable = FALSE) {
  path_tex <- file.path("05_results/tables", paste0(name, ".tex"))
  path_csv <- file.path("05_results/tables", paste0(name, ".csv"))
  write_csv(df, path_csv)
  kbl(df, format = "latex", booktabs = TRUE, digits = digits,
      caption = caption, label = label, longtable = longtable,
      linesep = "") %>%
    kable_styling(font_size = font_size,
                  latex_options = c("hold_position",
                                    if (longtable) "repeat_header" else "scale_down")) %>%
    save_kable(path_tex)
  cat(sprintf("  Saved: %s.tex / .csv\n", name))
}

# ---- MCSE helpers (Morris et al. 2019) ----
mcse_mean  <- function(x) sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))
mcse_cover <- function(p, n) sqrt(p * (1 - p) / n)
mcse_rmse  <- function(mse_vec) {
  # delta method for sqrt(mean(x^2))
  mse  <- mean(mse_vec, na.rm = TRUE)
  sqrt(var(mse_vec, na.rm = TRUE) / (4 * mse * sum(!is.na(mse_vec))))
}

# ==============================================================================
# SECTION 1: LOAD ALL RESULT FILES
# ==============================================================================
cat("Loading result files...\n")

base_dir <- "05_results/simulation/neutral/"

read_safe <- function(path, tag) {
  if (!file.exists(path)) {
    cat(sprintf("  Missing: %s\n", basename(path))); return(NULL)
  }
  read_csv(path, show_col_types = FALSE, guess_max = Inf) %>%
    mutate(Scenario_Type = tag)
}

# Standard DGPs
std_scalar <- bind_rows(lapply(1:3, function(i)
  read_safe(paste0(base_dir, "neutral_scalar_dgp", i, ".csv"), "Standard")))
std_coef   <- bind_rows(lapply(1:3, function(i)
  read_safe(paste0(base_dir, "neutral_coef_dgp", i, ".csv"),   "Standard")))

# Upper boundary
bu_scalar  <- bind_rows(lapply(1:3, function(i)
  read_safe(paste0(base_dir, "neutral_scalar_dgp", i, "_boundary.csv"), "Boundary_Upper")))
bu_coef    <- bind_rows(lapply(1:3, function(i)
  read_safe(paste0(base_dir, "neutral_coef_dgp", i, "_boundary.csv"),   "Boundary_Upper")))

# Lower boundary
bl_scalar  <- bind_rows(lapply(1:3, function(i)
  read_safe(paste0(base_dir, "neutral_scalar_dgp", i, "_lower.csv"), "Boundary_Lower")))
bl_coef    <- bind_rows(lapply(1:3, function(i)
  read_safe(paste0(base_dir, "neutral_coef_dgp", i, "_lower.csv"),   "Boundary_Lower")))

# Heteroskedastic (different column structure -- kept separate)
het_scalar <- read_safe(paste0(base_dir, "neutral_scalar_heteroskedastic.csv"), "Heteroskedastic")
het_coef   <- read_safe(paste0(base_dir, "neutral_coef_heteroskedastic.csv"),   "Heteroskedastic")

# Contamination
cr_scalar  <- read_safe(paste0(base_dir, "neutral_scalar_contamination_random.csv"),   "Contamination_Random")
cr_coef    <- read_safe(paste0(base_dir, "neutral_coef_contamination_random.csv"),     "Contamination_Random")
cb_scalar  <- read_safe(paste0(base_dir, "neutral_scalar_contamination_boundary.csv"), "Contamination_Boundary")
cb_coef    <- read_safe(paste0(base_dir, "neutral_coef_contamination_boundary.csv"),   "Contamination_Boundary")

# Combined main scalar (std + boundary; NOT het -- different columns)
scalar_main <- bind_rows(std_scalar, bu_scalar, bl_scalar,
                         cr_scalar, cb_scalar)
coef_main   <- bind_rows(std_coef,   bu_coef,   bl_coef,
                         cr_coef,   cb_coef)

cat(sprintf("  Main scalar rows: %d | Main coef rows: %d\n",
            nrow(scalar_main), nrow(coef_main)))

# ==============================================================================
# SECTION 2: CLEAN -- REMOVE NON-CONVERGED REPLICATES
# ==============================================================================
cat("\nCleaning: removing replicates with > 10% poor R-hat...\n")

clean_scalar <- function(df) {
  if (is.null(df) || !"Pct_Rhat_Bad" %in% names(df)) return(df)
  df %>% filter(replace_na(Pct_Rhat_Bad, 0) <= 10)
}
clean_coef <- function(df) {
  if (is.null(df) || !"Pct_Rhat_Bad" %in% names(df)) return(df)
  df %>% filter(replace_na(Pct_Rhat_Bad, 0) <= 10)
}

n_before       <- nrow(scalar_main)
scalar_main    <- clean_scalar(scalar_main)
coef_main      <- clean_coef(coef_main)
het_scalar     <- clean_scalar(het_scalar)
het_coef       <- clean_coef(het_coef)
cat(sprintf("  Retained %d / %d main scalar rows (%.1f%%)\n",
            nrow(scalar_main), n_before, 100 * nrow(scalar_main) / n_before))

# ---- Factor ordering ----
relevel_all <- function(df) {
  if ("DGP" %in% names(df))
    df$DGP <- factor(df$DGP, levels = dgp_levels, labels = dgp_levels)
  if ("Sample" %in% names(df))
    df$Sample <- factor(df$Sample, levels = sample_levels)
  if ("Spatial_Cfg" %in% names(df))
    df$Spatial_Cfg <- factor(df$Spatial_Cfg, levels = spatial_levels)
  if ("Model" %in% names(df))
    df$Model <- factor(df$Model, levels = model_levels, labels = model_levels)
  df
}

scalar_main <- relevel_all(scalar_main)
coef_main   <- relevel_all(coef_main)
het_scalar  <- relevel_all(het_scalar)
het_coef    <- relevel_all(het_coef)

# ---- Save cleaned combined files ----
write_csv(scalar_main, paste0(base_dir, "neutral_scalar_all_clean.csv"))
write_csv(coef_main,   paste0(base_dir, "neutral_coef_all_clean.csv"))
cat("  Cleaned CSVs saved.\n\n")

# ==============================================================================
# SECTION 3: COMPUTE SUMMARIES WITH MONTE CARLO STANDARD ERRORS
# ==============================================================================
cat("Computing summaries...\n")

# ---- 3a. Scalar summary: main DGPs (std only) ----
std_scalar_sum <- scalar_main %>%
  filter(Scenario_Type == "Standard") %>%
  group_by(Model, DGP, Sample, Spatial_Cfg) %>%
  summarise(
    N            = n(),
    Mean_RMSE    = mean(RMSE, na.rm = TRUE),
    MCSE_RMSE    = mcse_mean(RMSE),
    Mean_Cover90 = mean(Avg_Cover90, na.rm = TRUE),
    MCSE_Cover90 = mcse_cover(mean(Avg_Cover90, na.rm = TRUE), sum(!is.na(Avg_Cover90))),
    Mean_CRPS    = mean(CRPS, na.rm = TRUE),
    MCSE_CRPS    = mcse_mean(CRPS),
    Mean_SpatCor = mean(Spatial_Cor, na.rm = TRUE),
    MCSE_SpatCor = mcse_mean(Spatial_Cor),
    Mean_TauBias = mean(Tau_Bias, na.rm = TRUE),
    MCSE_TauBias = mcse_mean(Tau_Bias),
    Mean_PhiBias = mean(Phi_Bias, na.rm = TRUE),
    MCSE_PhiBias = mcse_mean(Phi_Bias),
    .groups = "drop"
  )

# ---- 3b. Coefficient summary: main DGPs (std only) ----
std_coef_sum <- coef_main %>%
  filter(Scenario_Type == "Standard") %>%
  group_by(Model, DGP, Sample, Spatial_Cfg, Coef) %>%
  summarise(
    N         = n(),
    True_Val  = first(True_Value),
    Mean_Bias = mean(Bias, na.rm = TRUE),
    MCSE_Bias = mcse_mean(Bias),
    RMSE      = sqrt(mean(Bias^2, na.rm = TRUE)),
    Cover90   = mean(Cover90, na.rm = TRUE),
    MCSE_Cov  = mcse_cover(mean(Cover90, na.rm = TRUE), sum(!is.na(Cover90))),
    .groups   = "drop"
  ) %>%
  # Average across the 5 coefficients for a scalar summary per cell
  group_by(Model, DGP, Sample, Spatial_Cfg) %>%
  mutate(Mean_Cover90_avg = mean(Cover90, na.rm = TRUE),
         Mean_Bias_avg    = mean(Mean_Bias, na.rm = TRUE),
         RMSE_avg         = mean(RMSE, na.rm = TRUE))

# ---- 3c. Heteroskedastic summary ----
het_sum <- het_scalar %>%
  group_by(Model, Sample, Spatial_Cfg) %>%
  summarise(
    N                 = n(),
    Mean_RMSE_Beta    = mean(RMSE_Beta,        na.rm = TRUE),
    Mean_RMSE_Gamma   = mean(RMSE_Gamma,       na.rm = TRUE),
    Mean_Cover90_Beta = mean(Avg_Cover90_Beta,  na.rm = TRUE),
    Mean_Cover90_Gamma= mean(Avg_Cover90_Gamma, na.rm = TRUE),
    Mean_CRPS         = mean(CRPS,             na.rm = TRUE),
    Mean_SpatCor      = mean(Spatial_Cor,      na.rm = TRUE),
    Mean_TauBias      = mean(Tau_Bias,         na.rm = TRUE),
    Mean_PhiBias      = mean(Phi_Bias,         na.rm = TRUE),
    .groups = "drop"
  )

# ---- 3d. Contamination summary ----
cont_sum <- scalar_main %>%
  filter(Scenario_Type %in% c("Contamination_Random", "Contamination_Boundary")) %>%
  filter(Model %in% c("Spatial_Simplex", "Spatial_Beta")) %>%
  group_by(Model, DGP, Spatial_Cfg, Scenario_Type) %>%
  summarise(
    N            = n(),
    Mean_RMSE    = mean(RMSE, na.rm = TRUE),
    Mean_Cover90 = mean(Avg_Cover90, na.rm = TRUE),
    Mean_CRPS    = mean(CRPS, na.rm = TRUE),
    Mean_SpatCor = mean(Spatial_Cor, na.rm = TRUE),
    .groups = "drop"
  )

# ---- 3e. Boundary summary ----
bnd_sum <- scalar_main %>%
  filter(Scenario_Type %in% c("Boundary_Upper", "Boundary_Lower")) %>%
  filter(Model %in% c("Spatial_Simplex", "Spatial_Beta")) %>%
  group_by(Model, DGP, Sample, Spatial_Cfg, Scenario_Type) %>%
  summarise(
    N            = n(),
    Mean_RMSE    = mean(RMSE, na.rm = TRUE),
    Mean_Cover90 = mean(Avg_Cover90, na.rm = TRUE),
    Mean_CRPS    = mean(CRPS, na.rm = TRUE),
    .groups = "drop"
  )

cat("  Summaries computed.\n\n")

# ==============================================================================
# SECTION 4: PAPER FIGURE 1 -- MAIN COVERAGE RESULTS
# Faceted by DGP (rows) x Spatial_Cfg (columns), x = Sample, y = coverage,
# colour/shape = Model. Reference line at 0.90.
# This is THE central figure of the paper.
# ==============================================================================
cat("Figure 1: Main coverage results...\n")

cov_dat <- std_scalar_sum %>%
  filter(Model %in% c("Spatial_Simplex", "Spatial_Beta")) %>%
  mutate(
    DGP_label = factor(DGP, levels = dgp_levels, labels = dgp_labels),
    Spatial_label = paste("Spatial:", Spatial_Cfg)
  )

p1 <- ggplot(cov_dat, aes(x = Sample, y = Mean_Cover90,
                           colour = Model, shape = Model, group = Model)) +
  geom_hline(yintercept = 0.90, linetype = "dashed", colour = "black", linewidth = 0.7) +
  geom_errorbar(aes(ymin = Mean_Cover90 - 2 * MCSE_Cover90,
                    ymax = Mean_Cover90 + 2 * MCSE_Cover90),
                width = 0.15, linewidth = 0.5,
                position = position_dodge(0.4)) +
  geom_line(position = position_dodge(0.4), linewidth = 0.6, alpha = 0.8) +
  geom_point(position = position_dodge(0.4), size = 3) +
  scale_colour_manual(values = model_colours,
                      labels = c("Spatial Simplex", "Spatial Beta"),
                      name = "Model") +
  scale_shape_manual(values = model_shapes,
                     labels = c("Spatial Simplex", "Spatial Beta"),
                     name = "Model") +
  scale_y_continuous(limits = c(0.55, 1.00),
                     breaks  = seq(0.60, 1.00, by = 0.10),
                     labels  = percent_format(accuracy = 1)) +
  facet_grid(DGP_label ~ Spatial_label) +
  theme_pub +
  labs(
    title    = "90% Credible Interval Coverage Across Data-Generating Processes",
    subtitle = "Dashed line: 90% nominal target. Error bars: +/-2 Monte Carlo SE.",
    x        = "Sample size (spatial units x obs/unit)",
    y        = "Empirical coverage",
    caption  = paste("DGP1: true simplex; DGP2: beta (kappa=20); DGP3: beta (kappa=5).",
                     "Coverage averaged over beta1--beta4 (intercept reported separately).",
                     "100 replicates per cell.")
  )

save_fig(p1, "paper_fig_01_coverage_by_dgp", w = 10, h = 9)

# ==============================================================================
# SECTION 5: PAPER FIGURE 2 -- COEFFICIENT BIAS AND RMSE
# Per-coefficient results for Spatial_Simplex vs Spatial_Beta,
# under correct specification (DGP1) and severe misspecification (DGP3).
# Forest-plot layout, faceted by Sample size.
# ==============================================================================
cat("Figure 2: Coefficient bias and RMSE...\n")

coef_detail <- coef_main %>%
  filter(Scenario_Type == "Standard",
         Spatial_Cfg   == "Strong",
         DGP           %in% c("Simplex", "Beta_Severe"),
         Model         %in% c("Spatial_Simplex", "Spatial_Beta")) %>%
  group_by(Model, DGP, Sample, Coef) %>%
  summarise(
    Bias    = mean(Bias, na.rm = TRUE),
    MCSE_B  = mcse_mean(Bias),
    RMSE    = sqrt(mean(Bias^2, na.rm = TRUE)),
    Cover90 = mean(Cover90, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    Coef_label = recode(Coef,
      "(Intercept)" = "b0 (Intercept)", "x1" = "b1", "x2" = "b2",
      "x3" = "b3", "x4" = "b4"),
    DGP_label  = factor(DGP, levels = dgp_levels,
                        labels = c("DGP1: Simplex (correct)", "DGP2: Beta mild",
                                   "DGP3: Beta severe")),
    Sample     = factor(Sample, levels = sample_levels)
  )

p2a <- ggplot(coef_detail,
              aes(x = Bias, y = Coef_label, colour = Model, shape = Model)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "black", linewidth = 0.6) +
  geom_errorbarh(aes(xmin = Bias - 2 * MCSE_B, xmax = Bias + 2 * MCSE_B),
                 height = 0.3, linewidth = 0.5,
                 position = position_dodge(0.6)) +
  geom_point(size = 2.5, position = position_dodge(0.6)) +
  scale_colour_manual(values = model_colours,
                      labels = c("Spatial Simplex", "Spatial Beta"), name = "Model") +
  scale_shape_manual(values  = model_shapes,
                     labels  = c("Spatial Simplex", "Spatial Beta"), name = "Model") +
  facet_grid(DGP_label ~ Sample, scales = "free_x") +
  theme_pub +
  labs(title    = "Fixed-Effect Bias by Coefficient",
       subtitle = "Strong spatial configuration. Error bars: +/-2 MCSE.",
       x = "Bias (posterior mean - true value)", y = NULL)

p2b <- ggplot(coef_detail,
              aes(x = RMSE, y = Coef_label, colour = Model, shape = Model)) +
  geom_vline(xintercept = 0, colour = "black", linewidth = 0.4) +
  geom_point(size = 2.5, position = position_dodge(0.6)) +
  scale_colour_manual(values = model_colours,
                      labels = c("Spatial Simplex", "Spatial Beta"), name = "Model") +
  scale_shape_manual(values  = model_shapes,
                     labels  = c("Spatial Simplex", "Spatial Beta"), name = "Model") +
  facet_grid(DGP_label ~ Sample, scales = "free_x") +
  theme_pub +
  labs(title = "Fixed-Effect RMSE by Coefficient",
       subtitle = "Strong spatial configuration.",
       x = "RMSE", y = NULL)

p2 <- p2a / p2b + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

save_fig(p2, "paper_fig_02_coef_bias_rmse", w = 12, h = 11)

# ==============================================================================
# SECTION 6: PAPER FIGURE 3 -- HYPERPARAMETER AND SPATIAL EFFECT RECOVERY
# Three panels: (a) tau (sigma_phi) bias, (b) phi (rho) bias, (c) spatial correlation.
# Main DGPs, both spatial configs, all sample sizes.
# ==============================================================================
cat("Figure 3: Hyperparameter recovery...\n")

hyper_dat <- std_scalar_sum %>%
  filter(Model %in% c("Spatial_Simplex", "Spatial_Beta")) %>%
  mutate(DGP_label = factor(DGP, levels = dgp_levels, labels = dgp_short),
         Sample    = factor(Sample, levels = sample_levels))

# (a) tau bias
p3a <- ggplot(hyper_dat, aes(x = Sample, y = Mean_TauBias,
                              colour = Model, shape = Model, group = Model)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "black", linewidth = 0.6) +
  geom_errorbar(aes(ymin = Mean_TauBias - 2 * MCSE_TauBias,
                    ymax = Mean_TauBias + 2 * MCSE_TauBias),
                width = 0.15, linewidth = 0.5, position = position_dodge(0.4)) +
  geom_line(position = position_dodge(0.4), linewidth = 0.6, alpha = 0.8) +
  geom_point(size = 2.5, position = position_dodge(0.4)) +
  scale_colour_manual(values = model_colours,
                      labels = c("Spatial Simplex", "Spatial Beta"), name = NULL) +
  scale_shape_manual(values  = model_shapes,
                     labels  = c("Spatial Simplex", "Spatial Beta"), name = NULL) +
  facet_grid(DGP_label ~ Spatial_Cfg) +
  theme_pub +
  labs(title = "(a) Bias in sigma_phi (spatial scale)",
       subtitle = "True sigma_phi = 0.3 (Weak) or 0.8 (Strong)",
       x = NULL, y = "Bias (sigma_phi estimate - true)")

# (b) phi (mixing) bias
p3b <- ggplot(hyper_dat, aes(x = Sample, y = Mean_PhiBias,
                              colour = Model, shape = Model, group = Model)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "black", linewidth = 0.6) +
  geom_errorbar(aes(ymin = Mean_PhiBias - 2 * MCSE_PhiBias,
                    ymax = Mean_PhiBias + 2 * MCSE_PhiBias),
                width = 0.15, linewidth = 0.5, position = position_dodge(0.4)) +
  geom_line(position = position_dodge(0.4), linewidth = 0.6, alpha = 0.8) +
  geom_point(size = 2.5, position = position_dodge(0.4)) +
  scale_colour_manual(values = model_colours,
                      labels = c("Spatial Simplex", "Spatial Beta"), name = NULL) +
  scale_shape_manual(values  = model_shapes,
                     labels  = c("Spatial Simplex", "Spatial Beta"), name = NULL) +
  facet_grid(DGP_label ~ Spatial_Cfg) +
  theme_pub +
  labs(title = "(b) Bias in rho (spatial mixing parameter)",
       subtitle = "True rho = 0.70 in all scenarios",
       x = NULL, y = "Bias (rho estimate - 0.70)")

# (c) spatial correlation
p3c <- ggplot(hyper_dat %>% filter(!is.na(Mean_SpatCor)),
              aes(x = Sample, y = Mean_SpatCor,
                  colour = Model, shape = Model, group = Model)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "black", linewidth = 0.6) +
  geom_errorbar(aes(ymin = Mean_SpatCor - 2 * MCSE_SpatCor,
                    ymax = Mean_SpatCor + 2 * MCSE_SpatCor),
                width = 0.15, linewidth = 0.5, position = position_dodge(0.4)) +
  geom_line(position = position_dodge(0.4), linewidth = 0.6, alpha = 0.8) +
  geom_point(size = 2.5, position = position_dodge(0.4)) +
  scale_colour_manual(values = model_colours,
                      labels = c("Spatial Simplex", "Spatial Beta"), name = NULL) +
  scale_shape_manual(values  = model_shapes,
                     labels  = c("Spatial Simplex", "Spatial Beta"), name = NULL) +
  scale_y_continuous(limits = c(0.6, 1.02)) +
  facet_grid(DGP_label ~ Spatial_Cfg) +
  theme_pub +
  labs(title = "(c) Spatial effect recovery (Pearson correlation)",
       subtitle = "Correlation between true phi and posterior mean phi-hat",
       x = "Sample size", y = "Pearson correlation")

p3 <- (p3a / p3b / p3c) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

save_fig(p3, "paper_fig_03_hyperpar_recovery", w = 10, h = 14)

# ==============================================================================
# SECTION 7: PAPER FIGURE 4 -- BOUNDARY SCENARIO COVERAGE
# Upper and lower boundary intercepts (b0 = +/-1.5), both models, all DGPs.
# Shows where misspecification hurts most near boundaries.
# ==============================================================================
cat("Figure 4: Boundary scenario coverage...\n")

bnd_cov <- scalar_main %>%
  filter(Scenario_Type %in% c("Boundary_Upper", "Boundary_Lower"),
         Model         %in% c("Spatial_Simplex", "Spatial_Beta"),
         Spatial_Cfg   == "Strong") %>%
  group_by(Model, DGP, Sample, Scenario_Type) %>%
  summarise(
    Mean_Cover90 = mean(Avg_Cover90, na.rm = TRUE),
    MCSE_Cover90 = mcse_cover(mean(Avg_Cover90, na.rm = TRUE), sum(!is.na(Avg_Cover90))),
    Mean_RMSE    = mean(RMSE, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    DGP_label = factor(DGP, levels = dgp_levels, labels = dgp_short),
    Scenario_label = recode(Scenario_Type,
      "Boundary_Upper" = "Upper boundary (b0 = 1.5, mu-bar ~ 0.82)",
      "Boundary_Lower" = "Lower boundary (b0 = -1.5, mu-bar ~ 0.18)"),
    Sample = factor(Sample, levels = sample_levels)
  )

# Also add standard scenario for reference
std_ref <- std_scalar_sum %>%
  filter(Model %in% c("Spatial_Simplex", "Spatial_Beta"),
         Spatial_Cfg == "Strong") %>%
  mutate(Scenario_label = "Standard (b0 = 0, mu-bar ~ 0.50)",
         DGP_label = factor(DGP, levels = dgp_levels, labels = dgp_short)) %>%
  select(Model, DGP_label, Sample, Scenario_label,
         Mean_Cover90, MCSE_Cover90, Mean_RMSE = Mean_RMSE)

bnd_plot_dat <- bind_rows(bnd_cov %>% rename(Mean_RMSE = Mean_RMSE),
                          std_ref) %>%
  mutate(Scenario_label = factor(Scenario_label, levels = c(
    "Lower boundary (b0 = -1.5, mu-bar ~ 0.18)",
    "Standard (b0 = 0, mu-bar ~ 0.50)",
    "Upper boundary (b0 = 1.5, mu-bar ~ 0.82)")))

p4 <- ggplot(bnd_plot_dat, aes(x = Sample, y = Mean_Cover90,
                                colour = Model, shape = Model, group = Model)) +
  geom_hline(yintercept = 0.90, linetype = "dashed", colour = "black", linewidth = 0.6) +
  geom_errorbar(aes(ymin = Mean_Cover90 - 2 * MCSE_Cover90,
                    ymax = Mean_Cover90 + 2 * MCSE_Cover90),
                width = 0.15, linewidth = 0.5, position = position_dodge(0.4)) +
  geom_line(position = position_dodge(0.4), linewidth = 0.6, alpha = 0.8) +
  geom_point(size = 2.5, position = position_dodge(0.4)) +
  scale_colour_manual(values = model_colours,
                      labels = c("Spatial Simplex", "Spatial Beta"), name = "Model") +
  scale_shape_manual(values  = model_shapes,
                     labels  = c("Spatial Simplex", "Spatial Beta"), name = "Model") +
  scale_y_continuous(limits = c(0.50, 1.00),
                     labels = percent_format(accuracy = 1)) +
  facet_grid(DGP_label ~ Scenario_label) +
  theme_pub +
  labs(
    title    = "90% CI Coverage Under Boundary Intercept Conditions",
    subtitle = "Strong spatial configuration. Dashed: 90% nominal.",
    x = "Sample size", y = "Empirical coverage",
    caption  = "Boundary scenarios test model behaviour when outcomes concentrate near 0 or 1."
  )

save_fig(p4, "paper_fig_04_boundary_coverage", w = 13, h = 9)

# ==============================================================================
# SECTION 8: PAPER FIGURE 5 -- HETEROSKEDASTIC SCENARIO
# Key finding: Spatial simplex correctly recovers gamma coefficients;
# Spatial beta completely fails on gamma (0% coverage).
# Two panels: (a) beta coverage, (b) gamma coverage, colour = Model.
# ==============================================================================
cat("Figure 5: Heteroskedastic scenario...\n")

het_long <- het_sum %>%
  mutate(Sample = factor(Sample, levels = sample_levels)) %>%
  pivot_longer(cols = c(Mean_Cover90_Beta, Mean_Cover90_Gamma,
                        Mean_RMSE_Beta, Mean_RMSE_Gamma),
               names_to = "metric_raw", values_to = "value") %>%
  mutate(
    Metric     = if_else(grepl("RMSE", metric_raw), "RMSE", "Coverage"),
    Param_type = if_else(grepl("Beta", metric_raw), "Mean sub-model (beta)", "Dispersion sub-model (gamma)")
  )

het_cov <- het_long %>%
  filter(Metric == "Coverage") %>%
  filter(Model %in% c("Spatial_Simplex", "Spatial_Beta"))

het_rmse <- het_long %>%
  filter(Metric == "RMSE") %>%
  filter(Model %in% c("Spatial_Simplex", "Spatial_Beta"))

p5a <- ggplot(het_cov, aes(x = Sample, y = value,
                            colour = Model, shape = Model, group = interaction(Model, Spatial_Cfg))) +
  geom_hline(yintercept = 0.90, linetype = "dashed", colour = "black", linewidth = 0.6) +
  geom_line(aes(linetype = Spatial_Cfg), linewidth = 0.7, alpha = 0.9,
            position = position_dodge(0.3)) +
  geom_point(size = 2.5, position = position_dodge(0.3)) +
  scale_colour_manual(values = model_colours,
                      labels = c("Spatial Simplex", "Spatial Beta"), name = "Model") +
  scale_shape_manual(values  = model_shapes,
                     labels  = c("Spatial Simplex", "Spatial Beta"), name = "Model") +
  scale_linetype_manual(values = c("Weak" = "dotted", "Strong" = "solid"),
                        name = "Spatial config.") +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  facet_wrap(~ Param_type) +
  theme_pub +
  labs(title    = "(a) 90% CI Coverage Under Heteroskedasticity",
       subtitle = "True dispersion: log(sigma^2) = 0.50 + 0.40*x1 - 0.30*x2",
       x = NULL, y = "Coverage")

p5b <- ggplot(het_rmse, aes(x = Sample, y = value,
                             colour = Model, shape = Model,
                             group = interaction(Model, Spatial_Cfg))) +
  geom_line(aes(linetype = Spatial_Cfg), linewidth = 0.7, alpha = 0.9,
            position = position_dodge(0.3)) +
  geom_point(size = 2.5, position = position_dodge(0.3)) +
  scale_colour_manual(values = model_colours,
                      labels = c("Spatial Simplex", "Spatial Beta"), name = "Model") +
  scale_shape_manual(values  = model_shapes,
                     labels  = c("Spatial Simplex", "Spatial Beta"), name = "Model") +
  scale_linetype_manual(values = c("Weak" = "dotted", "Strong" = "solid"),
                        name = "Spatial config.") +
  facet_wrap(~ Param_type) +
  theme_pub +
  labs(title = "(b) RMSE Under Heteroskedasticity",
       x = "Sample size", y = "RMSE")

p5 <- (p5a / p5b) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

save_fig(p5, "paper_fig_05_heteroskedastic", w = 10, h = 9)

# ==============================================================================
# SECTION 9: PAPER FIGURE 6 -- CONTAMINATION ROBUSTNESS
# Two types: (a) 5% random uniform draws, (b) 5% boundary-pushing Beta(0.5,0.5).
# Spatial simplex is more sensitive; spatial beta more robust.
# ==============================================================================
cat("Figure 6: Contamination robustness...\n")

cont_plot <- scalar_main %>%
  filter(Scenario_Type %in% c("Contamination_Random", "Contamination_Boundary"),
         Model %in% c("Spatial_Simplex", "Spatial_Beta")) %>%
  mutate(
    Cont_label = recode(Scenario_Type,
      "Contamination_Random"   = "5% random (Uniform(0,1))",
      "Contamination_Boundary" = "5% boundary (Beta(0.5,0.5))"),
    Spatial_Cfg = factor(Spatial_Cfg, levels = spatial_levels)
  )

p6a <- ggplot(cont_plot, aes(x = Spatial_Cfg, y = Avg_Cover90,
                              fill = Model, colour = Model)) +
  geom_hline(yintercept = 0.90, linetype = "dashed", colour = "black", linewidth = 0.7) +
  geom_boxplot(alpha = 0.5, outlier.size = 0.8, linewidth = 0.5,
               position = position_dodge(0.75)) +
  scale_fill_manual(values   = model_colours,
                    labels   = c("Spatial Simplex", "Spatial Beta"), name = "Model") +
  scale_colour_manual(values = model_colours,
                      labels = c("Spatial Simplex", "Spatial Beta"), name = "Model") +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  facet_wrap(~ Cont_label) +
  theme_pub +
  labs(title = "(a) Coverage Under Contamination (Medium sample)",
       subtitle = "Dashed line: 90% nominal. DGP1 (simplex) contaminated.",
       x = "Spatial configuration", y = "Empirical coverage (per replicate)")

p6b <- ggplot(cont_plot, aes(x = Spatial_Cfg, y = CRPS,
                              fill = Model, colour = Model)) +
  geom_boxplot(alpha = 0.5, outlier.size = 0.8, linewidth = 0.5,
               position = position_dodge(0.75)) +
  scale_fill_manual(values   = model_colours,
                    labels   = c("Spatial Simplex", "Spatial Beta"), name = "Model") +
  scale_colour_manual(values = model_colours,
                      labels = c("Spatial Simplex", "Spatial Beta"), name = "Model") +
  facet_wrap(~ Cont_label) +
  theme_pub +
  labs(title = "(b) Predictive CRPS Under Contamination",
       x = "Spatial configuration", y = "CRPS (lower = better)")

p6 <- (p6a / p6b) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

save_fig(p6, "paper_fig_06_contamination", w = 10, h = 9)

# ==============================================================================
# SECTION 10: PAPER FIGURE 7 -- PREDICTIVE ACCURACY (CRPS)
# All three models, all DGPs, both spatial configs, all sample sizes.
# CRPS used because LOO-ELPD is numerically unstable for simplex likelihood.
# ==============================================================================
cat("Figure 7: Predictive accuracy (CRPS)...\n")

crps_dat <- std_scalar_sum %>%
  filter(!is.na(Mean_CRPS),
         Model %in% c("Spatial_Simplex", "Spatial_Beta")) %>%
  mutate(
    DGP_label = factor(DGP, levels = dgp_levels, labels = dgp_short),
    Sample    = factor(Sample, levels = sample_levels)
  )

p7 <- ggplot(crps_dat, aes(x = Sample, y = Mean_CRPS,
                            colour = Model, shape = Model, group = Model)) +
  geom_errorbar(aes(ymin = Mean_CRPS - 2 * MCSE_CRPS,
                    ymax = Mean_CRPS + 2 * MCSE_CRPS),
                width = 0.15, linewidth = 0.5, position = position_dodge(0.4)) +
  geom_line(position = position_dodge(0.4), linewidth = 0.6, alpha = 0.8) +
  geom_point(size = 2.5, position = position_dodge(0.4)) +
  scale_colour_manual(values = model_colours,
                      labels = c("Spatial Simplex", "Spatial Beta"), name = "Model") +
  scale_shape_manual(values  = model_shapes,
                     labels  = c("Spatial Simplex", "Spatial Beta"), name = "Model") +
  facet_grid(DGP_label ~ Spatial_Cfg) +
  theme_pub +
  labs(
    title    = "Continuous Ranked Probability Score (CRPS) -- Predictive Accuracy",
    subtitle = "Lower CRPS = better predictive calibration. Error bars: +/-2 MCSE.",
    x = "Sample size", y = "Mean CRPS",
    caption  = paste("CRPS is a proper scoring rule evaluated on the full posterior predictive distribution.",
                     "LOO-ELPD excluded: numerically unstable under the simplex log-likelihood.")
  )

save_fig(p7, "paper_fig_07_crps", w = 10, h = 9)

# ==============================================================================
# SECTION 11: SUPPLEMENTARY FIGURE 1 -- FULL COVERAGE HEATMAP (ALL SCENARIOS)
# Includes non-spatial simplex, all scenarios as a tile heatmap.
# ==============================================================================
cat("Supp Figure 1: Full coverage heatmap...\n")

supp1_dat <- scalar_main %>%
  filter(Scenario_Type == "Standard",
         !is.na(Avg_Cover90)) %>%
  group_by(Model, DGP, Sample, Spatial_Cfg) %>%
  summarise(Mean_Cover90 = mean(Avg_Cover90, na.rm = TRUE), .groups = "drop") %>%
  mutate(
    DGP_label    = factor(DGP, levels = dgp_levels, labels = dgp_short),
    Cell_label   = paste0(Sample, "\n", Spatial_Cfg),
    Cover_pct    = round(Mean_Cover90 * 100, 1)
  )

p_s1 <- ggplot(supp1_dat, aes(x = Cell_label, y = Model, fill = Mean_Cover90)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = paste0(Cover_pct, "%")), size = 3, colour = "black") +
  scale_fill_gradient2(low = "#d73027", mid = "#ffffbf", high = "#1a9850",
                       midpoint = 0.90, limits = c(0.60, 1.00),
                       name = "Coverage",
                       labels = percent_format(accuracy = 1)) +
  scale_y_discrete(labels = c("Spatial Simplex", "Spatial Beta", "Non-spatial Simplex")) +
  facet_wrap(~ DGP_label, ncol = 3) +
  theme_pub +
  theme(axis.text.x = element_text(size = 8)) +
  labs(title    = "90% CI Coverage Heatmap -- All Models and DGPs",
       subtitle = "Green = near-nominal (90%); red = undercoverage.",
       x = "Sample size x Spatial configuration", y = NULL)

save_fig(p_s1, "supp_fig_01_coverage_heatmap", w = 14, h = 5)

# ==============================================================================
# SECTION 12: SUPPLEMENTARY FIGURE 2 -- SPATIAL CORRELATION BY SCENARIO
# ==============================================================================
cat("Supp Figure 2: Spatial correlation by scenario...\n")

spat_cor_dat <- scalar_main %>%
  filter(Scenario_Type == "Standard",
         Model %in% c("Spatial_Simplex", "Spatial_Beta"),
         !is.na(Spatial_Cor)) %>%
  mutate(
    DGP_label = factor(DGP, levels = dgp_levels, labels = dgp_short),
    Sample    = factor(Sample, levels = sample_levels)
  )

p_s2 <- ggplot(spat_cor_dat, aes(x = Spatial_Cor, fill = Model)) +
  geom_histogram(bins = 25, alpha = 0.7, position = "identity", colour = "white") +
  scale_fill_manual(values = model_colours,
                    labels = c("Spatial Simplex", "Spatial Beta"), name = "Model") +
  facet_grid(DGP_label ~ paste(Sample, Spatial_Cfg)) +
  theme_pub +
  theme(strip.text = element_text(size = 8)) +
  labs(
    title    = "Distribution of Spatial Effect Recovery (Pearson Correlation)",
    subtitle = "Correlation between true phi and posterior mean phi-hat, across 100 replicates",
    x = "Pearson correlation", y = "Count"
  )

save_fig(p_s2, "supp_fig_02_spatial_cor_distribution", w = 16, h = 8)

# ==============================================================================
# SECTION 13: SUPPLEMENTARY FIGURE 3 -- CONVERGENCE RATES
# Rhat failure rates (%) across all cells.
# ==============================================================================
cat("Supp Figure 3: Convergence rates...\n")

conv_dat <- scalar_main %>%
  filter(Scenario_Type == "Standard",
         Model %in% c("Spatial_Simplex", "Spatial_Beta")) %>%
  group_by(Model, DGP, Sample, Spatial_Cfg) %>%
  summarise(
    Total     = n(),
    N_bad     = sum(Pct_Rhat_Bad > 10, na.rm = TRUE),
    Pct_bad   = 100 * N_bad / Total,
    .groups   = "drop"
  ) %>%
  mutate(
    DGP_label = factor(DGP, levels = dgp_levels, labels = dgp_short),
    Sample    = factor(Sample, levels = sample_levels)
  )

p_s3 <- ggplot(conv_dat, aes(x = Sample, y = Pct_bad, fill = Model)) +
  geom_col(position = position_dodge(0.7), width = 0.6, colour = "black", linewidth = 0.3) +
  geom_text(aes(label = ifelse(Pct_bad > 0, paste0(round(Pct_bad, 1), "%"), "")),
            position = position_dodge(0.7), vjust = -0.5, size = 3) +
  scale_fill_manual(values = model_colours,
                    labels = c("Spatial Simplex", "Spatial Beta"), name = "Model") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  facet_grid(DGP_label ~ Spatial_Cfg) +
  theme_pub +
  labs(
    title    = "Convergence Failure Rate (% Replicates with > 10% Poor R)",
    subtitle = "After removing failed reps; residual failures indicate structural difficulties.",
    x = "Sample size", y = "% replicates with convergence failures"
  )

save_fig(p_s3, "supp_fig_03_convergence_rates", w = 10, h = 9)

# ==============================================================================
# SECTION 14: PAPER TABLE 1 -- MAIN PERFORMANCE SUMMARY
# Coverage, RMSE, CRPS for Spatial_Simplex and Spatial_Beta
# across DGPs x Sample x Spatial_Cfg (strong only for conciseness).
# Formatted for LaTeX with kableExtra.
# ==============================================================================
cat("Table 1: Main performance summary...\n")

tab1_dat <- std_scalar_sum %>%
  filter(Model %in% c("Spatial_Simplex", "Spatial_Beta"),
         Spatial_Cfg == "Strong") %>%
  mutate(
    Model_label = recode(Model,
      "Spatial_Simplex" = "Sp. Simplex",
      "Spatial_Beta"    = "Sp. Beta"),
    DGP_label = recode(DGP,
      "Simplex"     = "DGP1",
      "Beta_Mild"   = "DGP2",
      "Beta_Severe" = "DGP3")
  ) %>%
  select(DGP = DGP_label, Sample, Model = Model_label,
         Coverage = Mean_Cover90, `MCSE(Cov)` = MCSE_Cover90,
         RMSE = Mean_RMSE, `MCSE(RMSE)` = MCSE_RMSE,
         CRPS = Mean_CRPS, `MCSE(CRPS)` = MCSE_CRPS) %>%
  arrange(DGP, Sample, Model)

save_tex(tab1_dat, "paper_tab_01_main",
  caption = paste(
    "Simulation performance summary: strong spatial configuration ($\\sigma_\\phi^* = 0.80$,",
    "$\\rho^* = 0.70$). Coverage is the empirical 90\\% credible interval coverage",
    "averaged over $\\beta_1$--$\\beta_4$. RMSE and CRPS are mean values across 100",
    "replicates per cell. MCSE: Monte Carlo standard error following \\citet{morris2019}.",
    "DGP1 = simplex (correct specification); DGP2 = beta ($\\kappa=20$, mild misspecification);",
    "DGP3 = beta ($\\kappa=5$, severe misspecification)."
  ),
  label   = "tab:main_performance",
  digits  = 3
)

# Also produce wide-format version for reading ease
tab1_wide <- tab1_dat %>%
  select(DGP, Sample, Model, Coverage, RMSE, CRPS) %>%
  pivot_wider(names_from = Model,
              values_from = c(Coverage, RMSE, CRPS),
              names_glue = "{Model}_{.value}") %>%
  select(DGP, Sample, starts_with("Sp. Simplex"), starts_with("Sp. Beta"))

write_csv(tab1_wide, "05_results/tables/paper_tab_01_main_wide.csv")

# ==============================================================================
# SECTION 15: PAPER TABLE 2 -- HYPERPARAMETER AND SPATIAL EFFECT RECOVERY
# Tau bias, phi bias, spatial correlation for both models x DGPs x samples.
# Strong spatial config.
# ==============================================================================
cat("Table 2: Hyperparameter recovery...\n")

tab2_dat <- std_scalar_sum %>%
  filter(Model %in% c("Spatial_Simplex", "Spatial_Beta"),
         Spatial_Cfg == "Strong") %>%
  mutate(
    Model_label = recode(Model,
      "Spatial_Simplex" = "Sp. Simplex",
      "Spatial_Beta"    = "Sp. Beta"),
    DGP_label = recode(DGP,
      "Simplex"     = "DGP1",
      "Beta_Mild"   = "DGP2",
      "Beta_Severe" = "DGP3"),
    `sigma_phi Bias`  = round(Mean_TauBias, 3),
    `rho Bias`    = round(Mean_PhiBias, 3),
    `Spatial r` = round(Mean_SpatCor, 3)
  ) %>%
  select(DGP = DGP_label, Sample, Model = Model_label,
         `sigma_phi Bias`, `rho Bias`, `Spatial r`) %>%
  arrange(DGP, Sample, Model)

save_tex(tab2_dat, "paper_tab_02_hyperpar",
  caption = paste(
    "Hyperparameter recovery under strong spatial configuration ($\\sigma_\\phi^* = 0.80$,",
    "$\\rho^* = 0.70$). $\\sigma_\\phi$ Bias: posterior mean $-$ 0.80.",
    "$\\rho$ Bias: posterior mean $-$ 0.70.",
    "Spatial $r$: Pearson correlation between true and estimated spatial effects $\\phi_k$.",
    "100 replicates per cell."
  ),
  label  = "tab:hyperpar_recovery",
  digits = 3
)

# ==============================================================================
# SECTION 16: PAPER TABLE 3 -- SENSITIVITY ANALYSES
# Subsection A: Heteroskedastic scenario
# Subsection B: Contamination scenario
# ==============================================================================
cat("Table 3: Sensitivity analyses...\n")

# (A) Heteroskedastic
tab3a <- het_sum %>%
  filter(Model %in% c("Spatial_Simplex", "Spatial_Beta")) %>%
  mutate(
    Model_label = recode(Model,
      "Spatial_Simplex" = "Sp. Simplex",
      "Spatial_Beta"    = "Sp. Beta"),
    `Cov(beta)` = round(Mean_Cover90_Beta,  3),
    `Cov(gamma)` = round(Mean_Cover90_Gamma, 3),
    `RMSE(beta)` = round(Mean_RMSE_Beta,   3),
    `RMSE(gamma)` = round(Mean_RMSE_Gamma,  3),
    CRPS      = round(Mean_CRPS,         3)
  ) %>%
  mutate(Spatial_Cfg = factor(Spatial_Cfg, levels = spatial_levels),
         Sample      = factor(Sample,      levels = sample_levels)) %>%
  arrange(Sample, Spatial_Cfg, Model_label) %>%
  select(Sample, `Spatial cfg.` = Spatial_Cfg, Model = Model_label,
         `Cov(beta)`, `Cov(gamma)`, `RMSE(beta)`, `RMSE(gamma)`, CRPS)

save_tex(tab3a, "paper_tab_03a_heteroskedastic",
  caption = paste(
    "Performance under heteroskedastic dispersion: $\\log(\\sigma^2_i) = 0.50 + 0.40x_{i1} - 0.30x_{i2}$.",
    "Cov($\\beta$) / RMSE($\\beta$): coverage and RMSE for mean sub-model coefficients.",
    "Cov($\\gamma$) / RMSE($\\gamma$): same for dispersion coefficients.",
    "True DGP is simplex; 100 replicates per cell.",
    "Note: Cov($\\gamma$) is not applicable to the spatial beta model because it models",
    "precision $\\kappa$ rather than dispersion $\\sigma^2$ on the same parameterisation."
  ),
  label  = "tab:hetero_sensitivity",
  digits = 3
)

# (B) Contamination
tab3b <- cont_sum %>%
  mutate(
    Model_label = recode(Model,
      "Spatial_Simplex" = "Sp. Simplex",
      "Spatial_Beta"    = "Sp. Beta"),
    Cont_label = recode(Scenario_Type,
      "Contamination_Random"   = "5\\% Uniform(0,1)",
      "Contamination_Boundary" = "5\\% Beta(0.5,0.5)"),
    Spatial_Cfg = factor(Spatial_Cfg, levels = spatial_levels)
  ) %>%
  arrange(Cont_label, Spatial_Cfg, Model_label) %>%
  select(Contamination = Cont_label, `Spatial cfg.` = Spatial_Cfg, Model = Model_label,
         Coverage = Mean_Cover90, RMSE = Mean_RMSE, CRPS = Mean_CRPS)

save_tex(tab3b, "paper_tab_03b_contamination",
  caption = paste(
    "Robustness under outcome contamination (medium sample, DGP1).",
    "Type 1: 5\\% of responses replaced by Uniform(0,1) draws.",
    "Type 2: 5\\% replaced by Beta(0.5,0.5) draws (boundary-pushing).",
    "Coverage is the empirical 90\\% CI coverage averaged over $\\beta_1$--$\\beta_4$.",
    "100 replicates per configuration."
  ),
  label  = "tab:contamination_sensitivity",
  digits = 3
)

# ==============================================================================
# SECTION 17: SUPPLEMENTARY TABLE -- PER-COEFFICIENT DETAIL
# Bias, RMSE, coverage per beta coefficient for standard scenario,
# Spatial_Simplex and Spatial_Beta, strong spatial, all DGPs.
# ==============================================================================
cat("Supp Table: Per-coefficient detail...\n")

supp_coef_tab <- std_coef_sum %>%
  filter(Spatial_Cfg == "Strong",
         Model       %in% c("Spatial_Simplex", "Spatial_Beta")) %>%
  mutate(
    Model_label = recode(as.character(Model),
      "Spatial_Simplex" = "Sp. Simplex",
      "Spatial_Beta"    = "Sp. Beta"),
    DGP_label = recode(as.character(DGP),
      "Simplex"     = "DGP1",
      "Beta_Mild"   = "DGP2",
      "Beta_Severe" = "DGP3"),
    Coef_label = recode(Coef,
      "(Intercept)" = "b0", "x1" = "b1", "x2" = "b2", "x3" = "b3", "x4" = "b4")
  ) %>%
  select(DGP = DGP_label, Sample, Model = Model_label, Coef = Coef_label,
         `True value` = True_Val, Bias = Mean_Bias, RMSE, Coverage = Cover90, N) %>%
  arrange(DGP, Sample, Coef, Model)

save_tex(supp_coef_tab, "supp_tab_01_coef_detail",
  caption = paste(
    "Per-coefficient simulation results for strong spatial configuration.",
    "Bias: mean posterior mean $-$ true value. RMSE: root mean squared error.",
    "Coverage: empirical 90\\% credible interval coverage.",
    "$N$: number of converged replicates used."
  ),
  label      = "tab:supp_coef_detail",
  digits     = 3,
  font_size  = 8,
  longtable  = TRUE
)

# ==============================================================================
# SECTION 18: BONUS -- WEAK SPATIAL CONFIG COMPARISON
# Coverage comparison: weak vs strong spatial dependence for all DGPs.
# Useful for thesis to show how spatial config affects results.
# ==============================================================================
cat("Supp Figure 4: Weak vs Strong spatial comparison...\n")

both_spatial <- std_scalar_sum %>%
  filter(Model %in% c("Spatial_Simplex", "Spatial_Beta")) %>%
  mutate(
    DGP_label     = factor(DGP, levels = dgp_levels, labels = dgp_short),
    Spatial_label = paste("sigma_phi =", ifelse(Spatial_Cfg == "Weak", "0.3", "0.8"),
                          paste0("(", Spatial_Cfg, ")")),
    Sample = factor(Sample, levels = sample_levels)
  )

p_s4 <- ggplot(both_spatial, aes(x = Sample, y = Mean_Cover90,
                                  colour = Model, shape = Model, group = Model)) +
  geom_hline(yintercept = 0.90, linetype = "dashed", colour = "black", linewidth = 0.6) +
  geom_errorbar(aes(ymin = Mean_Cover90 - 2 * MCSE_Cover90,
                    ymax = Mean_Cover90 + 2 * MCSE_Cover90),
                width = 0.15, linewidth = 0.5, position = position_dodge(0.4)) +
  geom_line(position = position_dodge(0.4), linewidth = 0.6, alpha = 0.8) +
  geom_point(size = 2.5, position = position_dodge(0.4)) +
  scale_colour_manual(values = model_colours,
                      labels = c("Spatial Simplex", "Spatial Beta"), name = "Model") +
  scale_shape_manual(values  = model_shapes,
                     labels  = c("Spatial Simplex", "Spatial Beta"), name = "Model") +
  scale_y_continuous(limits = c(0.55, 1.00),
                     labels = percent_format(accuracy = 1)) +
  facet_grid(DGP_label ~ Spatial_label) +
  theme_pub +
  labs(
    title    = "Coverage Comparison: Weak vs Strong Spatial Dependence",
    subtitle = "Dashed: 90% nominal. Error bars: +/-2 MCSE.",
    x = "Sample size", y = "Empirical coverage"
  )

save_fig(p_s4, "supp_fig_04_weak_vs_strong_coverage", w = 11, h = 9)

# ==============================================================================
# SECTION 19: CONSOLE SUMMARY OF KEY FINDINGS
# ==============================================================================
cat("\n====================================================\n")
cat("KEY FINDINGS SUMMARY\n")
cat("====================================================\n")

# DGP1: correct spec
dgp1_strong <- std_scalar_sum %>%
  filter(DGP == "Simplex", Spatial_Cfg == "Strong",
         Model %in% c("Spatial_Simplex", "Spatial_Beta"))
cat("\nDGP1 (Simplex, Strong), Large sample:\n")
print(dgp1_strong %>%
        filter(Sample == "Large") %>%
        select(Model, Coverage = Mean_Cover90, RMSE = Mean_RMSE, CRPS = Mean_CRPS))

# DGP3: severe misspec
dgp3_strong <- std_scalar_sum %>%
  filter(DGP == "Beta_Severe", Spatial_Cfg == "Strong",
         Model %in% c("Spatial_Simplex", "Spatial_Beta"))
cat("\nDGP3 (Beta severe, Strong), Large sample:\n")
print(dgp3_strong %>%
        filter(Sample == "Large") %>%
        select(Model, Coverage = Mean_Cover90, RMSE = Mean_RMSE, CRPS = Mean_CRPS))

# Heteroskedastic highlight
cat("\nHeteroskedastic (Medium, Strong): gamma coverage\n")
print(het_sum %>%
        filter(Sample == "Medium", Spatial_Cfg == "Strong",
               Model %in% c("Spatial_Simplex", "Spatial_Beta")) %>%
        select(Model, `Cov(beta)` = Mean_Cover90_Beta, `Cov(gamma)` = Mean_Cover90_Gamma))

cat("\n====================================================\n")
cat("ALL OUTPUTS SAVED\n")
cat("  Figures  -> 05_results/figures/paper_fig_*.{png,pdf}\n")
cat("  Figures  -> 05_results/figures/supp_fig_*.{png,pdf}\n")
cat("  Tables   -> 05_results/tables/paper_tab_*.{tex,csv}\n")
cat("  Tables   -> 05_results/tables/supp_tab_*.{tex,csv}\n")
cat("====== 03j_neutral_combine_plot.r complete ======\n")
