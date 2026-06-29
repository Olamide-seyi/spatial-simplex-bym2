# ==============================================================================
# FILE: 04_R/03e_combine_and_plot.r
# PURPOSE: Combine results from all laptops and produce all publication plots
#
# RUN THIS ON LAPTOP 1 after all three DGP runs are complete.
#
# BEFORE RUNNING:
#   1. Copy these files from Laptop 2 into 05_results/simulation/ on Laptop 1:
#        sim_coef_results_dgp2.csv
#        sim_scalar_results_dgp2.csv
#        sim_spatial_effects_dgp2.csv
#
#   2. Copy these files from Laptop 3 (or after DGP3 finishes on Laptop 2):
#        sim_coef_results_dgp3.csv
#        sim_scalar_results_dgp3.csv
#        sim_spatial_effects_dgp3.csv
#
#   3. Confirm Laptop 1 already has:
#        sim_coef_results_dgp1.csv
#        sim_scalar_results_dgp1.csv
#        sim_spatial_effects_dgp1.csv
#
# OUTPUTS:
#   05_results/simulation/sim_coef_results.csv     <- Combined (all DGPs)
#   05_results/simulation/sim_scalar_results.csv   <- Combined (all DGPs)
#   05_results/simulation/sim_coef_summary.csv     <- Averaged summary
#   05_results/simulation/sim_scalar_summary.csv   <- Averaged summary
#   05_results/simulation/plot_01 to plot_09.png   <- Publication figures
# ==============================================================================

setwd("~/Documents/PhD_Spatial_Simplex_pcprior_neutral_sim")

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr)
  library(ggplot2); library(scales)
})

cat("====== 03e_combine_and_plot.r ======\n\n")

# ==============================================================================
# 1. COMBINE CSV FILES FROM ALL LAPTOPS
# ==============================================================================
cat("Combining results from all laptops...\n")

combine_csvs <- function(prefix) {
  files <- sprintf("05_results/simulation/%s_%s.csv",
                   prefix, c("dgp1","dgp2","dgp3"))
  found <- files[file.exists(files)]
  missing <- files[!file.exists(files)]

  if (length(missing) > 0)
    cat(sprintf("  WARNING: Missing files (run not complete): %s\n",
                paste(basename(missing), collapse=", ")))

  if (length(found) == 0) stop("No result files found.")

  cat(sprintf("  Combining %d file(s): %s\n",
              length(found), paste(basename(found), collapse=", ")))
  bind_rows(lapply(found, read_csv, show_col_types=FALSE))
}

coef_res    <- combine_csvs("sim_coef_results")
scalar_res  <- combine_csvs("sim_scalar_results")
spatial_res <- combine_csvs("sim_spatial_effects")

cat(sprintf("\nCombined: %d coef rows | %d scalar rows\n",
            nrow(coef_res), nrow(scalar_res)))
cat(sprintf("DGPs present: %s\n", paste(unique(scalar_res$DGP), collapse=", ")))
cat(sprintf("Reps per cell: %s\n\n",
            scalar_res %>% group_by(DGP, Sample, Spatial_Cfg, Model) %>%
            summarise(n=n(), .groups="drop") %>% pull(n) %>% unique() %>%
            paste(collapse=", ")))

# Save combined files
write_csv(coef_res,   "05_results/simulation/sim_coef_results.csv")
write_csv(scalar_res, "05_results/simulation/sim_scalar_results.csv")
cat("Combined CSVs saved.\n\n")

# ==============================================================================
# 2. SUMMARIES
# ==============================================================================
cat("Computing summaries...\n")

PRIMARY_SAMPLE  <- "Medium"
PRIMARY_SPATIAL <- "Strong"

coef_summary <- coef_res %>%
  group_by(Model, DGP, Sample, Spatial_Cfg, Coef, True_Value) %>%
  summarise(
    N_reps        = n(),
    Mean_Bias     = mean(Bias,    na.rm=TRUE),
    SD_Bias       = sd(Bias,      na.rm=TRUE),
    RMSE          = sqrt(mean(Bias^2, na.rm=TRUE)),
    Cover90       = mean(Cover90, na.rm=TRUE),
    Cover50       = mean(Cover50, na.rm=TRUE),
    # --- Monte Carlo Standard Errors (Morris et al. 2019) ---
    MCSE_Bias     = sd(Bias, na.rm=TRUE) / sqrt(sum(!is.na(Bias))),
    MCSE_RMSE     = sqrt(
                      var(Bias^2, na.rm=TRUE) /
                      (4 * sum(!is.na(Bias)) * mean(Bias^2, na.rm=TRUE))
                    ),
    MCSE_Cover90  = sqrt(
                      (mean(Cover90, na.rm=TRUE) * (1 - mean(Cover90, na.rm=TRUE))) /
                      sum(!is.na(Cover90))
                    ),
    .groups       = "drop")
write_csv(coef_summary, "05_results/simulation/sim_coef_summary.csv")

scalar_summary <- scalar_res %>%
  group_by(Model, DGP, Sample, Spatial_Cfg) %>%
  summarise(
    N_reps            = n(),
    Avg_RMSE          = mean(RMSE,        na.rm=TRUE),
    Avg_Cover90       = mean(Avg_Cover90, na.rm=TRUE),
    Avg_Cover50       = mean(Avg_Cover50, na.rm=TRUE),
    Avg_ELPD          = mean(ELPD,        na.rm=TRUE),
    Avg_MSPR          = mean(MSPR,        na.rm=TRUE),
    Avg_CRPS          = mean(CRPS,        na.rm=TRUE),
    Avg_SpatCor       = mean(Spatial_Cor, na.rm=TRUE),
    Avg_TauBias       = mean(Tau_Bias,    na.rm=TRUE),
    Avg_PhiBias       = mean(Phi_Bias,    na.rm=TRUE),
    Pct_Rhat_Bad      = mean(Pct_Rhat_Bad,na.rm=TRUE),
    Pct_ESS_Bad       = mean(Pct_ESS_Bad, na.rm=TRUE),
    Avg_Wall_Sec      = mean(Wall_Sec,    na.rm=TRUE),
    # --- Monte Carlo Standard Errors (Morris et al. 2019) ---
    MCSE_RMSE         = sqrt(
                          var(RMSE, na.rm=TRUE) /
                          sum(!is.na(RMSE))
                        ),
    MCSE_Cover90      = sqrt(
                          (mean(Avg_Cover90, na.rm=TRUE) *
                           (1 - mean(Avg_Cover90, na.rm=TRUE))) /
                          sum(!is.na(Avg_Cover90))
                        ),
    MCSE_MSPR         = sd(MSPR,        na.rm=TRUE) / sqrt(sum(!is.na(MSPR))),
    MCSE_CRPS         = sd(CRPS,        na.rm=TRUE) / sqrt(sum(!is.na(CRPS))),
    MCSE_SpatCor      = sd(Spatial_Cor, na.rm=TRUE) / sqrt(sum(!is.na(Spatial_Cor))),
    MCSE_TauBias      = sd(Tau_Bias,    na.rm=TRUE) / sqrt(sum(!is.na(Tau_Bias))),
    .groups           = "drop")
write_csv(scalar_summary, "05_results/simulation/sim_scalar_summary.csv")

cat("Summary tables saved. Primary scenario snapshot:\n")
print(scalar_summary %>%
  filter(Sample==PRIMARY_SAMPLE, Spatial_Cfg==PRIMARY_SPATIAL) %>%
  select(Model, DGP, Avg_RMSE, Avg_Cover90, Avg_MSPR, Avg_CRPS, Avg_SpatCor),
  width=Inf)

# ==============================================================================
# 3. PUBLICATION PLOTS
# ==============================================================================
cat("\nProducing publication plots...\n")

model_colours <- c(
  "Spatial_Simplex"    = "#2c7bb6",
  "Spatial_Beta"       = "#d7191c",
  "NonSpatial_Simplex" = "#1a9641")

theme_sim <- theme_minimal(base_size=12) +
  theme(plot.title    = element_text(face="bold", size=13),
        plot.subtitle = element_text(colour="grey40", size=10),
        strip.text    = element_text(face="bold"),
        legend.position = "bottom")

key_coefs <- c("armTV","armDFF","armTV_DFF",
               "travel_30_60","travel_gt60",
               "educ_primary","educ_secondary","educ_tertiary",
               "asset_quintile","stateOyo")

primary_coef   <- coef_res   %>% filter(Sample==PRIMARY_SAMPLE, Spatial_Cfg==PRIMARY_SPATIAL)
primary_scalar <- scalar_res %>% filter(Sample==PRIMARY_SAMPLE, Spatial_Cfg==PRIMARY_SPATIAL)

# Plot 1: Bias violin
cat("  Plot 1: Bias violin...\n")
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
ggsave("05_results/simulation/plot_01_bias_violin.png", p1, width=10, height=7, dpi=200)

# Plot 2: Coverage heatmap
cat("  Plot 2: Coverage heatmap...\n")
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
  theme_sim + theme(axis.text.x=element_text(angle=30, hjust=1)) +
  labs(title="Per-Coefficient Coverage of 90% Credible Intervals",
       subtitle="Target = 0.90 | Red = under-covered, Blue = over-covered",
       x=NULL, y=NULL)
ggsave("05_results/simulation/plot_02_coverage_heatmap.png", p2, width=11, height=7, dpi=200)

# Plot 3: Calibration curve
cat("  Plot 3: Calibration curve...\n")
cal_dat <- primary_coef %>%
  filter(DGP=="Simplex") %>%
  group_by(Model) %>%
  summarise(Cover50=mean(Cover50, na.rm=TRUE),
            Cover90=mean(Cover90, na.rm=TRUE), .groups="drop") %>%
  pivot_longer(c(Cover50,Cover90), names_to="Nominal", values_to="Empirical") %>%
  mutate(Nominal_val=ifelse(Nominal=="Cover50", 0.50, 0.90))

p3 <- ggplot(cal_dat, aes(x=Nominal_val, y=Empirical, colour=Model, shape=Model)) +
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
ggsave("05_results/simulation/plot_03_coverage_calibration.png", p3, width=7, height=6, dpi=200)

# Plot 4: Spatial recovery
cat("  Plot 4: Spatial recovery...\n")
p4 <- primary_scalar %>%
  filter(Model %in% c("Spatial_Simplex","Spatial_Beta"), !is.na(Spatial_Cor)) %>%
  ggplot(aes(x=DGP, y=Spatial_Cor, fill=Model)) +
  geom_boxplot(alpha=0.7, outlier.size=0.5) +
  geom_hline(yintercept=1, linetype="dashed", colour="grey30") +
  scale_fill_manual(values=model_colours) +
  theme_sim +
  labs(title="Spatial Effect Recovery",
       subtitle="Correlation: true spatial effects vs posterior mean per ward",
       x="DGP scenario", y="Pearson correlation (higher = better)")
ggsave("05_results/simulation/plot_04_spatial_recovery.png", p4, width=9, height=5, dpi=200)

# Plot 5: MSPR by sample size
cat("  Plot 5: MSPR...\n")
p5 <- scalar_res %>%
  filter(Spatial_Cfg==PRIMARY_SPATIAL) %>%
  ggplot(aes(x=Model, y=MSPR, fill=Model)) +
  geom_boxplot(alpha=0.7, outlier.size=0.3) +
  scale_fill_manual(values=model_colours) +
  scale_y_log10() +
  facet_grid(Sample~DGP) +
  theme_sim + theme(axis.text.x=element_text(angle=30, hjust=1)) +
  labs(title="Out-of-Sample Prediction Error (MSPR)",
       subtitle="Log scale | Rows = sample size | Columns = DGP",
       x=NULL, y="MSPR (log scale, lower = better)")
ggsave("05_results/simulation/plot_05_mspr_boxplot.png", p5, width=11, height=9, dpi=200)

# Plot 6: RMSE by spatial config
cat("  Plot 6: RMSE by scenario...\n")
p6 <- scalar_res %>%
  ggplot(aes(x=tau_true, y=RMSE, colour=Model, group=Model)) +
  stat_summary(fun=mean, geom="line", linewidth=0.9) +
  stat_summary(fun=mean, geom="point", size=2.5) +
  stat_summary(fun.data=mean_se, geom="errorbar", width=0.02) +
  scale_colour_manual(values=model_colours) +
  facet_grid(Sample~DGP) +
  theme_sim +
  labs(title="Coefficient RMSE by Spatial Dependence Strength",
       subtitle="x-axis: true tau (0.30=weak, 0.80=strong)",
       x="True spatial scale (tau)", y="RMSE of posterior means")
ggsave("05_results/simulation/plot_06_rmse_by_scenario.png", p6, width=11, height=9, dpi=200)

# Plot 7: Hyperparameter recovery
cat("  Plot 7: Hyperparameter recovery...\n")
p7 <- scalar_res %>%
  filter(Model %in% c("Spatial_Simplex","Spatial_Beta"),
         Sample==PRIMARY_SAMPLE, !is.na(Tau_Est)) %>%
  select(Model, DGP, tau_true, Tau_Est, Phi_Est) %>%
  pivot_longer(c(Tau_Est,Phi_Est), names_to="Param", values_to="Est") %>%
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
ggsave("05_results/simulation/plot_07_hyperpar_recovery.png", p7, width=11, height=7, dpi=200)

# Plot 8: MCMC diagnostics
cat("  Plot 8: MCMC diagnostics...\n")
p8 <- scalar_res %>%
  filter(Model %in% c("Spatial_Simplex","Spatial_Beta"), Sample==PRIMARY_SAMPLE) %>%
  select(Model, DGP, Spatial_Cfg, Pct_Rhat_Bad, Pct_ESS_Bad) %>%
  pivot_longer(c(Pct_Rhat_Bad,Pct_ESS_Bad), names_to="Diag", values_to="Pct") %>%
  mutate(Diag=recode(Diag, Pct_Rhat_Bad="% params: Rhat > 1.05",
                           Pct_ESS_Bad ="% params: ESS < 400")) %>%
  ggplot(aes(x=Model, y=Pct, fill=Model)) +
  geom_boxplot(alpha=0.7, outlier.size=0.3) +
  geom_hline(yintercept=5, linetype="dashed", colour="red") +
  scale_fill_manual(values=model_colours) +
  facet_grid(Diag~DGP, scales="free_y") +
  theme_sim + theme(axis.text.x=element_text(angle=30, hjust=1)) +
  labs(title="MCMC Convergence Diagnostics Across Replicates",
       subtitle="Red line = 5% concern threshold",
       x=NULL, y="% of parameters flagged")
ggsave("05_results/simulation/plot_08_mcmc_diagnostics.png", p8, width=11, height=7, dpi=200)

# Plot 9: Compute time
cat("  Plot 9: Compute time...\n")
p9 <- scalar_res %>%
  filter(!is.na(Wall_Sec)) %>%
  ggplot(aes(x=Sample, y=Wall_Sec/60, fill=Model)) +
  geom_boxplot(alpha=0.7, outlier.size=0.3) +
  scale_fill_manual(values=model_colours) +
  facet_wrap(~DGP) +
  theme_sim +
  labs(title="Computational Cost per Model Fit",
       subtitle="Demonstrates feasibility at real-data scale",
       x="Sample size", y="Wall-clock time (minutes)")
ggsave("05_results/simulation/plot_09_compute_time.png", p9, width=10, height=5, dpi=200)

cat("\n====== All outputs saved to 05_results/simulation/ ======\n")
cat("====== Simulation study complete ======\n")
