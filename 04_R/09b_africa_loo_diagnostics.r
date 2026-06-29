# ==============================================================================
# FILE: 04_R/09b_africa_loo_diagnostics.r
# PURPOSE: Investigate Pareto-k warning from Spatial Simplex LOO,
#          apply moment matching correction, and produce the final
#          comparison table for the application chapter.
#
# Run this AFTER 09_africa_results.r has produced loo_sp_simplex and
# loo_sp_beta. It does not refit any model.
# ==============================================================================

suppressPackageStartupMessages({
  library(cmdstanr)
  library(loo)
  library(dplyr)
  library(readr)
  library(ggplot2)
})

cat("====== 09b_africa_loo_diagnostics.r ======\n\n")

# Load fitted models and data
fit_sp_simplex <- readRDS("05_results/model_fits/africa_fit_spatial_simplex.rds")
fit_sp_beta    <- readRDS("05_results/model_fits/africa_fit_spatial_beta.rds")
dat            <- readr::read_csv("02_data/processed/africa_analysis_ready.csv",
                                   show_col_types = FALSE)

# Recompute LOO (in case this script is run standalone)
loo_sp_simplex <- fit_sp_simplex$loo()
loo_sp_beta    <- fit_sp_beta$loo()

# ==============================================================================
# 1. Identify high-k observations
# ==============================================================================
cat("--- Pareto-k diagnostics: Spatial Simplex ---\n")

k_simplex <- loo_sp_simplex$diagnostics$pareto_k
k_beta    <- loo_sp_beta$diagnostics$pareto_k

k_df <- dat %>%
  select(region_id, iso3, country_name, u5mr_prop) %>%
  mutate(
    k_simplex = k_simplex,
    k_beta    = k_beta,
    k_flag    = case_when(
      k_simplex > 1.0 ~ "Very high (> 1.0)",
      k_simplex > 0.7 ~ "High (0.7 – 1.0)",
      k_simplex > 0.5 ~ "OK (0.5 – 0.7)",
      TRUE            ~ "Good (< 0.5)"
    )
  ) %>%
  arrange(desc(k_simplex))

cat("\nTop 10 observations by Pareto-k (Spatial Simplex):\n")
print(k_df %>% select(iso3, country_name, u5mr_prop, k_simplex, k_beta, k_flag) %>%
        head(10), n = 10)

cat(sprintf("\nSummary: %d obs with k > 0.7, %d obs with k > 1.0\n",
            sum(k_simplex > 0.7), sum(k_simplex > 1.0)))
cat(sprintf("  Beta model: %d obs with k > 0.7\n\n", sum(k_beta > 0.7)))

# ==============================================================================
# 2. Pareto-k plot
# ==============================================================================
cat("Producing Pareto-k plot...\n")

p_k <- ggplot(k_df, aes(x = reorder(iso3, k_simplex), y = k_simplex,
                         colour = k_flag)) +
  geom_point(size = 2.5) +
  geom_hline(yintercept = c(0.5, 0.7, 1.0),
             linetype = "dashed", colour = c("gold", "orange", "red"),
             linewidth = 0.6) +
  coord_flip() +
  scale_colour_manual(values = c(
    "Good (< 0.5)"      = "steelblue",
    "OK (0.5 – 0.7)"    = "gold3",
    "High (0.7 – 1.0)"  = "darkorange",
    "Very high (> 1.0)" = "firebrick"
  )) +
  labs(
    title    = "Pareto-k Diagnostics: Spatial Simplex Model",
    subtitle = "Dashed lines at k = 0.5, 0.7, 1.0",
    x = NULL, y = "Pareto-k",
    colour = "k category"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")

ggsave("05_results/plots/africa_pareto_k.pdf", p_k,
       width = 7, height = 8, device = "pdf")
cat("  Saved: africa_pareto_k.pdf\n\n")

# ==============================================================================
# 3. Moment matching correction for high-k observations
# ==============================================================================
cat("--- Applying moment matching correction to Spatial Simplex LOO ---\n")
cat("  (This may take a few minutes)\n")

loo_sp_simplex_mm <- tryCatch({
  fit_sp_simplex$loo(moment_match = TRUE)
}, error = function(e) {
  cat("  Moment matching failed:", conditionMessage(e), "\n")
  cat("  Falling back to uncorrected LOO.\n")
  loo_sp_simplex
})

cat("\n  Corrected Pareto-k summary:\n")
k_mm <- loo_sp_simplex_mm$diagnostics$pareto_k
cat(sprintf("  k > 0.7: %d  |  k > 1.0: %d\n\n",
            sum(k_mm > 0.7), sum(k_mm > 1.0)))

# ==============================================================================
# 4. Final LOO comparison: original vs moment-matched
# ==============================================================================
cat("--- Final LOO Comparison ---\n\n")

comp_original <- loo::loo_compare(loo_sp_simplex, loo_sp_beta)
comp_mm       <- loo::loo_compare(loo_sp_simplex_mm, loo_sp_beta)

cat("Original (uncorrected) LOO:\n")
print(comp_original)
cat()
cat("Moment-matched LOO (corrected):\n")
print(comp_mm)

# ==============================================================================
# 5. Final comparison table
# ==============================================================================
cat("\n--- Final Model Comparison Table ---\n\n")

# Extract ELPD values
make_row <- function(label, loo_obj, rmse, crps, is_mm = FALSE) {
  if (!is.null(loo_obj)) {
    elpd <- round(loo_obj$estimates["elpd_loo", "Estimate"], 1)
    se   <- round(loo_obj$estimates["elpd_loo", "SE"], 3)
    p    <- round(loo_obj$estimates["p_loo",    "Estimate"], 3)
    mm_flag <- if (is_mm) "*" else ""
  } else {
    elpd <- NA; se <- NA; p <- NA; mm_flag <- ""
  }
  data.frame(
    Model     = paste0(label, mm_flag),
    RMSE      = round(rmse, 5),
    ELPD_LOO  = elpd,
    ELPD_SE   = se,
    P_LOO     = p,
    stringsAsFactors = FALSE
  )
}

# You will need to pass in the RMSE and CRPS values from 09_africa_results.r
# If running standalone, reload the comparison_table from there.
cat("Note: RMSE and CRPS values should be loaded from 09_africa_results.r\n")
cat("      The LOO values are updated here with moment matching.\n\n")

final_loo <- data.frame(
  Model = c("Spatial Simplex (BYM2)", "Spatial Simplex (BYM2, MM-corrected)",
            "Spatial Beta (BYM2)"),
  ELPD_LOO = c(
    round(loo_sp_simplex$estimates["elpd_loo", "Estimate"], 1),
    round(loo_sp_simplex_mm$estimates["elpd_loo", "Estimate"], 1),
    round(loo_sp_beta$estimates["elpd_loo", "Estimate"], 1)
  ),
  ELPD_SE = c(
    round(loo_sp_simplex$estimates["elpd_loo", "SE"], 3),
    round(loo_sp_simplex_mm$estimates["elpd_loo", "SE"], 3),
    round(loo_sp_beta$estimates["elpd_loo", "SE"], 3)
  ),
  P_LOO = c(
    round(loo_sp_simplex$estimates["p_loo", "Estimate"], 3),
    round(loo_sp_simplex_mm$estimates["p_loo", "Estimate"], 3),
    round(loo_sp_beta$estimates["p_loo", "Estimate"], 3)
  )
)

print(final_loo)

saveRDS(list(
  loo_simplex_original = loo_sp_simplex,
  loo_simplex_mm       = loo_sp_simplex_mm,
  loo_beta             = loo_sp_beta,
  k_df                 = k_df
), "05_results/loo_diagnostics.rds")

cat("\n  Saved: loo_diagnostics.rds\n")
cat("====== 09b_africa_loo_diagnostics.r complete ======\n")

