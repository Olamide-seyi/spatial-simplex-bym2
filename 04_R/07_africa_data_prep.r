# ==============================================================================
# FILE: 04_R/07_africa_data_prep_FIXED.r
# PURPOSE: Data preparation for Africa U5MR application
#          FIX APPLIED: Ensure u5mr_prop = u5mr_per1000 / 1000 for ALL rows.
#          Five countries (COD, COG, EGY, GMB, SOM) had the raw rate stored
#          in u5mr_prop instead of the proportion. This corrupted the Stan data
#          list with y-values > 1, which broke the simplex (and beta) likelihood
#          and caused the catastrophic treedepth blow-up.
#
# WHAT CHANGED vs 07_africa_data_prep.r:
#   Line 47-50: Explicit recomputation of u5mr_prop from u5mr_per1000,
#               replacing any raw-rate values that survived into the column.
#               A hard assertion then guards against future reintroduction.
#
# INPUTS  (from 02_data/processed/):
#   africa_u5mr_wb2022.csv
#   africa_adjacency_csr.json
# INPUTS  (from 02_data/raw/):
#   africa_countries_50m.shp
#
# OUTPUTS (to 02_data/processed/):
#   africa_stan_data.rds
#   africa_sf.rds
#   africa_analysis_ready.csv
# ==============================================================================

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
setwd("..")

suppressPackageStartupMessages({
  library(sf)
  library(Matrix)
  library(dplyr)
  library(readr)
  library(jsonlite)
})

cat("====== 07_africa_data_prep_FIXED.r ======\n\n")

# ------------------------------------------------------------------------------
# 1. Load World Bank data
# ------------------------------------------------------------------------------
cat("Loading World Bank data...\n")

dat <- readr::read_csv("02_data/processed/africa_u5mr_wb2022.csv",
                       show_col_types = FALSE)

cat(sprintf("  %d countries, %d columns\n", nrow(dat), ncol(dat)))

# ------------------------------------------------------------------------------
# *** BUG FIX: Recompute u5mr_prop from u5mr_per1000 for ALL rows ***
# ------------------------------------------------------------------------------
# The source CSV had 5 countries (COD, COG, EGY, GMB, SOM) where u5mr_prop
# was mistakenly left as the per-1000 rate rather than the proportion.
# We do NOT trust the existing u5mr_prop column; we recompute it outright.
# ------------------------------------------------------------------------------
dat <- dat %>%
  mutate(u5mr_prop = u5mr_per1000 / 1000)

cat(sprintf("  u5mr_prop recomputed from u5mr_per1000 / 1000\n"))
cat(sprintf("  Response range: [%.4f, %.4f]\n",
            min(dat$u5mr_prop), max(dat$u5mr_prop)))

# Hard guard: must be strictly in (0, 1)
if (any(dat$u5mr_prop <= 0 | dat$u5mr_prop >= 1)) {
  bad <- dat %>% filter(u5mr_prop <= 0 | u5mr_prop >= 1) %>%
    select(iso3, country_name, u5mr_per1000, u5mr_prop)
  cat("ERROR: The following rows have u5mr_prop outside (0, 1):\n")
  print(bad)
  stop("u5mr_prop must be strictly in (0, 1). Check source data.")
}
cat("  Assertion passed: all u5mr_prop in (0, 1)\n")

# ------------------------------------------------------------------------------
# 2. Standardise continuous covariates
# ------------------------------------------------------------------------------
cat("\nStandardising covariates...\n")

dat <- dat %>%
  mutate(
    log_gdp_pc     = as.numeric(scale(log(gdp_pc_usd))),
    log_health_exp = as.numeric(scale(log(health_exp_pc))),
    urban_std      = as.numeric(scale(urban_pct)),
    fertility_std  = as.numeric(scale(fertility)),
    fem_educ_std   = as.numeric(scale(fem_educ_pct))
  )

cat("  Covariates standardised (log GDP and health exp log-transformed)\n")

# ------------------------------------------------------------------------------
# 3. Build design matrices
# ------------------------------------------------------------------------------
cat("\nBuilding design matrices...\n")

X <- model.matrix(~ 1 + log_gdp_pc + log_health_exp + urban_std +
                    fertility_std + fem_educ_std,
                  data = dat)

Z <- model.matrix(~ 1, data = dat)

cat(sprintf("  X: %d x %d  (intercept + 5 covariates)\n", nrow(X), ncol(X)))
cat(sprintf("  Z: %d x %d  (intercept only)\n", nrow(Z), ncol(Z)))
cat(sprintf("  Covariate names: %s\n", paste(colnames(X), collapse = ", ")))

# ------------------------------------------------------------------------------
# 4. Load adjacency (CSR format for Stan)
# ------------------------------------------------------------------------------
cat("\nLoading adjacency matrix...\n")

csr <- jsonlite::fromJSON("02_data/processed/africa_adjacency_csr.json")

cat(sprintf("  Q_count = %d regions\n", csr$Q_count))
cat(sprintf("  Q_n = %d non-zeros in precision matrix\n", csr$Q_n))

stopifnot(csr$Q_count == nrow(dat))
stopifnot(length(csr$Q_u) == csr$Q_count + 1)

# ------------------------------------------------------------------------------
# 5. Build Stan data list
# ------------------------------------------------------------------------------
cat("\nBuilding Stan data list...\n")

N <- nrow(dat)

stan_data <- list(
  N          = N,
  Q_count    = csr$Q_count,
  region_idx = as.integer(dat$region_id),
  P          = ncol(X),
  Kd         = ncol(Z),
  y          = dat$u5mr_prop,     # Now guaranteed in (0,1)
  X          = X,
  Z          = Z,
  Q_n        = csr$Q_n,
  Q_x        = csr$Q_x,
  Q_v        = as.integer(csr$Q_v),
  Q_u        = as.integer(csr$Q_u)
)

cat(sprintf("  N = %d, Q_count = %d, P = %d, Kd = %d\n",
            stan_data$N, stan_data$Q_count, stan_data$P, stan_data$Kd))
cat(sprintf("  y range: [%.4f, %.4f]  mean = %.4f  median = %.4f\n",
            min(stan_data$y), max(stan_data$y),
            mean(stan_data$y), median(stan_data$y)))

# ------------------------------------------------------------------------------
# 6. Load and prepare shapefile for plotting
# ------------------------------------------------------------------------------
cat("\nLoading Africa shapefile...\n")

africa_sf <- sf::st_read("02_data/raw/africa_countries_50m.shp", quiet = TRUE)

africa_sf <- africa_sf %>%
  rename(iso3 = ISO_A3_EH) %>%
  filter(iso3 %in% dat$iso3) %>%
  left_join(dat, by = "iso3") %>%
  arrange(region_id)

cat(sprintf("  Shapefile matched: %d features\n", nrow(africa_sf)))
stopifnot(nrow(africa_sf) == N)

# ------------------------------------------------------------------------------
# 7. Save outputs
# ------------------------------------------------------------------------------
cat("\nSaving outputs...\n")

saveRDS(stan_data,  "02_data/processed/africa_stan_data.rds")
saveRDS(africa_sf,  "02_data/processed/africa_sf.rds")
readr::write_csv(dat, "02_data/processed/africa_analysis_ready.csv")

cat("  africa_stan_data.rds      -> saved\n")
cat("  africa_sf.rds             -> saved\n")
cat("  africa_analysis_ready.csv -> saved\n")

# ------------------------------------------------------------------------------
# 8. Summary
# ------------------------------------------------------------------------------
cat("\n====== Data Summary ======\n")
cat(sprintf("  Countries:       %d\n", N))
cat(sprintf("  Response:        Under-5 mortality rate (proportion)\n"))
cat(sprintf("  Response range:  [%.4f, %.4f]  (mean = %.4f)\n",
            min(dat$u5mr_prop), max(dat$u5mr_prop), mean(dat$u5mr_prop)))
cat(sprintf("  Covariates:      log(GDP pc), log(Health exp pc),\n"))
cat(sprintf("                   Urbanisation, Fertility, Female education\n"))
cat(sprintf("  Spatial units:   %d countries, %d adjacency edges\n",
            csr$Q_count, csr$Q_n))

cat("\n====== 07_africa_data_prep_FIXED.r complete ======\n")
cat("Next: source('04_R/08_africa_fit_models_FIXED.r')\n")