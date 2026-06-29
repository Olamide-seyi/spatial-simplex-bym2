# ==============================================================================
# FILE: 04_R/01_data_prep.r
# PURPOSE: Data cleaning, adjacency matrix construction, and preparation
#          of analysis-ready datasets for model fitting
#
# INPUTS  (from 02_data/raw/):
#   - Oyo_Kwara_Wards.shp      <- Ward-level shapefile
#   - wards_attributes.csv     <- CRT ward-level covariates and outcomes
#   - adjacency_edges.csv      <- Pre-computed adjacency edge list
#
# OUTPUTS (to 02_data/processed/):
#   - wards_clean.csv          <- Cleaned ward-level dataset
#   - adjacency_csr.rds        <- Sparse precision matrix Q in CSR format
#   - stan_data_full.rds       <- Ready-to-use Stan data list (full dataset)
# ==============================================================================

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
setwd("..")   # Move up to PhD_Spatial_Simplex root

suppressPackageStartupMessages({
  library(sf)
  library(spdep)
  library(Matrix)
  library(dplyr)
  library(readr)
})

cat("====== 01_data_prep.r ======\n\n")

# ------------------------------------------------------------------------------
# 1. Load raw data
# ------------------------------------------------------------------------------
cat("Loading raw data...\n")

# Ward shapefile
wards_sf <- sf::st_read("02_data/raw/Oyo_Kwara_Wards 1.shp", quiet = TRUE)
cat(sprintf("  Shapefile loaded: %d wards\n", nrow(wards_sf)))

# Ward attributes (outcomes + covariates from CRT)
attrs <- readr::read_csv("02_data/raw/wards_attributes.csv", show_col_types = FALSE)
cat(sprintf("  Attributes loaded: %d rows, %d columns\n", nrow(attrs), ncol(attrs)))

# Pre-computed adjacency edges (ward_i -> ward_j pairs)
edges <- readr::read_csv("02_data/raw/adjacency_edges.csv", show_col_types = FALSE)
cat(sprintf("  Adjacency edges loaded: %d edges\n", nrow(edges)))

# ------------------------------------------------------------------------------
# 2. Clean and validate the outcome variable
# ------------------------------------------------------------------------------
cat("\nCleaning outcome variable...\n")

# Outcome: immunisation coverage rate (should be in (0,1))
# Flag any values at or outside the boundary
boundary_cases <- attrs %>%
  filter(coverage <= 0 | coverage >= 1 | is.na(coverage))

if (nrow(boundary_cases) > 0) {
  cat(sprintf("  WARNING: %d wards have coverage at 0, 1, or NA\n",
              nrow(boundary_cases)))
  cat("  Applying epsilon adjustment (1e-6) to boundary values\n")
}

attrs <- attrs %>%
  mutate(
    coverage_raw = coverage,
    coverage = pmin(pmax(coverage, 1e-6), 1 - 1e-6)
  )

cat(sprintf("  Coverage range after cleaning: [%.4f, %.4f]\n",
            min(attrs$coverage), max(attrs$coverage)))

# ------------------------------------------------------------------------------
# 3. Standardise continuous covariates
# ------------------------------------------------------------------------------
cat("\nStandardising continuous covariates...\n")

attrs <- attrs %>%
  mutate(
    wealth_index_std    = as.numeric(scale(wealth_index)),
    baseline_std        = as.numeric(scale(baseline)),
    facility_density_std = as.numeric(scale(facility_density)),
    remoteness_std      = as.numeric(scale(remoteness))
  )

# Ensure factor levels are explicit and stable
attrs <- attrs %>%
  mutate(
    arm = factor(arm, levels = c("Control", "TV", "DFF", "TV_DFF")),
    settlement_type = factor(settlement_type,
                             levels = c("Rural", "PeriUrban", "Urban"))
  )

cat(sprintf("  arm levels: %s\n", paste(levels(attrs$arm), collapse = ", ")))
cat(sprintf("  settlement levels: %s\n",
            paste(levels(attrs$settlement_type), collapse = ", ")))

# ------------------------------------------------------------------------------
# 4. Build ward adjacency matrix
# ------------------------------------------------------------------------------
cat("\nBuilding adjacency matrix...\n")

q <- nrow(attrs)   # Number of wards

# Build sparse adjacency matrix W from edge list
W <- Matrix::sparseMatrix(
  i    = edges$ward_i,
  j    = edges$ward_j,
  x    = 1,
  dims = c(q, q)
)
diag(W) <- 0
W <- Matrix::drop0((W + Matrix::t(W)) > 0)   # Ensure symmetry

# Check connectivity
nb_counts <- Matrix::rowSums(W)
isolated  <- sum(nb_counts == 0)
if (isolated > 0) {
  warning(sprintf("%d ward(s) have no neighbours — check shapefile.", isolated))
} else {
  cat(sprintf("  All %d wards have at least one neighbour\n", q))
}
cat(sprintf("  Mean neighbours per ward: %.2f\n", mean(nb_counts)))

# ICAR precision matrix Q = D - W
deg_q <- as.numeric(Matrix::rowSums(W))
Q     <- Matrix::Diagonal(x = deg_q) - W

# Convert Q to CSR format for Stan
Qt  <- as(Matrix::t(Q), "dgCMatrix")
Q_x <- as.vector(Qt@x)
Q_v <- as.integer(Qt@i + 1L)
Q_u <- as.integer(Qt@p + 1L)
Q_n <- length(Q_x)

adjacency_csr <- list(
  Q     = Q,
  Q_n   = Q_n,
  Q_x   = Q_x,
  Q_v   = Q_v,
  Q_u   = Q_u,
  q     = q
)

cat(sprintf("  Precision matrix Q: %d x %d, %d non-zeros\n", q, q, Q_n))

# ------------------------------------------------------------------------------
# 5. Build Stan data list (full dataset)
# ------------------------------------------------------------------------------
cat("\nBuilding Stan data list...\n")

X <- model.matrix(
  ~ 1 + arm + settlement_type + wealth_index_std +
    baseline_std + facility_density_std + remoteness_std,
  data = attrs
)

Z <- model.matrix(~ 1, data = attrs)   # Intercept-only dispersion

stan_data_full <- list(
  N          = nrow(attrs),
  Q_count    = q,
  region_idx = attrs$region_id,
  P          = ncol(X),
  Kd         = ncol(Z),
  y          = attrs$coverage,
  X          = X,
  Z          = Z,
  Q_n        = Q_n,
  Q_x        = Q_x,
  Q_v        = Q_v,
  Q_u        = Q_u
)

cat(sprintf("  N = %d observations, P = %d mean covariates, Q = %d wards\n",
            stan_data_full$N, stan_data_full$P, q))

# ------------------------------------------------------------------------------
# 6. Save outputs
# ------------------------------------------------------------------------------
cat("\nSaving outputs to 02_data/processed/...\n")

readr::write_csv(attrs, "02_data/processed/wards_clean.csv")
saveRDS(adjacency_csr,  "02_data/processed/adjacency_csr.rds")
saveRDS(stan_data_full, "02_data/processed/stan_data_full.rds")

cat("  wards_clean.csv       -> saved\n")
cat("  adjacency_csr.rds     -> saved\n")
cat("  stan_data_full.rds    -> saved\n")
cat("\n====== 01_data_prep.r complete ======\n")
