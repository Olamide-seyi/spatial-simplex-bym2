# ==============================================================================
# FILE: 04_R/02_simulation.r
# PURPOSE: Generate a single synthetic spatial simplex dataset with known
#          true parameters, using covariates that mirror the real CRT data
#
# COVARIATE STRUCTURE (observation-level unless noted):
#   Individual:
#     - female_infant        binary (0/1)
#     - age_infant_weeks     continuous, ~Uniform(6, 52)
#   Household:
#     - state                factor: "Kwara" (ref) vs "Oyo"; assigned at ward level
#     - household_size       count, ~NegBin(mean=5, size=3)
#     - asset_quintile       ordinal 1-5; correlated with urban
#   Travel time to health facility (mutually exclusive, ref = <30 min):
#     - travel_30_60         binary
#     - travel_gt60          binary
#   Caregiver:
#     - age_caregiver        continuous, ~Normal(28, 6), clipped [16, 55]
#     - educ_primary         binary  \
#     - educ_secondary       binary   | mutually exclusive; ref = None
#     - educ_tertiary        binary  /
#     - yoruba               binary (ethnicity; ref = non-Yoruba)
#     - christian            binary  \
#     - muslim               binary   | mutually exclusive; ref = Other
#   Ward-level (region):
#     - arm                  factor: Control / TV / DFF / TV_DFF
#     - settlement_type      factor: Rural / PeriUrban / Urban
#
# INPUTS:  None (fully synthetic)
# OUTPUTS (to 02_data/simulated/):
#   - sim_spatial_simplex.csv
#   - sim_true_params.rds
# ==============================================================================

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
setwd("..")

suppressPackageStartupMessages({
  library(Matrix)
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(tidyr)
  library(MASS)       # for rnegbin
})

cat("====== 02_simulation.r ======\n\n")
set.seed(2026)

# ------------------------------------------------------------------------------
# 1. True simplex random number generator (rejection sampling)
#    Ref: Barndorff-Nielsen & Jorgensen (1991)
#    Deviance denominator: y*(1-y)*m^2*(1-m)^2  [CORRECTED]
# ------------------------------------------------------------------------------
rsimplex_true <- function(n, mu, sigma2) {
  y_out <- numeric(n)
  for (i in 1:n) {
    m <- max(1e-4, min(0.9999, mu[i]))
    s <- sigma2[i]
    dsimplex_val <- function(y) {
      if (y <= 0 || y >= 1) return(0)
      deviance <- (y - m)^2 / (y * (1 - y) * m^2 * (1 - m)^2)
      (1 / sqrt(2 * pi * s * (y * (1 - y))^3)) * exp(-deviance / (2 * s))
    }
    max_d <- dsimplex_val(m) * 1.5
    found <- FALSE
    while (!found) {
      prop <- runif(1)
      if (runif(1) < dsimplex_val(prop) / max_d) { y_out[i] <- prop; found <- TRUE }
    }
  }
  return(y_out)
}

# ------------------------------------------------------------------------------
# 2. Setup dimensions
# ------------------------------------------------------------------------------
q              <- 100    # Number of spatial regions (wards)
obs_per_region <- 10     # Households per ward
N              <- q * obs_per_region

cat(sprintf("Simulating N = %d observations across q = %d wards\n\n", N, q))

# ------------------------------------------------------------------------------
# 3. Build synthetic ring adjacency
# ------------------------------------------------------------------------------
adj_i <- c(1:q, 1:q)
adj_j <- c(2:q, 1, q, 1:(q - 1))
W_q   <- Matrix::sparseMatrix(i = adj_i, j = adj_j, x = 1, dims = c(q, q))
diag(W_q) <- 0
W_q   <- Matrix::drop0((W_q + Matrix::t(W_q)) > 0)

deg_q <- as.numeric(Matrix::rowSums(W_q))
Q_adj <- Matrix::Diagonal(x = deg_q) - W_q
Qs_q  <- Q_adj + 1e-5 * Matrix::Diagonal(q)
Cs_q  <- Matrix::Cholesky(Qs_q, LDL = TRUE)
rnorm_prec <- function(n_r, chol_prec) as.numeric(solve(chol_prec, rnorm(n_r)))

# ------------------------------------------------------------------------------
# 4. Spatial random effects
# ------------------------------------------------------------------------------
phi_true <- 0.70
tau_true <- 0.80

u_struct      <- as.numeric(scale(rnorm_prec(q, Cs_q)))
v_iid         <- rnorm(q)
spatial_eff_q <- tau_true * (sqrt(phi_true) * u_struct + sqrt(1 - phi_true) * v_iid)

# ------------------------------------------------------------------------------
# 5. Ward-level (region) covariates
#    arm and settlement_type are assigned at ward level — all households in
#    the same ward share the same arm and settlement type.
# ------------------------------------------------------------------------------
regions_df <- data.frame(
  region_id       = 1:q,
  spatial_eff     = spatial_eff_q,

  # CRT intervention arm (1 ward = 1 cluster)
  arm = factor(
    sample(c("Control", "TV", "DFF", "TV_DFF"), q, replace = TRUE),
    levels = c("Control", "TV", "DFF", "TV_DFF")
  ),

  # Settlement type — determines downstream household-level probabilities
  settlement_type = factor(
    sample(c("Rural", "PeriUrban", "Urban"), q, replace = TRUE,
           prob = c(0.55, 0.30, 0.15)),
    levels = c("Rural", "PeriUrban", "Urban")
  ),

  # State: assigned at ward level (every household in a ward shares the same state)
  # Oyo: ~28 LGAs / ~330 wards; Kwara: ~16 LGAs / ~193 wards (~60/40 split)
  # Reference level = Kwara (Oyo is the comparison category)
  state = factor(
    sample(c("Kwara", "Oyo"), q, replace = TRUE, prob = c(0.40, 0.60)),
    levels = c("Kwara", "Oyo")
  )
)

# ------------------------------------------------------------------------------
# 6. Household / individual covariates
#    Generated at observation level; some correlated with settlement type
#    to reflect realistic patterns in Nigerian household survey data.
# ------------------------------------------------------------------------------
df <- data.frame(
  obs_id    = 1:N,
  region_id = rep(1:q, each = obs_per_region)
) %>%
  left_join(regions_df, by = "region_id") %>%
  mutate(

    # --- Infant characteristics ---
    female_infant    = rbinom(N, 1, prob = 0.50),
    age_infant_weeks = round(runif(N, min = 6, max = 52)),

    # --- Household ---
    # Household size: NegBin; urban households slightly smaller
    household_size = pmax(1L, as.integer(MASS::rnegbin(
      N,
      mu   = ifelse(settlement_type == "Urban", 4.5,
             ifelse(settlement_type == "PeriUrban", 5.0, 5.5)),
      theta = 3
    ))),

    # Asset quintile: 1 (poorest) to 5 (richest)
    # Urban areas skewed toward higher quintiles
    # Fix: sapply row-by-row avoids ifelse returning a vector instead of matrix
    asset_quintile = sapply(settlement_type, function(s) {
      p <- if (s == "Urban")    c(0.05, 0.10, 0.20, 0.30, 0.35)
           else if (s == "PeriUrban") c(0.10, 0.20, 0.30, 0.25, 0.15)
           else                       c(0.25, 0.30, 0.25, 0.15, 0.05)
      sample(1:5, 1, prob = p)
    }),

    # Travel time to health facility (mutually exclusive; ref = <30 min)
    # Rural areas more likely to have long travel times
    travel_cat = {
      p_lt30 <- ifelse(settlement_type == "Urban",    0.75,
                ifelse(settlement_type == "PeriUrban",0.55, 0.35))
      p_3060 <- ifelse(settlement_type == "Urban",    0.18,
                ifelse(settlement_type == "PeriUrban",0.30, 0.35))
      # p_gt60 = 1 - p_lt30 - p_3060
      sapply(1:N, function(i) {
        p <- c(p_lt30[i], p_3060[i], 1 - p_lt30[i] - p_3060[i])
        sample(c("lt30","t3060","gt60"), 1, prob = p)
      })
    },

    # --- Caregiver ---
    age_caregiver = pmin(pmax(round(rnorm(N, mean = 28, sd = 6)), 16), 55),

    # Education: mutually exclusive categories (ref = None)
    # Urban caregivers more educated; positively correlated with asset quintile
    educ_cat = {
      p_none <- pmax(0.05, 0.50 - 0.06 * (asset_quintile - 1) -
                     0.05 * (settlement_type == "Urban"))
      p_prim <- 0.20 + 0.02 * (asset_quintile - 1)
      p_sec  <- 0.15 + 0.04 * (asset_quintile - 1)
      p_tert <- pmax(0, 1 - p_none - p_prim - p_sec)
      sapply(1:N, function(i) {
        p <- c(p_none[i], p_prim[i], p_sec[i], p_tert[i])
        p <- pmax(p, 0); p <- p / sum(p)
        sample(c("None","Primary","Secondary","Tertiary"), 1, prob = p)
      })
    },

    # Ethnicity: Yoruba dominant in Oyo; more mixed in Kwara
    yoruba = rbinom(N, 1,
      prob = ifelse(state == "Oyo", 0.80, 0.30)),

    # Religion: Christian / Muslim / Other (mutually exclusive; ref = Other)
    religion_cat = {
      p_chr <- ifelse(state == "Oyo", 0.55, 0.35)
      p_mus <- ifelse(state == "Oyo", 0.40, 0.60)
      sapply(1:N, function(i) {
        p <- c(p_chr[i], p_mus[i], max(0.01, 1 - p_chr[i] - p_mus[i]))
        sample(c("Christian","Muslim","Other"), 1, prob = p)
      })
    }
  ) %>%
  # Expand categorical variables to dummies
  mutate(
    travel_30_60 = as.integer(travel_cat == "t3060"),
    travel_gt60  = as.integer(travel_cat == "gt60"),
    educ_primary   = as.integer(educ_cat == "Primary"),
    educ_secondary = as.integer(educ_cat == "Secondary"),
    educ_tertiary  = as.integer(educ_cat == "Tertiary"),
    christian = as.integer(religion_cat == "Christian"),
    muslim    = as.integer(religion_cat == "Muslim")
  )

# Verify mutually exclusive dummies sum correctly
stopifnot(all(with(df, travel_30_60 + travel_gt60) <= 1))
stopifnot(all(with(df, educ_primary + educ_secondary + educ_tertiary) <= 1))
stopifnot(all(with(df, christian + muslim) <= 1))

cat("Covariate summary:\n")
cat(sprintf("  Female infant:       %.1f%%\n", 100*mean(df$female_infant)))
cat(sprintf("  Mean infant age:     %.1f weeks\n", mean(df$age_infant_weeks)))
cat(sprintf("  State (Oyo):         %.1f%%\n", 100*mean(df$state == "Oyo")))
cat(sprintf("  Mean household size: %.1f\n", mean(df$household_size)))
cat(sprintf("  Travel <30 min:      %.1f%%\n", 100*mean(df$travel_cat == "lt30")))
cat(sprintf("  Travel 30-60 min:    %.1f%%\n", 100*mean(df$travel_30_60)))
cat(sprintf("  Travel >60 min:      %.1f%%\n", 100*mean(df$travel_gt60)))
cat(sprintf("  Mean caregiver age:  %.1f years\n", mean(df$age_caregiver)))
cat(sprintf("  Educ None:           %.1f%%\n", 100*mean(df$educ_cat == "None")))
cat(sprintf("  Educ Primary:        %.1f%%\n", 100*mean(df$educ_primary)))
cat(sprintf("  Educ Secondary:      %.1f%%\n", 100*mean(df$educ_secondary)))
cat(sprintf("  Educ Tertiary:       %.1f%%\n", 100*mean(df$educ_tertiary)))
cat(sprintf("  Yoruba:              %.1f%%\n", 100*mean(df$yoruba)))
cat(sprintf("  Christian:           %.1f%%\n", 100*mean(df$christian)))
cat(sprintf("  Muslim:              %.1f%%\n", 100*mean(df$muslim)))
cat(sprintf("  Mean asset quintile: %.1f\n\n", mean(df$asset_quintile)))

# ------------------------------------------------------------------------------
# 7. Design matrix and true coefficients
# ------------------------------------------------------------------------------
X_temp <- model.matrix(
  ~ 1 + arm + settlement_type +
    female_infant + age_infant_weeks +
    state + household_size +
    travel_30_60 + travel_gt60 +
    age_caregiver +
    educ_primary + educ_secondary + educ_tertiary +
    yoruba + christian + muslim +
    asset_quintile,
  data = df
)

# True values on the logit scale
# Signs and magnitudes chosen to reflect plausible directions from
# immunisation determinants literature in sub-Saharan Africa
beta_true <- setNames(rep(0, ncol(X_temp)), colnames(X_temp))

# Intercept
beta_true["(Intercept)"]                  <-  0.30

# Intervention arm effects (positive; TV_DFF largest)
beta_true["armTV"]                        <-  0.30
beta_true["armDFF"]                       <-  0.35
beta_true["armTV_DFF"]                    <-  0.55

# Settlement (Urban/PeriUrban better access)
beta_true["settlement_typePeriUrban"]     <-  0.10
beta_true["settlement_typeUrban"]         <-  0.20

# Infant: female slightly lower (mild gender bias in some contexts)
beta_true["female_infant"]                <- -0.05
# Older infants more likely to have completed schedule
beta_true["age_infant_weeks"]             <-  0.01

# State: Oyo slightly higher coverage in this CRT context (ref = Kwara)
beta_true["stateOyo"]                <-  0.15
# Larger households slightly lower (resource dilution)
beta_true["household_size"]               <- -0.04

# Travel time (negative effect; ref = <30 min)
beta_true["travel_30_60"]                 <- -0.20
beta_true["travel_gt60"]                  <- -0.45

# Caregiver age: small positive effect (older = more experienced)
beta_true["age_caregiver"]                <-  0.01

# Education (positive gradient; ref = None)
beta_true["educ_primary"]                 <-  0.15
beta_true["educ_secondary"]               <-  0.30
beta_true["educ_tertiary"]                <-  0.45

# Ethnicity / religion
beta_true["yoruba"]                       <-  0.10
beta_true["christian"]                    <-  0.05
beta_true["muslim"]                       <-  0.10

# Asset quintile (wealth; each step up improves coverage)
beta_true["asset_quintile"]               <-  0.12

sigma2_true <- 0.80   # Slightly lower dispersion than default (tighter coverage)

cat("True regression coefficients (logit scale):\n")
print(round(beta_true, 3))
cat(sprintf("\nsigma2_true = %.2f\n", sigma2_true))
cat(sprintf("tau_true    = %.2f,  phi_true = %.2f\n\n", tau_true, phi_true))

# ------------------------------------------------------------------------------
# 8. Generate outcome
# ------------------------------------------------------------------------------
eta     <- as.numeric(X_temp %*% beta_true) + df$spatial_eff
mu_true <- plogis(eta)

cat("Generating Y from simplex distribution (rejection sampling)...\n")
cat("  (This may take 1-2 minutes for N = 1000)\n")

y_raw <- rsimplex_true(N, mu_true, rep(sigma2_true, N))
df$y  <- pmin(pmax(y_raw, 1e-6), 1 - 1e-6)

cat(sprintf("\n  Y range: [%.4f, %.4f]\n", min(df$y), max(df$y)))
cat(sprintf("  Y mean:  %.4f  (true mu mean: %.4f)\n",
            mean(df$y), mean(mu_true)))

# ------------------------------------------------------------------------------
# 9. Diagnostic plots
# ------------------------------------------------------------------------------

# Panel 1: Coverage by arm
p1 <- ggplot(df, aes(x = y)) +
  geom_histogram(bins = 40, fill = "#2c7bb6", colour = "white", alpha = 0.8) +
  facet_wrap(~ arm) +
  theme_minimal(base_size = 12) +
  labs(title = "Simulated immunisation coverage by intervention arm",
       x = "Coverage (y)", y = "Count")
print(p1)
ggsave("05_results/figures/sim_coverage_by_arm.png", p1,
       width = 8, height = 6, dpi = 150)

# Panel 2: Coverage by travel time (key access barrier)
df$travel_label <- factor(
  ifelse(df$travel_gt60 == 1, ">60 min",
  ifelse(df$travel_30_60 == 1, "30-60 min", "<30 min")),
  levels = c("<30 min", "30-60 min", ">60 min")
)

p2 <- ggplot(df, aes(x = y, fill = travel_label)) +
  geom_density(alpha = 0.5) +
  scale_fill_brewer(palette = "Set1", name = "Travel time") +
  theme_minimal(base_size = 12) +
  labs(title = "Coverage by travel time to health facility",
       x = "Coverage (y)", y = "Density")
print(p2)
ggsave("05_results/figures/sim_coverage_by_travel.png", p2,
       width = 7, height = 4, dpi = 150)

# Panel 3: Coverage by caregiver education
df$educ_label <- factor(
  ifelse(df$educ_tertiary  == 1, "Tertiary",
  ifelse(df$educ_secondary == 1, "Secondary",
  ifelse(df$educ_primary   == 1, "Primary", "None"))),
  levels = c("None", "Primary", "Secondary", "Tertiary")
)

p3 <- ggplot(df, aes(x = educ_label, y = y, fill = educ_label)) +
  geom_boxplot(alpha = 0.7, outlier.size = 0.5) +
  scale_fill_brewer(palette = "Blues") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none") +
  labs(title = "Coverage by caregiver education",
       x = "Education level", y = "Coverage (y)")
print(p3)
ggsave("05_results/figures/sim_coverage_by_education.png", p3,
       width = 6, height = 4, dpi = 150)

# Panel 4: Coverage by asset quintile
p4 <- ggplot(df, aes(x = factor(asset_quintile), y = y,
                      fill = factor(asset_quintile))) +
  geom_boxplot(alpha = 0.7, outlier.size = 0.5) +
  scale_fill_brewer(palette = "Greens") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none") +
  labs(title = "Coverage by household asset quintile",
       x = "Asset quintile (1=poorest, 5=richest)", y = "Coverage (y)")
print(p4)
ggsave("05_results/figures/sim_coverage_by_wealth.png", p4,
       width = 6, height = 4, dpi = 150)

# ------------------------------------------------------------------------------
# 10. Save outputs
# ------------------------------------------------------------------------------
cat("\nSaving outputs to 02_data/simulated/...\n")

readr::write_csv(df, "02_data/simulated/sim_spatial_simplex.csv")

true_params <- list(
  beta_true    = beta_true,
  sigma2_true  = sigma2_true,
  tau_true     = tau_true,
  phi_true     = phi_true,
  mu_true      = mu_true,
  covar_names  = colnames(X_temp),
  q            = q,
  N            = N
)
saveRDS(true_params, "02_data/simulated/sim_true_params.rds")

cat("  sim_spatial_simplex.csv -> saved\n")
cat("  sim_true_params.rds     -> saved\n")
cat("\n====== 02_simulation.r complete ======\n")
