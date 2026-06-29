# ==============================================================================
# FILE: 04_R/03q_neutral_run_heteroskedastic.r
# PURPOSE: Heteroskedastic scenario — HPC version (functions only)
#          Sourced by 03_hpc_single_rep_hetero.r; provides overrides for
#          make_neutral_dataset and run_neutral_iteration.
# ==============================================================================

GAMMA_TRUE_HETERO <- c(
  "(Intercept)" =  0.50,
  "x1"          =  0.40,
  "x2"          = -0.30
)

BETA_TRUE_NEUTRAL <- c(
  "(Intercept)" =  0.00,
  "x1"          =  0.50,
  "x2"          = -0.30,
  "x3"          =  0.40,
  "x4"          =  0.20
)

make_neutral_dataset <- function(q, obs_per_region, tau_true, phi_true,
                                 dgp_scenario, phi_prec=20) {
  N <- q * obs_per_region

  adj_i <- c(1:q, 1:q); adj_j <- c(2:q, 1, q, 1:(q-1))
  W_q   <- Matrix::sparseMatrix(i=adj_i, j=adj_j, x=1, dims=c(q,q))
  diag(W_q) <- 0
  W_q   <- Matrix::drop0((W_q + Matrix::t(W_q)) > 0)
  deg_q <- as.numeric(Matrix::rowSums(W_q))
  Q_adj <- Matrix::Diagonal(x=deg_q) - W_q
  Qs_q  <- Q_adj + 1e-5 * Matrix::Diagonal(q)
  Cs_q  <- Matrix::Cholesky(Qs_q, LDL=TRUE)
  rnorm_prec <- function(nr, cp) as.numeric(solve(cp, rnorm(nr)))

  spatial_eff <- if (tau_true == 0) {
    rep(0, q)
  } else {
    u_s <- as.numeric(scale(rnorm_prec(q, Cs_q)))
    v_i <- rnorm(q)
    tau_true * (sqrt(phi_true)*u_s + sqrt(1-phi_true)*v_i)
  }

  regions_df <- data.frame(region_id=1:q, spatial_eff=spatial_eff)

  df <- data.frame(
    obs_id    = 1:N,
    region_id = rep(1:q, each=obs_per_region)
  ) %>%
    left_join(regions_df, by="region_id") %>%
    mutate(
      x1 = rnorm(N, 0, 1),
      x2 = rbinom(N, 1, 0.5),
      x3 = runif(N, 0, 1),
      x4 = rnorm(N, 0, 1)
    )

  X <- model.matrix(~ 1 + x1 + x2 + x3 + x4, data=df)
  stopifnot(all(colnames(X) == names(BETA_TRUE_NEUTRAL)))

  Z        <- model.matrix(~ 1 + x1 + x2, data=df)
  sigma2_i <- exp(as.numeric(Z %*% GAMMA_TRUE_HETERO))
  sigma2_i <- pmin(pmax(sigma2_i, 0.10), 10.0)

  mu_true <- plogis(as.numeric(X %*% BETA_TRUE_NEUTRAL) + df$spatial_eff)
  y_raw   <- rsimplex_true(N, mu_true, sigma2_i)
  df$y    <- pmin(pmax(y_raw, 1e-6), 1-1e-6)

  list(df=df, X=X, Z=Z, Q_adj=Q_adj,
       beta_true=BETA_TRUE_NEUTRAL,
       gamma_true=GAMMA_TRUE_HETERO,
       mu_true=mu_true, sigma2_true=sigma2_i,
       spatial_eff=spatial_eff, N=N, q=q)
}

run_neutral_iteration <- function(rep_id, dgp_scenario, sample_label,
                                  spatial_label, tau_true, phi_true,
                                  q, obs_per_region, phi_prec=20) {

  set.seed(rep_id * 1000 + dgp_scenario + 18000)

  dgp_name <- "Simplex_Hetero"
  cat(sprintf("  Rep %03d | DGP: %-16s | Sample: %-6s | Spatial: %s\n",
              rep_id, dgp_name, sample_label, spatial_label))

  dat <- tryCatch(
    make_neutral_dataset(q, obs_per_region, tau_true, phi_true,
                         dgp_scenario=1, phi_prec=phi_prec),
    error=function(e) { cat("  Data gen error:", conditionMessage(e), "\n"); NULL })
  if (is.null(dat)) return(NULL)

  df           <- dat$df
  X            <- dat$X; Z <- dat$Z; Q_adj <- dat$Q_adj
  beta_true    <- dat$beta_true
  gamma_true   <- dat$gamma_true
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

  fit_spatial <- function(mod, model_name) {
    tictoc::tic(quiet=TRUE)
    fit <- tryCatch(
      mod$sample(data=stan_data, chains=CHAINS, parallel_chains=CHAINS,
                 iter_warmup=WARMUP, iter_sampling=ITER,
                 adapt_delta=0.97, max_treedepth=15,
                 refresh=0, show_messages=FALSE),
      error=function(e) {
        cat(sprintf("    [%s] Stan error: %s\n", model_name, conditionMessage(e)))
        NULL })
    t_info <- tictoc::toc(quiet=TRUE)
    elapsed <- t_info$toc - t_info$tic
    if (is.null(fit)) return(NULL)

    bsumm     <- fit$summary("beta", mean,
                              ~quantile(.x, probs=c(0.05,0.25,0.75,0.95)))
    bias_beta <- bsumm$mean - beta_true
    cov90_b   <- as.integer(beta_true >= bsumm$`5%` & beta_true <= bsumm$`95%`)
    cov50_b   <- as.integer(beta_true >= bsumm$`25%` & beta_true <= bsumm$`75%`)

    gsumm      <- fit$summary("gamma", mean,
                               ~quantile(.x, probs=c(0.05,0.25,0.75,0.95)))
    bias_gamma <- gsumm$mean - gamma_true
    cov90_g    <- as.integer(gamma_true >= gsumm$`5%` & gamma_true <= gsumm$`95%`)

    sp_mean <- fit$summary("spatial_effect")$mean
    sp_cor  <- if (tau_true > 0) cor(spatial_true, sp_mean) else NA_real_
    tau_est <- fit$summary("tau")$mean
    phi_est <- fit$summary("phi")$mean

    loo_val <- tryCatch(
      fit$loo()$estimates["elpd_loo","Estimate"], error=function(e) NA_real_)
    y_pred_mean  <- fit$summary("y_pred")$mean
    mspr         <- mean((y_pred_mean - df$y[test_idx])^2)
    y_pred_draws <- fit$draws("y_pred", format="matrix")
    crps_val     <- tryCatch(
      mean(scoringRules::crps_sample(df$y[test_idx], t(y_pred_draws))),
      error=function(e) NA_real_)

    dsumm    <- fit$summary()
    pct_rhat <- mean(dsumm$rhat > 1.05,    na.rm=TRUE)*100
    pct_ess  <- mean(dsumm$ess_bulk < 400, na.rm=TRUE)*100

    beta_rows <- data.frame(
      Model=model_name, DGP=dgp_name, Param_Type="Beta",
      Sample=sample_label, Spatial_Cfg=spatial_label,
      tau_true=tau_true, Rep=rep_id,
      Coef=names(beta_true), True_Value=as.numeric(beta_true),
      Post_Mean=bsumm$mean, Bias=as.numeric(bias_beta),
      CI90_Lo=bsumm$`5%`, CI90_Hi=bsumm$`95%`,
      Cover90=cov90_b, Cover50=cov50_b)

    gamma_rows <- data.frame(
      Model=model_name, DGP=dgp_name, Param_Type="Gamma",
      Sample=sample_label, Spatial_Cfg=spatial_label,
      tau_true=tau_true, Rep=rep_id,
      Coef=names(gamma_true), True_Value=as.numeric(gamma_true),
      Post_Mean=gsumm$mean, Bias=as.numeric(bias_gamma),
      CI90_Lo=gsumm$`5%`, CI90_Hi=gsumm$`95%`,
      Cover90=cov90_g, Cover50=NA_integer_)

    coef_rows <- dplyr::bind_rows(beta_rows, gamma_rows)

    scalar_row <- data.frame(
      Model=model_name, DGP=dgp_name, Sample=sample_label,
      Spatial_Cfg=spatial_label, tau_true=tau_true, Rep=rep_id,
      RMSE_Beta  = sqrt(mean(bias_beta^2)),
      RMSE_Gamma = sqrt(mean(bias_gamma^2)),
      Avg_Cover90_Beta  = mean(cov90_b),
      Avg_Cover90_Gamma = mean(cov90_g),
      Avg_Cover50=mean(cov50_b),
      ELPD=loo_val, MSPR=mspr, CRPS=crps_val,
      Spatial_Cor=sp_cor, Tau_Est=tau_est, Phi_Est=phi_est,
      Tau_Bias=tau_est-tau_true, Phi_Bias=phi_est-phi_true,
      Pct_Rhat_Bad=pct_rhat, Pct_ESS_Bad=pct_ess,
      Wall_Sec=as.numeric(elapsed))

    list(coef=coef_rows, scalar=scalar_row)
  }

  fit_ns <- function(df, train_idx, test_idx) {
    tictoc::tic(quiet=TRUE)
    train_df_global <<- df[train_idx, ]
    test_df_global  <<- df[test_idx,  ]
    fit_g <- tryCatch(
      gamlss::gamlss(
        formula       = y ~ x1 + x2 + x3 + x4,
        sigma.formula = ~ x1 + x2,
        family  = gamlss.dist::SIMPLEX(mu.link="logit", sigma.link="log"),
        data    = train_df_global,
        control = gamlss::gamlss.control(trace=FALSE, n.cyc=100)),
      error=function(e) {
        cat("    gamlss error:", conditionMessage(e), "\n"); NULL })
    t_info  <- tictoc::toc(quiet=TRUE)
    elapsed <- t_info$toc - t_info$tic
    if (is.null(fit_g)) {
      suppressWarnings(rm(train_df_global, test_df_global, envir=.GlobalEnv))
      return(NULL)
    }

    coef_mu  <- coef(fit_g, what="mu")
    coef_sig <- coef(fit_g, what="sigma")

    bv <- setNames(rep(NA_real_, length(beta_true)), names(beta_true))
    mt <- intersect(names(coef_mu), names(beta_true))
    bv[mt] <- coef_mu[mt]
    bias_b <- bv - beta_true

    gamma_names <- c("(Intercept)","x1","x2")
    gv <- setNames(rep(NA_real_, length(gamma_true)), gamma_names)
    mg <- intersect(names(coef_sig), gamma_names)
    gv[mg] <- coef_sig[mg]
    bias_g <- gv - gamma_true

    se_b <- tryCatch(sqrt(diag(vcov(fit_g))[seq_along(beta_true)]),
                     error=function(e) NULL)
    lo90 <- if (!is.null(se_b) && length(se_b)==length(bv))
              bv - 1.645*se_b else rep(NA_real_, length(beta_true))
    hi90 <- if (!is.null(se_b) && length(se_b)==length(bv))
              bv + 1.645*se_b else rep(NA_real_, length(beta_true))
    cov90_b <- as.integer(beta_true >= lo90 & beta_true <= hi90)

    mu_pred <- tryCatch(
      predict(fit_g, newdata=test_df_global, type="response", what="mu"),
      error=function(e) rep(NA_real_, length(test_idx)))
    mspr_ns <- if (all(is.na(mu_pred))) NA_real_ else
               mean((mu_pred - test_df_global$y)^2, na.rm=TRUE)

    suppressWarnings(rm(train_df_global, test_df_global, envir=.GlobalEnv))

    beta_rows <- data.frame(
      Model="NonSpatial_Simplex", DGP=dgp_name, Param_Type="Beta",
      Sample=sample_label, Spatial_Cfg=spatial_label,
      tau_true=tau_true, Rep=rep_id,
      Coef=names(beta_true), True_Value=as.numeric(beta_true),
      Post_Mean=as.numeric(bv), Bias=as.numeric(bias_b),
      CI90_Lo=lo90, CI90_Hi=hi90, Cover90=cov90_b, Cover50=NA_integer_)

    gamma_rows <- data.frame(
      Model="NonSpatial_Simplex", DGP=dgp_name, Param_Type="Gamma",
      Sample=sample_label, Spatial_Cfg=spatial_label,
      tau_true=tau_true, Rep=rep_id,
      Coef=gamma_names, True_Value=as.numeric(gamma_true),
      Post_Mean=as.numeric(gv), Bias=as.numeric(bias_g),
      CI90_Lo=NA_real_, CI90_Hi=NA_real_,
      Cover90=NA_integer_, Cover50=NA_integer_)

    coef_rows <- dplyr::bind_rows(beta_rows, gamma_rows)

    scalar_row <- data.frame(
      Model="NonSpatial_Simplex", DGP=dgp_name, Sample=sample_label,
      Spatial_Cfg=spatial_label, tau_true=tau_true, Rep=rep_id,
      RMSE_Beta=sqrt(mean(bias_b^2, na.rm=TRUE)),
      RMSE_Gamma=sqrt(mean(bias_g^2, na.rm=TRUE)),
      Avg_Cover90_Beta=mean(cov90_b, na.rm=TRUE),
      Avg_Cover90_Gamma=NA_real_,
      Avg_Cover50=NA_real_, ELPD=NA_real_, MSPR=mspr_ns, CRPS=NA_real_,
      Spatial_Cor=NA_real_, Tau_Est=NA_real_, Phi_Est=NA_real_,
      Tau_Bias=NA_real_, Phi_Bias=NA_real_,
      Pct_Rhat_Bad=NA_real_, Pct_ESS_Bad=NA_real_,
      Wall_Sec=as.numeric(elapsed))

    list(coef=coef_rows, scalar=scalar_row)
  }

  r1 <- fit_spatial(mod_sp_simplex, "Spatial_Simplex")
  r2 <- fit_spatial(mod_sp_beta,    "Spatial_Beta")
  r3 <- fit_ns(df, train_idx, test_idx)

  results <- Filter(Negate(is.null), list(r1, r2, r3))
  if (length(results)==0) return(NULL)

  spatial_out <- data.frame(
    DGP=dgp_name, Sample=sample_label, Spatial_Cfg=spatial_label,
    Rep=rep_id, Region=1:q, True_Eff=spatial_true)

  list(
    coef    = dplyr::bind_rows(lapply(results, `[[`, "coef")),
    scalar  = dplyr::bind_rows(lapply(results, `[[`, "scalar")),
    spatial = spatial_out
  )
}
