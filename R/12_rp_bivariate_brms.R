# ======================================================================
# 12_rp_bivariate_brms.R - BAYESIAN BIVARIATE MODEL OF GAMMA_IJ AND RP
#
# Manuscript sections served:
#   Methods > Bivariate model of phenotypic correlations and
#             correlational selection gradients
#   Results > Bivariate model
#     rho = 0.15, 95% CrI [0.03, 0.27], P(rho > 0) = 0.99
#     (run of 2026-10-19; update if the data change)
#
# Requires: df_rp (10_rp_metaregression.R); SEED, PATHS, save_model
#           (00_setup.R)
# Produces: fit_obs, rho_post, rho_summary
#
# QUESTION
#   Do trait pairs under stronger correlational selection (gamma_ij)
#   show stronger phenotypic correlations (Rp)? This is a question about
#   trait pairs, so the correlation is estimated at the observation
#   (trait-pair) level. Study and group enter only as random intercepts
#   that absorb clustering; they carry no correlation.
#
# MODEL (per outcome j = gamma, zRp; observation i in group g, study k)
#   y_ij = mu_j + s_kj + g_gj + o_ij + e_ij
#   s_kj ~ N(0, sd_study_j^2)       study intercept, per outcome
#   g_gj ~ N(0, sd_group_j^2)       group intercept, per outcome
#   (o_i,gamma, o_i,zRp) ~ N(0, [sd_g^2, rho sd_g sd_z;
#                                rho sd_g sd_z, sd_z^2])
#   e_ij ~ N(0, se_ij^2)            known sampling error
#
#   rho is the correlation of the true gamma_ij and true z(Rp) across
#   trait pairs, after removing study and group effects.
#
# ASSUMPTION
#   The sampling errors of gamma_ij and z(Rp) are assumed uncorrelated
#   (r_w = 0). Both are estimated on the same individuals, so some
#   sampling covariance is likely; if positive, part of rho reflects it.
#   brms cannot vary this, so 11_rp_bivariate.R repeats the model in
#   metafor over a range of r_w.
#
# RUNTIME
#   About 50 minutes on four cores (2 x n latent observation effects).
#   Set RUN_BRMS to FALSE to skip.
# ======================================================================

RUN_BRMS <- TRUE

if (!RUN_BRMS) {
  cat("\nRUN_BRMS is FALSE: skipping the Bayesian bivariate fit.\n")
} else {
  
  
  # -- 1. Data: one row per trait pair -----------------------------------
  
  dat_obs <- df_rp %>%
    dplyr::transmute(
      study_id = factor(ID),
      group_id = factor(group_id),
      obs_id   = factor(dplyr::row_number()),   # one level per trait pair
      yi_gamma = Gamma.ij,
      gamma_se = Gamma.ij.se,                   # reported sampling SE of gamma_ij
      yi_zRp   = Rp_z,                          # atanh(Rp)
      zRp_se   = sqrt(Vz)                       # sqrt(1/(n-3)), the Fisher-z SE
    )
  
  cat("\n---- 12_rp_bivariate_brms ----\n")
  cat("Trait pairs:", nrow(dat_obs), "\n")
  cat("Studies    :", nlevels(droplevels(dat_obs$study_id)), "\n")
  cat("Groups     :", nlevels(droplevels(dat_obs$group_id)), "\n")
  
  
  # -- 2. Model ----------------------------------------------------------
  
  bf_gamma <- brms::bf(
    yi_gamma | se(gamma_se) ~ 1 +
      (1 | study_id) + (1 | group_id) + (1 | q | obs_id))
  
  bf_zRp <- brms::bf(
    yi_zRp | se(zRp_se) ~ 1 +
      (1 | study_id) + (1 | group_id) + (1 | q | obs_id))
  
  # Weakly informative priors. lkj(2) shrinks rho mildly towards zero,
  # which is conservative for the quantity of interest.
  priors <- c(
    brms::prior(normal(0, 1),       class = "Intercept", resp = "yigamma"),
    brms::prior(normal(0, 1),       class = "Intercept", resp = "yizRp"),
    brms::prior(student_t(3, 0, 1), class = "sd",        resp = "yigamma"),
    brms::prior(student_t(3, 0, 1), class = "sd",        resp = "yizRp"),
    brms::prior(lkj(2),             class = "cor")
  )
  
  fit_obs <- brms::brm(
    formula = bf_gamma + bf_zRp + brms::set_rescor(FALSE),
    data    = dat_obs,
    prior   = priors,
    chains  = 4, cores = 4,
    iter    = 4000, warmup = 1000,
    control = list(adapt_delta = 0.99, max_treedepth = 12),
    seed    = SEED
  )
  
  cat("\n========== BAYESIAN BIVARIATE MODEL (observation level) ==========\n")
  print(summary(fit_obs))
  # Note: summary() lists sigma_yigamma and sigma_yizRp as 0 with NA
  # diagnostics. That is expected: sigma is fixed at 0 because the
  # obs_id level takes over the residual variance.
  
  
  # -- 3. Convergence diagnostics ----------------------------------------
  # Rhat should be at or below 1.01, bulk ESS comfortably above 400,
  # and there should be no divergent transitions.
  
  post_summary <- posterior::summarise_draws(
    posterior::as_draws_df(fit_obs),
    "mean", "sd", "rhat", "ess_bulk", "ess_tail")
  bad <- post_summary[!is.na(post_summary$rhat) & post_summary$rhat > 1.01, ]
  if (nrow(bad) > 0) {
    cat("\nWARNING: parameters with Rhat > 1.01:\n"); print(bad)
  } else {
    cat("\nAll Rhat <= 1.01.\n")
  }
  
  np <- brms::nuts_params(fit_obs)
  n_div <- sum(np$Value[np$Parameter == "divergent__"])
  cat("Divergent transitions:", n_div, "\n")
  
  
  # -- 4. rho from the posterior -----------------------------------------
  
  post <- posterior::as_draws_df(fit_obs)
  
  cor_pars <- grep("^cor_obs_id", names(post), value = TRUE)
  cat("\nObservation-level correlation parameter found:\n"); print(cor_pars)
  stopifnot(length(cor_pars) == 1)
  
  rho_post <- post[[cor_pars]]
  
  rho_summary <- data.frame(
    parameter = "rho (observation level)",
    median    = round(stats::median(rho_post), 3),
    crI_lower = round(stats::quantile(rho_post, 0.025), 3),
    crI_upper = round(stats::quantile(rho_post, 0.975), 3),
    p_gt_zero = round(mean(rho_post > 0), 3),
    row.names = NULL
  )
  
  cat("\n========== rho (REPORTED) ==========\n")
  print(rho_summary, row.names = FALSE)
  
  
  # -- 5. Variance components --------------------------------------------
  # Study- and group-level SDs close to zero for gamma_ij confirm that
  # signed gradients carry no between-study signal.
  
  sd_pars <- grep("^sd_", names(post), value = TRUE)
  sd_summary <- data.frame(
    parameter = sd_pars,
    median    = round(sapply(sd_pars, function(p) stats::median(post[[p]])), 3),
    crI_lower = round(sapply(sd_pars, function(p) stats::quantile(post[[p]], 0.025)), 3),
    crI_upper = round(sapply(sd_pars, function(p) stats::quantile(post[[p]], 0.975)), 3),
    row.names = NULL
  )
  cat("\n---- Variance components (SD) ----\n")
  print(sd_summary, row.names = FALSE)
  
  
  # -- 6. Save -----------------------------------------------------------
  
  utils::write.csv(rho_summary,
                   file.path(PATHS$tables, "rho_obs_bayesian.csv"),
                   row.names = FALSE)
  
  save_model(fit_obs, "12_fit_bivariate_brms_obs")
  save_model(list(rho_post = rho_post, rho_summary = rho_summary,
                  sd_summary = sd_summary),
             "12_rho_obs_posterior")
  
}  # end RUN_BRMS