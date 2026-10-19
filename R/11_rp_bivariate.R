# ======================================================================
# 11_rp_bivariate.R - SENSITIVITY OF RHO TO THE WITHIN-PAIR SAMPLING
#                     CORRELATION (metafor, REML)
#
# Manuscript sections served:
#   Methods > Bivariate model (sensitivity analysis over r_w)
#   Results > Bivariate model (robustness of rho to r_w)
#     (numbers to be filled in after the run)
#
# Requires: df_rp (10_rp_metaregression.R); R_WITHIN_SENS, PATHS,
#           save_model (00_setup.R)
# Produces: fits_rw, rho_sensitivity, ci_rw0
#
# PURPOSE
#   12_rp_bivariate_brms.R estimates rho, the observation-level
#   correlation of true gamma_ij and true z(Rp), assuming the sampling
#   errors of the two are uncorrelated (r_w = 0). Both are estimated on
#   the same individuals, so this assumption may not hold. brms cannot
#   vary it; metafor can, because the sampling covariance enters through
#   the known matrix V. This script refits the same model over a range
#   of r_w and reports how rho changes.
#
# MODEL (long format: two rows per trait pair, outcome = gamma or zRp)
#   y_kpj = mu_j + s_kj + o_kpj + e_kpj
#   ~ 0 + outcome              outcome-specific grand mean
#   ~ outcome | study_id, DIAG study intercept per outcome, own variance,
#                              no correlation (clustering only)
#   ~ outcome | pair_id,  UN   pair effect per outcome, own variance,
#                              correlation phi = rho
#   e_kpj                      sampling error with covariance V
#
#   metafor calls the correlation of the second random term "phi"; it is
#   the same quantity as rho in script 12.
#
# DIFFERENCES FROM SCRIPT 12
#   - No group_id level: rma.mv allows at most two "~ inner | outer"
#     terms. Group-level SDs in script 12 are close to zero, so dropping
#     this level has little effect.
#   - REML instead of Bayesian estimation.
#   At r_w = 0 the two scripts should give a similar rho; that serves as
#   a cross-check.
#
# CHANGES FROM THE EARLIER VERSION OF THIS SCRIPT
#   - Study level was "~ outcome | study_id, UN", estimating rho_B as a
#     between-study correlation. Replaced by DIAG (see 12 for why the
#     study level is not the right level for this question).
#   - Pair level was "~ 1 | pair_id", which gave the gamma row and the
#     zRp row of a pair one shared random effect. That fixed the
#     pair-level correlation at +1 with equal variances for both
#     outcomes. Replaced by "~ outcome | pair_id, UN", which estimates
#     the two variances and the correlation.
#
# V
#   One 2x2 block per trait pair. Diagonal: sampling variances of
#   gamma_hat_ij (Gamma.ij.se^2) and z(Rp_hat) (1/(n-3)). Off-diagonal:
#   r_w * sqrt(Var(gamma) * Var(z)). A higher r_w attributes more of
#   the observed covariance to sampling error, leaving less for rho.
# ======================================================================


# -- 1. Data -----------------------------------------------------------

dat          <- df_rp
dat$gamma_vi <- dat$Gamma.ij.se^2
dat$zRp      <- dat$Rp_z
dat$zRp_var  <- dat$Vz

cat("\n---- 11_rp_bivariate ----\n")
cat("Trait pairs:", nrow(dat), "\n")
cat("Studies    :", dplyr::n_distinct(dat$ID), "\n")


# -- 2. Long format: two rows per trait pair ---------------------------

long <- dat %>%
  dplyr::mutate(row_k = dplyr::row_number()) %>%
  dplyr::transmute(
    row_k,
    study_id = as.character(ID),
    pair_id  = as.character(row_k),         # one level per trait pair
    gamma_yi = Gamma.ij, gamma_vi = gamma_vi,
    zRp_yi   = zRp,      zRp_vi   = zRp_var) %>%
  tidyr::pivot_longer(c(gamma_yi, gamma_vi, zRp_yi, zRp_vi),
                      names_to = c("outcome", ".value"),
                      names_sep = "_") %>%
  dplyr::arrange(row_k, outcome) %>%
  dplyr::mutate(outcome = factor(outcome, levels = c("gamma", "zRp")))


# -- 3. Bivariate sampling-variance matrix -----------------------------
# Rows alternate gamma, zRp within each pair, matching the long format.

build_V_biv <- function(v_g, v_z, r_within) {
  k <- length(v_g)
  g_idx   <- seq(1, 2 * k, by = 2)
  zRp_idx <- seq(2, 2 * k, by = 2)
  V <- matrix(0, 2 * k, 2 * k)
  V[cbind(g_idx,   g_idx)]   <- v_g
  V[cbind(zRp_idx, zRp_idx)] <- v_z
  cov_gz <- r_within * sqrt(v_g * v_z)
  V[cbind(g_idx,   zRp_idx)] <- cov_gz
  V[cbind(zRp_idx, g_idx)]   <- cov_gz
  V
}

v_g <- dat$gamma_vi
v_z <- dat$zRp_var


# -- 4. Fit over r_w ---------------------------------------------------
# r_w = 0 is always included, as the cross-check against script 12.

rw_grid <- sort(unique(c(0, R_WITHIN_SENS)))

fit_one <- function(rw) {
  V <- build_V_biv(v_g, v_z, rw)
  stopifnot(isSymmetric(V), !anyNA(V), nrow(V) == nrow(long))
  tryCatch(
    metafor::rma.mv(
      yi      = yi,
      V       = V,
      mods    = ~ 0 + outcome,
      random  = list(~ outcome | study_id, ~ outcome | pair_id),
      struct  = c("DIAG", "UN"),
      data    = long,
      method  = "REML",
      sparse  = TRUE,
      control = list(optimizer = "nlminb", rel.tol = 1e-8)),
    error = function(e) {
      cat("Fit failed at r_w =", rw, ":", conditionMessage(e), "\n"); NULL })
}

fits_rw <- lapply(rw_grid, fit_one)
names(fits_rw) <- paste0("rw_", rw_grid)


# -- 5. Sensitivity table ----------------------------------------------
# rho (phi in metafor) plus the pair-level SDs. If a pair-level SD hits
# zero at high r_w, the model attributes all covariation to sampling
# error and rho is no longer interpretable at that r_w.

rho_sensitivity <- do.call(rbind, lapply(seq_along(rw_grid), function(i) {
  f <- fits_rw[[i]]
  data.frame(
    r_within      = rw_grid[i],
    rho           = if (is.null(f)) NA_real_ else round(f$phi, 3),
    sd_pair_gamma = if (is.null(f)) NA_real_ else round(sqrt(f$gamma2[1]), 3),
    sd_pair_zRp   = if (is.null(f)) NA_real_ else round(sqrt(f$gamma2[2]), 3),
    sd_study_gamma = if (is.null(f)) NA_real_ else round(sqrt(f$tau2[1]), 3),
    sd_study_zRp   = if (is.null(f)) NA_real_ else round(sqrt(f$tau2[2]), 3)
  )
}))

cat("\n========== Sensitivity of rho to r_w ==========\n")
print(rho_sensitivity, row.names = FALSE)


# -- 6. Cross-check at r_w = 0 -----------------------------------------
# Full summary and a profile-likelihood interval for rho, to compare
# with the Bayesian estimate in script 12.

fit_rw0 <- fits_rw[["rw_0"]]
ci_rw0  <- NULL
if (!is.null(fit_rw0)) {
  cat("\n---- Model at r_w = 0 ----\n")
  print(summary(fit_rw0))
  ci_rw0 <- tryCatch(stats::confint(fit_rw0, phi = 1),
                     error = function(e) {
                       cat("confint failed:", conditionMessage(e), "\n"); NULL })
  cat("\nProfile-likelihood 95% CI for rho at r_w = 0:\n")
  print(ci_rw0)
}


# -- 7. Save -----------------------------------------------------------

utils::write.csv(rho_sensitivity,
                 file.path(PATHS$tables, "rho_obs_sensitivity_rw.csv"),
                 row.names = FALSE)

save_model(list(fits = fits_rw, sensitivity = rho_sensitivity,
                ci_rw0 = ci_rw0),
           "11_rp_bivariate")