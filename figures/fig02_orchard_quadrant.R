# ======================================================================
# fig02_orchard_quadrant.R - FIGURE 2
#
# (a) Orchard plot of the signed correlational gradients gamma_ij,
#     grouped by type of selection. Each point is an effect size scaled
#     by its precision (the inverse of its sampling standard error); the
#     large point and thick bar give the meta-analytic mean and its 95%
#     confidence interval, the thin bar the 95% prediction interval, and
#     k the number of effect sizes per group.
# (b) gamma_ij against the phenotypic correlation Rp across trait pairs,
#     with the meta-analytic regression estimated on the Fisher-z scale
#     and back-transformed, its 95% confidence band, and the percentage
#     of trait pairs in each quadrant.
#
# Requires: model_red3_signed, combined_df (R/08_bias_correction.R)
#           rma_rp_z, dB, dQ           (R/10_rp_metaregression.R)
# Produces: output/figures/fig02_orchard_quadrant.png
#           output/figures/fig02a_orchard.png
#           output/figures/fig02b_quadrant.png
# ======================================================================

if (!load_optional(pkgs_plot))
  stop("fig02 needs ggplot2, patchwork, cowplot, ggbeeswarm and orchaRd.")

for (o in c("model_red3_signed", "combined_df", "rma_rp_z", "dB", "dQ"))
  if (!exists(o)) stop("Missing object '", o,
                       "'. Run R/08_bias_correction.R and R/10_rp_metaregression.R first.")


# -- Colours: yellow (natural selection) and red (sexual selection) ----
# Mapped explicitly onto the levels in the data, so the figure always
# shows the same two colours as Figs. S3 and S4.
col_nat <- "#F0B429"   # yellow
col_sex <- "#B5172B"   # red

sel_all <- sort(unique(c(as.character(combined_df$Type.of.selection),
                         as.character(dB$Type.of.selection))))
sel_all <- sel_all[!is.na(sel_all)]
pal_sel <- grDevices::colorRampPalette(c(col_nat, col_sex),
                                       space = "Lab")(length(sel_all))
names(pal_sel) <- sel_all


# ======================================================================
# PANEL A - ORCHARD PLOT
# ======================================================================

# One intercept-only model per type of selection, fitted fresh on the
# signed gamma_ij. Each group gets its own variance components, so the
# prediction interval reflects the heterogeneity within that group.
sel_levels <- sort(unique(as.character(
  combined_df$Type.of.selection[!is.na(combined_df$Type.of.selection)])))

orchard_fits <- lapply(sel_levels, function(s) {
  d_sel <- combined_df[which(combined_df$Type.of.selection == s), ]
  metafor::rma.mv(
    yi     = yi,
    V      = vi,
    random = RE3,
    data   = d_sel,
    method = "REML"
  )
})
names(orchard_fits) <- sel_levels

pooled_fit <- do.call(rbind, lapply(sel_levels, function(s) {
  p <- predict(orchard_fits[[s]])
  data.frame(name     = s,
             estimate = as.numeric(p$pred),
             lowerCL  = as.numeric(p$ci.lb),
             upperCL  = as.numeric(p$ci.ub),
             lowerPR  = as.numeric(p$pi.lb),
             upperPR  = as.numeric(p$pi.ub),
             k_fit    = orchard_fits[[s]]$k,
             stringsAsFactors = FALSE)
}))

# k and N per level, for the "k = 123 (45)" annotation
k_tbl <- combined_df %>%
  dplyr::filter(!is.na(Type.of.selection)) %>%
  dplyr::group_by(name = Type.of.selection) %>%
  dplyr::summarise(k = dplyr::n(),
                   N = dplyr::n_distinct(study_id), .groups = "drop") %>%
  dplyr::mutate(name = as.character(name))

pooled <- dplyr::left_join(pooled_fit, k_tbl, by = "name")

# The annotation must count the same rows the models were fitted on
stopifnot(all(pooled$k == pooled$k_fit))

print(pooled)

# Cap the plotted precision at its 95th percentile so a handful of very
# precise estimates do not swamp the point sizes
prec_cap <- stats::quantile(1 / sqrt(combined_df$vi), 0.95, na.rm = TRUE)

plot_dat <- combined_df %>%
  dplyr::filter(Type.of.selection %in% pooled$name) %>%
  dplyr::transmute(name      = Type.of.selection,
                   y         = yi,
                   precision = pmin(1 / sqrt(vi), prec_cap)) %>%
  dplyr::filter(abs(y) <= 1)

ymax <- max(plot_dat$y, na.rm = TRUE)

pA_core <- ggplot2::ggplot(plot_dat, ggplot2::aes(x = name, y = y)) +
  ggplot2::geom_hline(yintercept = 0, linetype = "dotted",
                      colour = "grey40", linewidth = 0.6) +
  ggbeeswarm::geom_quasirandom(
    ggplot2::aes(fill = name, size = precision), shape = 21,
    colour = "white", stroke = 0.2, width = 0.35, alpha = 0.6,
    orientation = "x") +
  ggplot2::geom_errorbar(
    data = pooled, ggplot2::aes(x = name, ymin = lowerCL, ymax = upperCL),
    inherit.aes = FALSE, width = 0, colour = "black", linewidth = 1.4) +
  ggplot2::geom_point(
    data = pooled, ggplot2::aes(x = name, y = estimate),
    inherit.aes = FALSE, size = 4, colour = "black") +
  ggplot2::geom_text(
    data = pooled,
    ggplot2::aes(x = name, y = ymax,
                 label = sprintf("italic(k)~'='~%d~'('*%d*')'", k, N)),
    parse = TRUE, vjust = -2.2, inherit.aes = FALSE, size = 3.2) +
  ggplot2::geom_text(
    data = pooled,
    ggplot2::aes(x = name, y = ymax,
                 label = sprintf("Mean %.2f, 95%% CI %.2f to %.2f",
                                 estimate, lowerCL, upperCL)),
    vjust = -0.6, inherit.aes = FALSE, size = 3.2) +
  ggplot2::scale_fill_manual(values = pal_sel, name = "Type of selection") +
  ggplot2::scale_size_continuous(name = "Precision (1/s.e.m.)",
                                 range = c(1.5, 7), breaks = c(5, 15, 30, 60)) +
  ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.20))) +
  ggplot2::labs(x = "Type of selection", y = expression(gamma[ij])) +
  ggplot2::theme_classic(base_size = 11) +
  ggplot2::theme(axis.title.x = ggplot2::element_text(face = "bold"),
                 axis.ticks.x = ggplot2::element_blank())

size_guide <- ggplot2::guide_legend(
  override.aes = list(shape = 21, fill = "grey50", colour = "grey30", alpha = 1))

# Combined version: precision legend inside the panel, colour legend
# handled once at the bottom of the figure
pA_comb <- pA_core +
  ggplot2::guides(fill = "none", size = size_guide) +
  ggplot2::theme(
    legend.position        = "inside",
    legend.position.inside = c(0.92, 0.1),
    legend.title           = ggplot2::element_text(size = 8),
    legend.text            = ggplot2::element_text(size = 7),
    legend.key.size        = ggplot2::unit(0.35, "cm"),
    legend.background      = ggplot2::element_rect(
      fill = ggplot2::alpha("white", 0.6), colour = NA))

# Standalone version: both legends outside, on the right
pA_solo <- pA_core +
  ggplot2::guides(
    fill = ggplot2::guide_legend(order = 1, override.aes = list(
      size = 4, alpha = 1, colour = "white", stroke = 0.2)),
    size = ggplot2::guide_legend(order = 2, override.aes = list(
      shape = 21, fill = "grey50", colour = "grey30", alpha = 1))) +
  ggplot2::theme(legend.position = "right",
                 legend.title    = ggplot2::element_text(size = 9),
                 legend.text     = ggplot2::element_text(size = 8),
                 legend.key.size = ggplot2::unit(0.5, "cm"))


# ======================================================================
# PANEL B - QUADRANT PLOT
# ======================================================================

# Quadrant percentages, computed on exactly the rows plotted
quad_df <- data.frame(
  x  = c(0.9, -0.9, 0.9, -0.9),
  y  = c(0.9,  0.9, -0.9, -0.9),
  hj = c(1, 0, 1, 0),
  vj = c(1, 1, 0, 0),
  pct = c(mean(dQ$Gamma.ij > 0 & dQ$Rp > 0),
          mean(dQ$Gamma.ij < 0 & dQ$Rp > 0),
          mean(dQ$Gamma.ij > 0 & dQ$Rp < 0),
          mean(dQ$Gamma.ij < 0 & dQ$Rp < 0)) * 100
)
quad_df$label <- sprintf("%.1f%%", quad_df$pct)

# Slope and star taken straight from the model
b_slope   <- as.numeric(stats::coef(rma_rp_z)["Gamma.ij"])
p_slope   <- rma_rp_z$pval[2]
slope_lab <- sprintf("slope = %.2f%s", b_slope, p_stars(p_slope))

# Fitted line and band across the full panel, z back-transformed to Rp.

xgrid    <- seq(-1, 1, length.out = 200)
X_fit    <- rma_rp_z$X
mod_cols <- setdiff(colnames(X_fit), "intrcpt")
newX     <- matrix(rep(colMeans(X_fit[, mod_cols, drop = FALSE]),
                       each = length(xgrid)),
                   nrow = length(xgrid), dimnames = list(NULL, mod_cols))
newX[, "Gamma.ij"] <- xgrid
pz       <- predict(rma_rp_z, newmods = newX,
                    transf = metafor::transf.ztor)
pred_df <- data.frame(Gamma.ij = xgrid, Rp = pz$pred,
                      lower = pz$ci.lb, upper = pz$ci.ub)

lab_pt <- pred_df[nrow(pred_df), ]
lab_pt$Gamma.ij <- 0.98

pB <- ggplot2::ggplot(dB, ggplot2::aes(x = Gamma.ij, y = Rp,
                                       colour = Type.of.selection)) +
  ggplot2::geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.8) +
  ggplot2::geom_vline(xintercept = 0, colour = "grey50", linewidth = 0.8) +
  ggplot2::geom_ribbon(
    data = pred_df, ggplot2::aes(x = Gamma.ij, ymin = lower, ymax = upper),
    inherit.aes = FALSE, fill = "grey50", alpha = 0.30) +
  ggplot2::geom_point(alpha = 0.6, size = 2) +
  ggplot2::geom_line(
    data = pred_df, ggplot2::aes(x = Gamma.ij, y = Rp),
    inherit.aes = FALSE, colour = "black", linewidth = 1) +
  ggplot2::geom_label(
    data = quad_df,
    ggplot2::aes(x = x, y = y, label = label, hjust = hj, vjust = vj),
    inherit.aes = FALSE, fill = "white", colour = "black",
    label.size = 0, alpha = 0.6, size = 5, fontface = "bold") +
  ggplot2::geom_text(
    data = lab_pt, ggplot2::aes(x = Gamma.ij, y = Rp, label = slope_lab),
    inherit.aes = FALSE, hjust = 1, vjust = -0.8, size = 2.6,
    colour = "black") +
  ggplot2::scale_colour_manual(values = pal_sel, name = "Type of selection") +
  ggplot2::coord_cartesian(xlim = c(-1, 1), ylim = c(-1, 1), expand = FALSE) +
  ggplot2::labs(x = expression(gamma[ij]), y = expression(R[p])) +
  ggplot2::theme_classic(base_size = 11) +
  ggplot2::theme(aspect.ratio = 1, legend.position = "bottom")


# ======================================================================
# ASSEMBLE AND SAVE
# ======================================================================

ggplot2::ggsave(file.path(PATHS$figures, "fig02a_orchard.png"), pA_solo,
                width = 7, height = 6, dpi = 600, bg = "white")
ggplot2::ggsave(file.path(PATHS$figures, "fig02b_quadrant.png"), pB,
                width = 7, height = 6, dpi = 600, bg = "white")

leg_col  <- cowplot::get_legend(pB)
pB_noleg <- pB + ggplot2::theme(legend.position = "none")

top_row <- cowplot::plot_grid(
  pA_comb, pB_noleg,
  labels = c("a", "b"), label_fontface = "bold", label_size = 13,
  rel_widths = c(1, 1.1))

fig2 <- cowplot::plot_grid(top_row, leg_col, ncol = 1,
                           rel_heights = c(1, 0.09))

ggplot2::ggsave(file.path(PATHS$figures, "fig02_orchard_quadrant.png"), fig2,
                width = 12, height = 6.5, dpi = 600, bg = "white")

cat("Figure 2 written to", PATHS$figures, "\n")
cat("Panel b slope:", round(b_slope, 4), " P =", signif(p_slope, 3), "\n")
cat("Concordant quadrants:", round(quad_df$pct[1] + quad_df$pct[4], 1), "%\n")