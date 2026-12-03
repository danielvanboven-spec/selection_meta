# ======================================================================
# fig03_krzanowski.R - FIGURE 3
#
# (a) Smallest Krzanowski principal angle against the angle between the
#     leading eigenvectors of gamma and P, coloured by subspace
#     dimension k. The dashed line is the identity; the grey region
#     above it is infeasible, because a subspace angle cannot exceed the
#     single-vector angle. Points at k = 1 fall on the identity, since a
#     one-dimensional subspace reduces the comparison to the leading
#     eigenvector. For k >= 2 the points drop below it, and the vertical
#     distance is the gain delta.
# (b) Smallest Krzanowski principal angle against the curvature along
#     the leading Krzanowski axis, with the meta-analytic fit, its 95%
#     confidence band, and the 45 degree line expected under random
#     orientation.
#
# Requires: all_angles (R/13_krzanowski_angles.R)
#           meta_df, angle_full (R/14_alignment_models.R)
#           pal (R/00_functions.R)
# Produces: output/figures/fig03_krzanowski.png and .pdf
#
# Derived from the old 08_e_angle_comparison_plot.R. The old
# 08_d_angle_comparison_plot.R drew an earlier two-panel version whose
# panel b was a histogram of the gain; that version does not appear in
# the manuscript and has been archived.
#
# NOTE ON THE CAPTION
#   The caption gives the mean gain across k >= 2 comparisons as 45.7
#   degrees. That number is printed at the bottom of this script from
#   the data actually plotted, so the caption can be checked on every
#   rerun. The gain is zero by construction at k = 1, which is why only
#   k >= 2 enters the mean.
# ======================================================================

if (!load_optional(pkgs_plot))
  stop("fig03 needs ggplot2, patchwork and cowplot.")

for (o in c("all_angles", "meta_df", "angle_full", "pal"))
  if (!exists(o)) stop("Missing object '", o,
                       "'. Source R/00_functions.R and run R/13_krzanowski_angles.R ",
                       "and R/14_alignment_models.R first.")


# -- Shared k labelling so both panels use one colour scale ------------

k_levels <- sort(unique(c(all_angles$Parameters, meta_df$Parameters)))
make_k_label <- function(x)
  factor(x, levels = k_levels, labels = paste0("k = ", k_levels))

# Colours for k: the yellow and red of the type-of-selection palette for
# k = 1 and k = 2, then two darker colours for the higher dimensions
k_cols <- c("#F0B429", "#B5172B", "#6B1E5C", "#1F1B2E")   # option 1, dark ramp
stopifnot(length(k_levels) <= length(k_cols))
pal_k <- stats::setNames(k_cols[seq_along(k_levels)],
                         paste0("k = ", k_levels))

base_theme <- ggplot2::theme_classic(base_size = 12) +
  ggplot2::theme(
    plot.title    = ggplot2::element_text(face = "bold", size = ggplot2::rel(1.0)),
    plot.subtitle = ggplot2::element_text(colour = "grey35", size = ggplot2::rel(0.85)),
    axis.title    = ggplot2::element_text(size = ggplot2::rel(0.95)),
    legend.title  = ggplot2::element_text(size = ggplot2::rel(0.85)),
    plot.margin   = ggplot2::margin(6, 10, 6, 6))


# ======================================================================
# PANEL A - SUBSPACE AGAINST SINGLE-VECTOR ALIGNMENT
# ======================================================================

plot_df_A <- all_angles %>%
  dplyr::filter(!is.na(Angle), !is.na(Angle_max)) %>%
  dplyr::mutate(delta = Angle_max - Angle, k_label = make_k_label(Parameters))

n_studies_A   <- dplyr::n_distinct(plot_df_A$StudyID)
n_obs_A       <- nrow(plot_df_A)
n_k1          <- sum(plot_df_A$Parameters == 1)
mean_delta_k2 <- mean(plot_df_A$delta[plot_df_A$Parameters >= 2], na.rm = TRUE)

pA <- ggplot2::ggplot(plot_df_A, ggplot2::aes(x = Angle_max, y = Angle)) +
  ggplot2::geom_polygon(
    data = data.frame(x = c(0, 0, 90), y = c(0, 90, 90)),
    ggplot2::aes(x = x, y = y), inherit.aes = FALSE, fill = "grey92") +
  ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                       colour = "grey45", linewidth = 0.5) +
  ggplot2::geom_segment(
    ggplot2::aes(xend = Angle_max, yend = Angle_max, colour = k_label),
    alpha = 0.20, linewidth = 0.4, show.legend = FALSE) +
  ggplot2::geom_point(ggplot2::aes(fill = k_label), shape = 21,
                      colour = "white", stroke = 0.25, size = 2.4, alpha = 0.9) +
  ggplot2::geom_point(ggplot2::aes(x = Angle_max, y = Angle_max),
                      shape = 21, fill = NA, colour = "grey55",
                      stroke = 0.4, size = 2.4, alpha = 0.7) +
  ggplot2::annotate("text", x = 4, y = 86, label = "infeasible region",
                    colour = "grey45", size = 3.2, fontface = "italic",
                    hjust = 0) +
  ggplot2::scale_x_continuous(limits = c(0, 90), breaks = seq(0, 90, 15),
                              expand = c(0, 0)) +
  ggplot2::scale_y_continuous(limits = c(0, 90), breaks = seq(0, 90, 15),
                              expand = c(0, 0)) +
  ggplot2::scale_fill_manual(values = pal_k, drop = FALSE,
                             name = "Subspace dimension") +
  ggplot2::scale_colour_manual(values = pal_k, drop = FALSE,
                               guide = "none") +
  ggplot2::coord_equal(clip = "off") +
  ggplot2::labs(
    x = "Angle between leading eigenvectors of \u03b3 and P (\u00b0)",
    y = "Smallest Krzanowski principal angle (\u00b0)") +
  base_theme


# ======================================================================
# PANEL B - ALIGNMENT AGAINST STRENGTH OF CORRELATIONAL SELECTION
# ======================================================================

plot_df_B <- meta_df %>%
  dplyr::filter(!is.na(Angle), !is.na(Eigenvalue_1)) %>%
  dplyr::mutate(k_label = make_k_label(Parameters))

n_studies_B <- dplyr::n_distinct(plot_df_B$StudyID)
n_obs_B     <- nrow(plot_df_B)

x_min <- min(plot_df_B$Eigenvalue_1, na.rm = TRUE)
x_max <- 2.1
x_seq <- seq(x_min, x_max, length.out = 200)
pred  <- predict(angle_full, newmods = matrix(x_seq, ncol = 1))

pred_df <- data.frame(
  Eigenvalue_1 = x_seq,
  fit   = pmin(pmax(pred$pred, 0), 90),
  lower = pmax(pred$ci.lb, 0),
  upper = pmin(pred$ci.ub, 90))

pB <- ggplot2::ggplot(plot_df_B, ggplot2::aes(x = Eigenvalue_1, y = Angle)) +
  ggplot2::geom_hline(yintercept = 45, linetype = "dotted", colour = "grey45") +
  ggplot2::annotate("text", x = x_max, y = 47,
                    label = "45\u00b0: random orientation",
                    hjust = 1, vjust = 0, size = 3.0, colour = "grey40") +
  ggplot2::geom_ribbon(
    data = pred_df, ggplot2::aes(x = Eigenvalue_1, ymin = lower, ymax = upper),
    inherit.aes = FALSE, fill = "grey70", alpha = 0.30) +
  ggplot2::geom_line(
    data = pred_df, ggplot2::aes(x = Eigenvalue_1, y = fit),
    inherit.aes = FALSE, colour = "grey20", linewidth = 0.7) +
  ggplot2::geom_point(ggplot2::aes(fill = k_label), shape = 21,
                      colour = "white", stroke = 0.25, size = 2.6, alpha = 0.9) +
  ggplot2::scale_x_continuous(expand = c(0, 0)) +
  ggplot2::scale_y_continuous(breaks = seq(0, 90, 15), expand = c(0, 0)) +
  ggplot2::coord_cartesian(xlim = c(x_min, x_max), ylim = c(0, 90)) +
  ggplot2::scale_fill_manual(values = pal_k, drop = FALSE,
                             name = "Subspace dimension") +
  ggplot2::labs(
    x = "Strength of correlational selection (leading-axis curvature)",
    y = "Smallest Krzanowski principal angle (\u00b0)") +
  base_theme


# ======================================================================
# ASSEMBLE AND SAVE
# ======================================================================

legend <- cowplot::get_legend(
  pB + ggplot2::theme(legend.position     = "bottom",
                      legend.direction    = "horizontal",
                      legend.justification = "center"))

row <- cowplot::plot_grid(
  pA + ggplot2::theme(legend.position = "none"),
  pB + ggplot2::theme(legend.position = "none"),
  labels = c("a", "b"), label_fontface = "bold", label_size = 13,
  label_x = 0, hjust = -0.5, vjust = 1.5,
  rel_widths = c(1, 1.1), nrow = 1)

p_combined <- cowplot::plot_grid(row, legend, ncol = 1,
                                 rel_heights = c(1, 0.09))

ggplot2::ggsave(file.path(PATHS$figures, "fig03_krzanowski.png"), p_combined,
                width = 12, height = 5.2, dpi = 600, bg = "white")
ggplot2::ggsave(file.path(PATHS$figures, "fig03_krzanowski.pdf"), p_combined,
                width = 12, height = 5.2, device = grDevices::cairo_pdf)


# -- Caption values, printed so they can be checked --------------------

cat("\nFigure 3 written to", PATHS$figures, "\n")
cat("Panel a: n =", n_obs_A, "comparisons from", n_studies_A, "studies\n")
cat("         k = 1 comparisons (gain zero by construction):", n_k1, "\n")
cat("         mean gain at k >= 2:", round(mean_delta_k2, 1),
    "degrees   (caption says 45.7)\n")
cat("Panel b: n =", n_obs_B, "comparisons from", n_studies_B,
    "studies   (caption says 75 from 26)\n")
cat("         fitted intercept:", round(as.numeric(angle_full$beta[1]), 1),
    "degrees, slope:", round(as.numeric(angle_full$beta[2]), 1),
    "per unit eigenvalue\n")