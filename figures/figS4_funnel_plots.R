# ======================================================================
# figS4_funnel_plots.R - SUPPLEMENTARY FIGURE S4
#
# Funnel plots of the signed non-linear selection gradients against
# their sampling standard error, y axis reversed.
#   (a) correlational gradients, gamma_ij
#   (b) quadratic gradients, gamma_ii
# The red line is the fitted Egger regression; the grey wedge is a
# pseudo 95% prediction band around it.
#
# Requires: egger_gij_signed, egger_gii_signed, df_gij, df_gii
#           (R/09_publication_bias.R)
# Produces: output/figures/figS4_funnel_plots.png and .pdf
#
# TWO CHANGES FROM THE OLD Egger.R
#   - the file was saved as "Fig_S3" while the supplement calls it S4,
#     and the PDF and PNG were saved from different objects (the grid
#     and a single panel)
#   - it referenced an object p2 that was never built, so the script
#     errored partway through after having already written a file
#
# ONLY THE SIGNED MODELS ARE PLOTTED
#   The absolute-value Egger regressions are significant and are
#   reported in the text, but a funnel plot of an absolute value is not
#   interpretable in the usual way, so no panel is drawn for them. That
#   matches the supplement as written.
# ======================================================================

if (!load_optional(pkgs_plot))
  stop("figS4 needs ggplot2 and patchwork.")

for (o in c("egger_gij_signed", "egger_gii_signed", "df_gij", "df_gii"))
  if (!exists(o)) stop("Missing object '", o,
                       "'. Run R/09_publication_bias.R first.")


# -- Panel builder -----------------------------------------------------

make_egger_plot <- function(yi, se, mod, xlab_expr, title_text) {

  intercept <- mod$b[1, 1]
  slope     <- mod$b[2, 1]

  se_seq <- seq(0, max(se, na.rm = TRUE) * 1.05, length.out = 200)
  fit_df <- data.frame(
    se      = se_seq,
    fit     = intercept + slope * se_seq,
    pi_low  = (intercept + slope * se_seq) - 1.96 * se_seq,
    pi_high = (intercept + slope * se_seq) + 1.96 * se_seq)

  p_val <- mod$pval[2]
  p_lab <- if (p_val < 0.001) "p < 0.001" else sprintf("p = %.3f", p_val)
  ann   <- sprintf("slope = %.3f\n%s", slope, p_lab)

  ggplot2::ggplot(data.frame(yi = yi, se = se),
                  ggplot2::aes(x = yi, y = se)) +
    ggplot2::geom_ribbon(
      data = fit_df,
      ggplot2::aes(x = NULL, y = se, xmin = pi_low, xmax = pi_high),
      fill = "grey85", alpha = 0.5, inherit.aes = FALSE) +
    ggplot2::geom_point(alpha = 0.5, size = 1.6, colour = "#4C72B0") +
    ggplot2::geom_line(
      data = fit_df, ggplot2::aes(x = fit, y = se),
      colour = "#C44E52", linewidth = 0.9, inherit.aes = FALSE) +
    ggplot2::annotate("text", x = Inf, y = Inf, label = ann,
                      hjust = 1.05, vjust = 1.4, size = 3.2, colour = "grey20") +
    ggplot2::scale_y_reverse() +
    ggplot2::labs(x = xlab_expr, y = "Standard error", title = title_text) +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(plot.title = ggplot2::element_text(size = 11, face = "plain"))
}


# -- Build -------------------------------------------------------------

p_gij <- make_egger_plot(
  yi = df_gij$Gamma.ij, se = df_gij$Gamma.ij.se, mod = egger_gij_signed,
  xlab_expr  = expression(gamma[ij]),
  title_text = "(a) Signed correlational selection")

p_gii <- make_egger_plot(
  yi = df_gii$Gamma.ii, se = df_gii$Gamma.ii.se, mod = egger_gii_signed,
  xlab_expr  = expression(gamma[ii]),
  title_text = "(b) Signed quadratic selection")

egger_grid <- p_gij + p_gii


# -- Save --------------------------------------------------------------

ggplot2::ggsave(file.path(PATHS$figures, "figS4_funnel_plots.png"), egger_grid,
                width = 8.5, height = 4.5, dpi = 600, bg = "white")
ggplot2::ggsave(file.path(PATHS$figures, "figS4_funnel_plots.pdf"), egger_grid,
                width = 8.5, height = 4.5)

cat("Figure S4 written to", PATHS$figures, "\n")
cat("  gamma_ij slope:", round(egger_gij_signed$b[2, 1], 3),
    " p =", signif(egger_gij_signed$pval[2], 3), "\n")
cat("  gamma_ii slope:", round(egger_gii_signed$b[2, 1], 3),
    " p =", signif(egger_gii_signed$pval[2], 3), "\n")
