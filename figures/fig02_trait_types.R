# ======================================================================
# fig02_trait_types.R - FIGURE 2: TRAIT TYPES OF THE CORRELATIONAL
#                       GRADIENTS
#
# Replaces supplementary Figs. S3 and S4 (figS3_S4_trait_types.R).
#
# (a) number of traits per functional trait type across both trait
#     positions of the correlational gradients (gamma_ij), so the bars add
#     up to 2 x the number of gamma_ij
# (b) share of correlational gradients (gamma_ij) per combination of
#     trait types; the pair is unordered, so A - B and B - A are counted
#     together
#
# Both panels count gamma_ij rows only. Colours come from viridis, so
# they cannot be confused with the yellow (natural) and red (sexual
# selection) of the type-of-selection figures.
#
# Requires: df (R/01_load_clean.R), PATHS (R/00_setup.R)
# Produces: output/figures/fig02_trait_types.png
# ======================================================================

for (p in c("ggplot2", "dplyr", "patchwork"))
  if (!requireNamespace(p, quietly = TRUE))
    stop("fig02 needs the package '", p, "'.")

if (!exists("df"))
  stop("Missing object 'df'. Run R/01_load_clean.R first.")

library(patchwork)

base_pt <- 18

# viridis: blue for the bars in (a); for the pie in (b) dark purple for
# the largest slice through to yellow for the smallest
col_bar <- viridisLite::viridis(5)[2]   # "#3B528B"

# Slice colours. An even ramp over all slices gives the three largest
# slices near-identical purples, because most of the ramp goes to the
# slivers. Each slice's position on the ramp is therefore the average
# of its rank and of where the slice starts on the circle, which pulls
# the large slices apart and still spreads the small ones.
pie_cols <- function(n_vec) {
  k     <- length(n_vec)
  rank  <- if (k > 1) (seq_len(k) - 1) / (k - 1) else 0
  start <- c(0, cumsum(n_vec)[-k]) / sum(n_vec)
  pos   <- (rank + start / max(start, 1e-9)) / 2
  grDevices::rgb(grDevices::colorRamp(viridisLite::viridis(256))(pos),
                 maxColorValue = 255)
}

# One spelling per type ("Life-History" -> "Life-history"), as in
# 02_sample_descriptives.R
clean_chr <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("", "N/A", "NA")] <- NA
  sub("^(.)", "\\U\\1", tolower(x), perl = TRUE)
}

# Correlational gradients only
gij <- df[!is.na(df$Gamma.ij), ]
gij_types <- data.frame(t1 = clean_chr(gij$Type.of.trait),
                        t2 = clean_chr(gij$Type.of.trait2),
                        stringsAsFactors = FALSE)


# ======================================================================
# PANEL A - TRAIT TYPES ACROSS BOTH TRAIT POSITIONS
# ======================================================================
# Every gamma_ij contributes its two trait types (trait 1 and trait 2),
# so the bars add up to 2 x the number of gamma_ij. These are the shares
# the random-pairing test in 02_sample_descriptives.R (3b) uses.

type_counts <- data.frame(type = c(gij_types$t1, gij_types$t2),
                          stringsAsFactors = FALSE) %>%
  dplyr::filter(!is.na(type)) %>%
  dplyr::count(type, name = "n") %>%
  dplyr::mutate(pct  = 100 * n / sum(n),
                lab  = sprintf("%d (%.1f%%)", n, pct),
                type = stats::reorder(type, n))

fig2a <- ggplot2::ggplot(type_counts, ggplot2::aes(x = type, y = n)) +
  ggplot2::geom_col(fill = col_bar, width = 0.75) +
  ggplot2::geom_text(ggplot2::aes(label = lab), hjust = -0.1,
                     size = base_pt / 3.2) +
  ggplot2::coord_flip() +
  ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.45))) +
  ggplot2::labs(x = NULL, y = "Number of traits in correlational gradients") +
  ggplot2::theme_classic(base_size = base_pt) +
  ggplot2::theme(axis.text = ggplot2::element_text(colour = "black"))


# ======================================================================
# PANEL B - GAMMA_IJ PER TRAIT-TYPE PAIR (PIE)
# ======================================================================

pair_counts <- gij_types %>%
  dplyr::filter(!is.na(t1), !is.na(t2)) %>%
  dplyr::mutate(a    = pmin(t1, t2),
                b    = pmax(t1, t2),
                pair = paste(a, b, sep = " - ")) %>%
  dplyr::count(pair, name = "n") %>%
  dplyr::mutate(pct = 100 * n / sum(n),
                lab = sprintf("%d (%.1f%%)", n, pct)) %>%
  dplyr::arrange(dplyr::desc(n))

# Counts and percentages go in the legend, so small slices stay readable
slice_lab <- sprintf("%s: %s", pair_counts$pair, pair_counts$lab)
pair_counts$slice <- factor(slice_lab, levels = slice_lab)

fig2b <- ggplot2::ggplot(pair_counts, ggplot2::aes(x = 1, y = n, fill = slice)) +
  ggplot2::geom_col(width = 1, colour = "white", linewidth = 0.4) +
  ggplot2::coord_polar(theta = "y", direction = -1) +
  ggplot2::scale_fill_manual(values = stats::setNames(pie_cols(pair_counts$n),
                                                      slice_lab),
                             name = "Trait-type pair") +
  ggplot2::guides(fill = ggplot2::guide_legend(ncol = 1)) +
  ggplot2::theme_void(base_size = base_pt) +
  ggplot2::theme(legend.position = "right",
                 legend.text  = ggplot2::element_text(size = base_pt * 0.8),
                 legend.title = ggplot2::element_text(size = base_pt * 0.9),
                 legend.key.size = ggplot2::unit(1.1, "lines"))


# ======================================================================
# COMBINE AND SAVE
# ======================================================================

fig2 <- (fig2a | fig2b) +
  patchwork::plot_layout(widths = c(1, 1.15)) +
  patchwork::plot_annotation(tag_levels = "a") &
  ggplot2::theme(plot.tag = ggplot2::element_text(size = base_pt * 1.3,
                                                  face = "bold"))

fig_dir <- if (exists("PATHS") && !is.null(PATHS$figures)) PATHS$figures else "figures"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

ggplot2::ggsave(file.path(fig_dir, "fig02_trait_types.png"), fig2,
                width = 20, height = max(8, 0.42 * nrow(pair_counts) + 1),
                dpi = 600, bg = "white")


# -- Caption values, printed so they can be checked --------------------

cat("\nFigure 2 written to", fig_dir, "\n")
cat("gamma_ij rows:", nrow(gij), "\n")
cat("Panel a: trait positions counted (trait 1 + trait 2):", sum(type_counts$n),
    "| without a type:", sum(is.na(gij_types$t1)) + sum(is.na(gij_types$t2)), "\n")
print(as.data.frame(type_counts[order(-type_counts$n), c("type", "n", "pct")]),
      row.names = FALSE)

cat("\nPanel b: pairs counted:", sum(pair_counts$n), "\n")
print(as.data.frame(pair_counts[, c("pair", "n", "pct")]), row.names = FALSE)