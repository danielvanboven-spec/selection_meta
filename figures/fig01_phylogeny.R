# ======================================================================
# fig01_phylogeny.R - FIGURE 1
#
# Panel a: circular phylogeny of all species in the meta-analysis, tips
# coloured by taxonomic class, with phylopic silhouettes at selected
# tips. Panels b onwards: photographs of study species, six in a 2 x 3
# block to the right of the tree and the remainder in one row below.
#
# Requires: tree, tip_classes (R/03_phylogeny.R)
#           photographs in data/photos/
# Produces: output/figures/fig01_phylogeny.png
#           output/figures/fig01_tree_only.png
#
# The whole figure is laid out in inches (section 0), so every text size
# below is a true point size on the saved figure. Change a constant in
# section 0 and the rest of the layout follows.
#
# Photographs are never cropped. Within each row the photos share one
# height and their widths follow their own aspect ratios, scaled so the
# row exactly fills the available width.
# ======================================================================

if (!load_optional(c(pkgs_phylo, pkgs_plot)))
  stop("fig01_phylogeny.R needs ggtree, rphylopic, ggimage, magick and cowplot.")

if (!exists("tree")) stop("Run R/03_phylogeny.R first.")


# -- 0. Layout and text sizes ------------------------------------------

TIP_PT    <- 12    # species names at the tips
LEGEND_PT <- 28    # class legend
LETTER_PT <- 34    # panel letters a, b, ... (bold, no full stop, as in the other figures)

MARGIN    <- 0.25  # white margin (in) around the whole figure
PHOTO_W   <- 4.2   # nominal width (in) of a photo beside the tree; the
# 2 x 3 block is 2 * PHOTO_W + GAP wide
LAB_H     <- 0.6   # height (in) of the strip holding a panel letter
GAP       <- 0.15  # gap (in) between panels
LEGEND_W  <- 4.6   # width (in) reserved for the legend
SIL_IN    <- 0.6   # radial room (in) reserved for the silhouettes
SIL_GAP   <- 0.1   # gap (in) between the longest label and that ring
SIL_SCALE <- 1     # multiplies every silhouette height
CHAR_W    <- 0.45  # average character width as a fraction of TIP_PT
N_SIDE    <- 6     # photos beside the tree (2 per row); the rest go below
FIG_DPI   <- 300

# Photographs in panel order (b, c, d, ...). Each entry is a pattern
# matched against the file names in the photo folder, so the exact file
# name and extension do not matter. Delete a line to drop a photo.
photo_patterns <- c(
  "^Silene_virginica",        # b
  "^Platanthera_bifolia",     # c
  "^Melospiza_melodia",       # d
  "^Cygnus_olor",             # e
  "^Uta_stansburiana",        # f
  "^Thamnophis_ordinoides",   # g
  "^Poecilia_reticulata",     # h
  "^Rangifer_tarandus",       # i
  "^Calopteryx_splendens",    # j
  "^Timema_spp",              # k
  "^Bugula_neritina",         # l
  "^Latrodectus_hesperus"     # m
)

photo_dir <- file.path(PATHS$data, "photos")


# -- 1. Photographs -----------------------------------------------------
# Read first, because the layout depends on their aspect ratios. A
# missing or ambiguous photograph stops the script. The figure is never
# saved with a silently incomplete panel.

find_photo <- function(pattern) {
  files <- list.files(photo_dir, full.names = TRUE)
  files <- files[grepl("\\.(jpe?g|png|tiff?|webp)$", files, ignore.case = TRUE)]
  hit   <- files[grepl(pattern, basename(files), ignore.case = TRUE)]
  if (length(hit) != 1)
    stop("Expected exactly one photo matching '", pattern, "' in ",
         photo_dir, ", found ", length(hit), ".", call. = FALSE)
  hit
}

photo_files <- vapply(photo_patterns, find_photo, character(1))
imgs <- lapply(photo_files, function(f) magick::image_read(f)[1])
asp  <- vapply(imgs, function(im) {
  i <- magick::image_info(im)
  i$width / i$height
}, numeric(1))


# -- 2. Layout (inches from the top-left corner) -----------------------

n_photo <- length(imgs)
stopifnot(N_SIDE %% 2 == 0, n_photo > N_SIDE)

n_rows <- N_SIDE / 2
side_w <- 2 * PHOTO_W + GAP

ph_w <- ph_h <- ph_left <- ph_top <- numeric(n_photo)

# Side block: two photos per row, each row filling side_w
y <- MARGIN
for (r in seq_len(n_rows)) {
  k <- c(2 * r - 1, 2 * r)
  h <- (side_w - GAP) / sum(asp[k])
  ph_h[k]   <- h
  ph_w[k]   <- asp[k] * h
  ph_top[k] <- y
  y <- y + LAB_H + h + GAP
}
top_h  <- y - GAP - MARGIN           # height of the top block
tree_d <- top_h - LAB_H              # diameter of the tree panel

side_left <- MARGIN + tree_d + LEGEND_W + GAP
for (r in seq_len(n_rows)) {
  k <- c(2 * r - 1, 2 * r)
  ph_left[k] <- side_left + c(0, ph_w[k[1]] + GAP)
}

# Bottom row: all remaining photos, filling the full inner width
kb      <- (N_SIDE + 1):n_photo
inner_w <- tree_d + LEGEND_W + GAP + side_w
bot_h   <- (inner_w - (length(kb) - 1) * GAP) / sum(asp[kb])
ph_h[kb]    <- bot_h
ph_w[kb]    <- asp[kb] * bot_h
ph_top[kb]  <- MARGIN + top_h + GAP
ph_left[kb] <- MARGIN + c(0, cumsum(ph_w[kb] + GAP))[seq_along(kb)]

FIG_W <- inner_w + 2 * MARGIN
FIG_H <- MARGIN + top_h + GAP + LAB_H + bot_h + MARGIN

# Shrink very large photographs to the size they are printed at
tiles <- lapply(seq_len(n_photo), function(k)
  magick::image_resize(imgs[[k]],
                       paste0(round(ph_w[k] * FIG_DPI), "x>")))


# -- 3. Propagate class labels to internal nodes -----------------------
# An internal node inherits a class only when all of its descendants
# share it; otherwise it stays NA and the branch is drawn uncoloured.

get_node_class <- function(tree, tip_class) {
  n_tip  <- length(tree$tip.label)
  n_node <- tree$Nnode
  out <- rep(NA_character_, n_tip + n_node)
  out[seq_len(n_tip)] <- tip_class
  for (i in (n_tip + 1):(n_tip + n_node)) {
    kids <- tree$edge[tree$edge[, 1] == i, 2]
    kid_classes <- unique(stats::na.omit(out[kids]))
    out[i] <- if (length(kid_classes) == 1) kid_classes else NA_character_
  }
  out
}

node_class    <- get_node_class(tree, tip_classes)
tree_df       <- tibble::as_tibble(tree)
tree_df$Class <- factor(node_class[tree_df$node])


# -- 4. Class colours and legend labels --------------------------------

class_counts <- sort(table(tip_classes), decreasing = TRUE)
lab_vec <- stats::setNames(
  paste0(names(class_counts), " (", class_counts, ")"), names(class_counts))

class_colors <- c(
  "Magnoliopsida"  = "#008000",
  "Liliopsida"     = "#bdd373",
  "Reptilia"       = "#8B4513",
  "Actinopterygii" = "#1E90FF",
  "Mammalia"       = "#59a89c",
  "Aves"           = "#FF0000",
  "Amphibia"       = "#32CD32",
  "Ascidiacea"     = "#7E4794",
  "Gymnolaemata"   = "#FFC0CB",
  "Gastropoda"     = "#FFA500",
  "Bivalvia"       = "#082a54",
  "Insecta"        = "#f0c571",
  "Arachnida"      = "#6b4226"
)

missing_colour <- setdiff(names(class_counts), c(names(class_colors), "Other"))
if (length(missing_colour) > 0)
  warning("No colour assigned to: ", paste(missing_colour, collapse = ", "),
          call. = FALSE)


# -- 5. Tree geometry ---------------------------------------------------
# The radius of the tree panel is split, from the centre outwards, into
# the tree itself, the tip labels, and a ring for the silhouettes. The
# label length is estimated from the longest species name at TIP_PT, so
# a larger TIP_PT automatically shrinks the tree to make room. To move
# the silhouettes closer to the tree, lower SIL_GAP or SIL_IN: the tree
# grows by the same amount.

tip_dat <- ggtree::ggtree(tree, layout = "circular")$data
depth   <- max(tip_dat$x[tip_dat$isTip])

R_in    <- tree_d / 2                                          # outer radius
lab_in  <- max(nchar(tree$tip.label)) * CHAR_W * TIP_PT / 72   # longest label
tree_in <- R_in - lab_in - SIL_GAP - SIL_IN                    # tree radius
if (tree_in <= 0.5)
  stop("TIP_PT is too large for the tree panel: no room left for the tree.")

upi        <- depth / tree_in      # tree x-units per inch
x_max      <- R_in * upi           # x-value at the outer radius
sil_offset <- (lab_in + SIL_GAP + SIL_IN / 2) * upi

cat(sprintf("Tree radius %.2f in. Tip spacing at the label base: %.1f pt (labels are %d pt)\n",
            tree_in, 2 * pi * tree_in * 72 / length(tree$tip.label), TIP_PT))

p_base <- ggtree::ggtree(tree, layout = "circular") %<+% tree_df +
  ggtree::geom_tree(size = 1) +
  ggtree::geom_tiplab(size = TIP_PT / ggplot2::.pt, offset = 0.08 * upi) +
  ggtree::geom_tippoint(ggplot2::aes(color = Class), size = 4) +
  ggplot2::scale_color_manual(values = class_colors, labels = lab_vec,
                              na.translate = FALSE) +
  ggplot2::scale_x_continuous(limits = c(0, x_max), expand = c(0, 0))


# -- 6. Phylopic silhouettes -------------------------------------------
# Each entry is a phylopic search name paired with the tip it sits
# beside, plus its angular offset (dy) and height (h). Tips absent from
# the tree are skipped with a warning rather than stopping the figure.

silhouettes <- list(
  list(name = "Anolis sagrei",             tip = "Anolis sagrei",             pick = 4, n = 4, dy = -0.5, h = 1.0),
  list(name = "Taeniopygia guttata",       tip = "Taeniopygia guttata",       pick = 1, n = 1, dy =  0.0, h = 0.9),
  list(name = "Rangifer tarandus",         tip = "Rangifer tarandus",         pick = 1, n = 1, dy = -0.5, h = 1.7),
  list(name = "Pseudacris maculata",       tip = "Pseudacris maculata",       pick = 1, n = 1, dy = -0.5, h = 0.85),
  list(name = "Gambusia holbrooki",        tip = "Gambusia holbrooki",        pick = 1, n = 1, dy =  0.0, h = 0.6),
  list(name = "Halocynthia papillosa",     tip = "Pyura dalbyi",              pick = 1, n = 1, dy =  0.0, h = 0.9),
  list(name = "Gryllus",                   tip = "Ischnura pumilio",          pick = 1, n = 1, dy =  2.5, h = 1.4),
  list(name = "Mytilus galloprovincialis", tip = "Mytilus galloprovincialis", pick = 1, n = 1, dy =  0.0, h = 0.7),
  list(name = "Helix aspersa",             tip = "Cornu aspersum",            pick = 1, n = 1, dy =  0.0, h = 0.35),
  list(name = "Bryozoa",                   tip = "Bugula neritina",           pick = 1, n = 1, dy =  0.0, h = 0.5),
  list(name = "Primula veris",             tip = "Primula alpicola",          pick = 1, n = 1, dy =  0.0, h = 1.7),
  list(name = "Dioscorea villosa",         tip = "Brunsvigia gregaria",       pick = 1, n = 1, dy =  2.6, h = 1.7),
  list(name = "Latrodectus",               tip = "Latrodectus spp.",          pick = 1, n = 1, dy =  0.0, h = 0.9)
)

p <- p_base
for (s in silhouettes) {
  tip_row <- p_base$data[p_base$data$isTip & p_base$data$label == s$tip, ]
  if (nrow(tip_row) == 0) {
    warning("Tip not in tree, silhouette skipped: ", s$tip, call. = FALSE)
    next
  }
  img <- tryCatch({
    uu <- rphylopic::get_uuid(name = s$name, n = s$n)
    rphylopic::get_phylopic(uuid = uu[s$pick])
  }, error = function(e) {
    warning("Phylopic lookup failed for ", s$name, ": ", conditionMessage(e),
            call. = FALSE); NULL
  })
  if (is.null(img)) next
  p <- p + rphylopic::add_phylopic(x = tip_row$x + sil_offset,
                                   y = tip_row$y + s$dy,
                                   img = img, height = s$h * SIL_SCALE)
}

# The legend is drawn by hand in section 7, so that its text size is
# exact and it does not take space away from the tree.
p <- p +
  ggtree::theme_tree() +
  ggplot2::theme(
    legend.position  = "none",
    plot.margin      = ggplot2::margin(0, 0, 0, 0),
    plot.background  = ggplot2::element_blank(),
    panel.background = ggplot2::element_blank()
  )


# -- 7. Assemble --------------------------------------------------------
# All positions are in inches from the top-left corner and converted to
# the 0-1 canvas of cowplot::ggdraw() for a canvas of W x H inches.

# Panel a: tree plus hand-drawn legend, in the top-left corner.
# coord_polar() only uses the inner 80 per cent of its panel, so the tree
# is drawn into a square 1 / 0.8 times the panel diameter. The overflow
# is empty and transparent.
draw_tree_block <- function(W, H) {
  S  <- tree_d / 0.8
  cx <- MARGIN + tree_d / 2
  cy <- H - MARGIN - LAB_H - tree_d / 2   # inches from the bottom
  
  n      <- length(class_counts)
  row_h  <- LEGEND_PT * 1.5 / 72
  cols   <- class_colors[names(class_counts)]
  cols[is.na(cols)] <- "grey50"
  leg_x  <- MARGIN + tree_d + 0.35
  leg_y  <- cy + n * row_h / 2 - (seq_len(n) - 0.5) * row_h
  
  cowplot::ggdraw() +
    cowplot::draw_plot(p, x = (cx - S / 2) / W, y = (cy - S / 2) / H,
                       width = S / W, height = S / H) +
    cowplot::draw_label("a", x = MARGIN / W,
                        y = (H - MARGIN - LAB_H / 2) / H,
                        hjust = 0, fontface = "bold", size = LETTER_PT) +
    cowplot::draw_label("Class", x = (leg_x - 0.15) / W,
                        y = (cy + n * row_h / 2 + 0.7 * row_h) / H,
                        hjust = 0, fontface = "bold", size = LEGEND_PT + 2) +
    ggplot2::annotate("point", x = leg_x / W, y = leg_y / H,
                      colour = unname(cols), size = LEGEND_PT / 3.5) +
    ggplot2::annotate("text", x = (leg_x + 0.3) / W, y = leg_y / H,
                      label = unname(lab_vec[names(class_counts)]),
                      hjust = 0, size = LEGEND_PT / ggplot2::.pt)
}

fig <- draw_tree_block(FIG_W, FIG_H)

# Lettered photos. ph_top is the top of the letter strip; the photo sits
# directly below it and its box has the photo's own aspect ratio.
for (k in seq_len(n_photo)) {
  fig <- fig +
    cowplot::draw_image(tiles[[k]],
                        x = ph_left[k] / FIG_W,
                        y = (FIG_H - ph_top[k] - LAB_H - ph_h[k]) / FIG_H,
                        width  = ph_w[k] / FIG_W,
                        height = ph_h[k] / FIG_H) +
    cowplot::draw_label(letters[k + 1],
                        x = ph_left[k] / FIG_W,
                        y = (FIG_H - ph_top[k] - LAB_H / 2) / FIG_H,
                        hjust = 0, fontface = "bold", size = LETTER_PT)
}


# -- 8. Save ------------------------------------------------------------

out <- file.path(PATHS$figures, "fig01_phylogeny.png")
ggplot2::ggsave(out, fig, width = FIG_W, height = FIG_H,
                dpi = FIG_DPI, bg = "white")

# Tree and legend on their own, for a slide where the names must be read
tree_only_w <- tree_d + LEGEND_W + 2 * MARGIN
tree_only_h <- tree_d + LAB_H + 2 * MARGIN
ggplot2::ggsave(file.path(PATHS$figures, "fig01_tree_only.png"),
                draw_tree_block(tree_only_w, tree_only_h),
                width = tree_only_w, height = tree_only_h,
                dpi = FIG_DPI, bg = "white")

cat("Figure 1 written to", out, "\n")
cat(sprintf("Size: %.1f x %.1f in at %d dpi\n", FIG_W, FIG_H, FIG_DPI))
cat("Tips shown:", length(tree$tip.label), "\n")