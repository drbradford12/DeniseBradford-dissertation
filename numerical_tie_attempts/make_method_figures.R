#!/usr/bin/env Rscript
# ============================================================================
# make_method_figures.R  --  regenerate every data figure of Chapter 3
#
#   Rscript make_method_figures.R [path/to/pcp_spread_ties.R] [figures/]
#
# Produces, in the output folder:
#   fig_penguins_spread.png   @fig-motivating     (42 penguins, before/after + zoom)
#   fig_before_after.png      @fig-before-after   (iris, two panels)
#   fig_worked_example.png    @fig-worked-example (toy data, annotated)
#   fig_box_extent.png        @fig-box-extent     (allocation vs dot-placement box)
#   fig_two_cues.png          @fig-two-cues       (box + labels vs labels alone)
#   fig_annotated.png         @fig-annotated      (iris, full cue)
#
# Requires: ggpcp (>= 0.2.0), ggplot2, dplyr, patchwork, palmerpenguins, and
# the revised pcp_spread_ties.R (common spacing d_j of Step 4).
# Every figure uses sigma = 0.9 and method = "from-right" unless stated.
# ============================================================================

args    <- commandArgs(trailingOnly = TRUE)
src     <- if (length(args) >= 1) args[1] else "pcp_spread_ties.R"
out     <- if (length(args) >= 2) args[2] else "figures"
dir.create(out, showWarnings = FALSE, recursive = TRUE)

suppressPackageStartupMessages({
  library(ggpcp); library(ggplot2); library(dplyr); library(patchwork)
  library(palmerpenguins)
})
source(src)
theme_set(theme_bw(base_size = 11))

# ----------------------------------------------------------------------------
# shared helpers
# ----------------------------------------------------------------------------
species_colors <- c(setosa = "#E69F00", versicolor = "#CC79A7", virginica = "#009E73")
peng_colors    <- c(Adelie = "#FF8C00", Chinstrap = "#A034F0", Gentoo = "#159090")

# tie boxes restricted to a subset of axes, re-indexed for that subset
boxes_for <- function(d, axes, boxwidth = 0.3, ...) {
  pcp_tie_boxes(d, boxwidth = boxwidth, ...) %>%
    filter(pcp_x %in% axes) %>%
    mutate(axis_index = match(pcp_x, axes),
           xmin = axis_index - boxwidth / 2,
           xmax = axis_index + boxwidth / 2)
}

# ----------------------------------------------------------------------------
# 0. iris pipeline (used by four figures)
# ----------------------------------------------------------------------------
iris_clean <- iris
names(iris_clean) <- tolower(gsub("\\.", "_", names(iris_clean)))

before <- iris_clean %>%
  pcp_select(sepal_length:species) %>%
  pcp_scale("uniminmax") %>%
  pcp_arrange("from-right")

after <- suppressWarnings(pcp_spread_ties(before, "from-right", sigma = 0.9))
iris_pcp <- after

# ----------------------------------------------------------------------------
# 1. @fig-motivating : 42 penguins, before / after, flipper-length zoom
# ----------------------------------------------------------------------------
# 14 complete cases per species, in data order (the subset of the proposal's
# Figure 18); four of the 42 have flipper length 193 mm
peng42 <- penguins %>%
  select(species, bill_length_mm, bill_depth_mm, flipper_length_mm, body_mass_g) %>%
  na.omit() %>%
  group_by(species) %>% slice_head(n = 14) %>% ungroup()
stopifnot(nrow(peng42) == 42, sum(peng42$flipper_length_mm == 193) == 4)

p_before <- peng42 %>%
  pcp_select(bill_length_mm:body_mass_g) %>%
  pcp_scale("uniminmax") %>%
  pcp_arrange("from-left")
p_after  <- suppressWarnings(pcp_spread_ties(p_before, "from-left", sigma = 0.9))
p_boxes  <- pcp_tie_boxes(p_after, boxwidth = 0.12, original = peng42)

axis_labels <- c(bill_length_mm = "bill length", bill_depth_mm = "bill depth",
                 flipper_length_mm = "flipper length", body_mass_g = "body mass")

peng_panel <- function(d, title, boxes = NULL) {
  g <- ggplot(d, aes_pcp())
  if (!is.null(boxes)) g <- g + geom_pcp_tieboxes(boxes)
  g + geom_pcp_axes() +
    geom_pcp(aes(colour = species), alpha = 0.8, linewidth = 0.4) +
    scale_colour_manual(values = peng_colors, name = NULL) +
    scale_x_discrete(labels = axis_labels) +
    labs(title = title, x = NULL, y = NULL) +
    theme_pcp() + theme(legend.position = "none")
}
# zoom on the flipper-length axis around 193 mm (+/- 3 mm)
fl_range <- range(peng42$flipper_length_mm)
zoom_y   <- (c(190, 196) - fl_range[1]) / diff(fl_range)
peng_zoom <- function(d, boxes = NULL) {
  g <- ggplot(d, aes_pcp())
  if (!is.null(boxes)) {
    bx <- boxes %>% filter(pcp_x == "flipper_length_mm")
    g <- g + geom_pcp_tieboxes(bx) +
      geom_pcp_tieboxes(bx, box = FALSE, labels = TRUE, label_size = 2.4,
                        count_nudge = 0.1)
  }
  g + geom_pcp_axes() +
    geom_pcp(aes(colour = species), alpha = 0.9, linewidth = 0.5) +
    scale_colour_manual(values = peng_colors, guide = "none") +
    scale_x_discrete(breaks = "flipper_length_mm", labels = "flipper length") +
    coord_cartesian(xlim = c(2.3, 3.7), ylim = zoom_y, expand = FALSE) +
    labs(x = NULL, y = NULL,
         subtitle = "flipper length, 190 to 196 mm") +
    theme_bw(base_size = 9) +
    theme(panel.grid = element_blank(), axis.text.y = element_blank(),
          axis.ticks.y = element_blank())
}
p_mot <- (peng_panel(p_before, "(a) Exact values") +
            peng_panel(p_after, "(b) With pcp_spread_ties()", p_boxes)) /
         (peng_zoom(p_before) + peng_zoom(p_after, p_boxes)) +
         plot_layout(heights = c(2.2, 1))
ggsave(file.path(out, "fig_penguins_spread.png"), p_mot, width = 10, height = 7.5, dpi = 200)

# ----------------------------------------------------------------------------
# 2. @fig-before-after : iris
# ----------------------------------------------------------------------------
panel <- function(d, title) {
  ggplot(d, aes_pcp()) +
    geom_pcp_axes() +
    geom_pcp(aes(colour = species), alpha = 0.5, linewidth = 0.3) +
    geom_pcp_labels() +
    theme_pcp() +
    scale_color_manual("Species", values = species_colors) +
    labs(title = title, x = NULL, y = NULL) +
    theme(legend.position = "none",
          axis.text.x = element_text(angle = 30, vjust = 1, hjust = 1))
}
p1 <- panel(before, "(a) Without numerical tie-breaking") +
      panel(after,  "(b) With tie-breaking (sigma = 0.9)")
ggsave(file.path(out, "fig_before_after.png"), p1, width = 11, height = 5, dpi = 200)

# ----------------------------------------------------------------------------
# 3. @fig-worked-example : toy data, three axes, ties on B
#    v = 0.70 (n = 5), 0.45 (n = 3), 0.15 (n = 2); delta_j = 0.25; sigma = 0.9
# ----------------------------------------------------------------------------
toy <- tibble::tibble(
  id = 1:11,
  A  = c(.92,.80,.66,.55,.40,  .72,.30,.18,  .85,.10,  .60),
  B  = c(.70,.70,.70,.70,.70,  .45,.45,.45,  .15,.15,  .95),
  C  = c(.98,.75,.50,.30,.10,  .90,.55,.20,  .80,.35,  .65))
toy_long <- toy %>% pcp_select(A:C) %>% pcp_scale("raw")
toy_sp   <- suppressWarnings(pcp_spread_ties(toy_long, "from-right", sigma = 0.9, min_gap = 0))
tb <- attr(toy_sp, "pcp_ties")            # band geometry for the annotations
d_j <- 0.9 * 0.25 / 4
stopifnot(all(abs(tb$spacing - d_j) < 1e-9))

top <- tb[which.max(tb$n), ]
ann <- tibble::tibble(
  x = 2.28,
  y = c(top$ymin, top$inner_max), yend = c(top$ymax, top$inner_max - d_j),
  what = c("S(v)", "Delta(v)"), col = c("firebrick", "steelblue"))
p_we <- ggplot(toy_sp, aes_pcp()) +
  # allocation (light) and band (gray) for each tied value
  geom_rect(data = tb, aes(xmin = axis_index - .12, xmax = axis_index + .12,
                           ymin = ymin, ymax = ymax),
            inherit.aes = FALSE, fill = "#FFF3B0", alpha = .8) +
  geom_rect(data = tb, aes(xmin = axis_index - .12, xmax = axis_index + .12,
                           ymin = inner_min, ymax = inner_max),
            inherit.aes = FALSE, fill = "grey82") +
  geom_segment(data = tb, aes(x = axis_index - .12, xend = axis_index + .12,
                              y = value, yend = value),
               inherit.aes = FALSE, colour = "grey30", linetype = 2) +
  geom_pcp_axes() +
  geom_pcp(aes(colour = factor(id)), linewidth = .6, show.legend = FALSE) +
  geom_segment(data = ann, aes(x = x, xend = x, y = y, yend = yend),
               inherit.aes = FALSE, colour = ann$col,
               arrow = arrow(length = unit(.15, "cm"), ends = "both"), linewidth = .7) +
  geom_text(data = ann, aes(x = x + .04, y = (y + yend) / 2, label = what),
            inherit.aes = FALSE, colour = ann$col, hjust = 0, size = 3.2, parse = TRUE) +
  geom_label(data = tb, aes(x = axis_index - .2, y = value,
                            label = sprintf("v = %.2f\nn = %d", value, n)),
             inherit.aes = FALSE, size = 2.6, hjust = 1, fill = "white") +
  scale_colour_viridis_d(option = "D", end = .9, guide = "none") +
  scale_x_discrete(labels = c("Variable A", "Variable B", "Variable C")) +
  labs(x = NULL, y = NULL,
       caption = sprintf("delta_j = 0.25, sigma = 0.9, d_j = %.3f; bands of height 0.225, 0.113, 0.056", d_j)) +
  theme_pcp() + theme(plot.caption = element_text(hjust = 0))
ggsave(file.path(out, "fig_worked_example.png"), p_we, width = 9, height = 6, dpi = 200)

# ----------------------------------------------------------------------------
# 4. @fig-box-extent and 5. @fig-two-cues  (iris window, petal width 1.0-1.5)
# ----------------------------------------------------------------------------
win_axes <- c("sepal_width", "petal_length", "petal_width")
win_y    <- c((1.0 - 0.1) / 2.4, (1.5 - 0.1) / 2.4)
win_pad  <- 0.03

win_panel <- function(d, title, extent = "inner", box = TRUE, labels = FALSE, min_n = 2) {
  dd <- d %>% filter(pcp_x %in% win_axes) %>% mutate(pcp_x = factor(pcp_x, levels = win_axes))
  bx <- boxes_for(d, win_axes, boxwidth = 0.3, min_n = min_n, extent = extent,
                  original = iris_clean)
  g <- ggplot(dd, aes_pcp())
  if (box) g <- g + geom_pcp_tieboxes(bx)
  g <- g + geom_pcp_axes() +
    geom_pcp(aes(colour = species), alpha = 0.5, linewidth = 0.3)
  if (labels) g <- g + geom_pcp_tieboxes(bx, box = FALSE, labels = TRUE,
                                         label_size = 2.2, count_nudge = 0.17)
  g + scale_color_manual(values = species_colors, guide = "none") +
    coord_cartesian(xlim = c(0.75, 3.6), ylim = win_y + c(-win_pad, win_pad), expand = FALSE) +
    labs(title = title, x = NULL, y = NULL) +
    theme_bw(base_size = 10) +
    theme(panel.grid = element_blank(), axis.text.y = element_blank(),
          axis.ticks.y = element_blank(), plot.title = element_text(size = 10))
}
full_panel <- function(d, extent = "inner") {
  dd <- d %>% filter(pcp_x %in% win_axes) %>% mutate(pcp_x = factor(pcp_x, levels = win_axes))
  bx <- boxes_for(d, win_axes, boxwidth = 0.3, extent = extent)
  ggplot(dd, aes_pcp()) +
    annotate("rect", xmin = 0.5, xmax = 3.5, ymin = win_y[1], ymax = win_y[2],
             fill = "#FFF3B0", alpha = 0.6) +
    geom_pcp_tieboxes(bx) + geom_pcp_axes() +
    geom_pcp(aes(colour = species), alpha = 0.5, linewidth = 0.3) +
    scale_color_manual(values = species_colors, guide = "none") +
    labs(x = NULL, y = NULL) + theme_bw(base_size = 10) +
    theme(panel.grid = element_blank(), axis.text.y = element_blank(),
          axis.ticks.y = element_blank())
}
row <- function(left, right) left + right + plot_layout(widths = c(1.6, 1))

p_ext <- row(win_panel(after, "Box drawn to the allocation", extent = "band"),  full_panel(after, "band")) /
         row(win_panel(after, "Box drawn to the dot-placement region"),         full_panel(after))
ggsave(file.path(out, "fig_box_extent.png"), p_ext, width = 9, height = 7.5, dpi = 200)

p_cue <- row(win_panel(after, "Box with value and count labels", labels = TRUE, min_n = 5), full_panel(after)) /
         row(win_panel(after, "Value and count labels alone", box = FALSE, labels = TRUE, min_n = 5), full_panel(after))
ggsave(file.path(out, "fig_two_cues.png"), p_cue, width = 9, height = 7.5, dpi = 200)

# ----------------------------------------------------------------------------
# 6. @fig-annotated : iris with the full cue (the chunk in the chapter)
# ----------------------------------------------------------------------------
boxes <- pcp_tie_boxes(iris_pcp, boxwidth = 0.25, min_n = 5, original = iris_clean)
p_ann <- ggplot(iris_pcp, aes_pcp()) +
  geom_pcp_tieboxes(boxes) +
  geom_pcp_axes() +
  geom_pcp(aes(colour = species), alpha = 0.5, linewidth = 0.3) +
  geom_pcp_tieboxes(boxes, box = FALSE, labels = TRUE, label_size = 2.2, count_nudge = 0.14) +
  geom_pcp_labels() +
  theme_pcp() +
  scale_color_manual("Species", values = species_colors) +
  theme(axis.text.x = element_text(angle = 30, vjust = 1, hjust = 1))
ggsave(file.path(out, "fig_annotated.png"), p_ann, width = 10, height = 6, dpi = 200)

# ----------------------------------------------------------------------------
# facts quoted in the chapter, printed for checking
# ----------------------------------------------------------------------------
fl <- attr(p_after, "pcp_ties") %>% filter(pcp_x == "flipper_length_mm")
cat(sprintf("penguins: %d tied values on flipper length; band at 193 mm has n = %d, height %.4f of axis (1 mm = %.4f)\n",
            nrow(fl), fl$n[abs(fl$value - (193 - fl_range[1]) / diff(fl_range)) < 1e-9],
            fl$inner_max[fl$n == 4][1] - fl$inner_min[fl$n == 4][1], 1 / diff(fl_range)))
cat("done:", paste(list.files(out, pattern = "png$"), collapse = ", "), "\n")
