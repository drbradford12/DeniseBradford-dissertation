# =============================================================================
# Example: resolution-anchored tie-breaking, step by step, in the ggpcp
# pipeline (follows the dissertation, Chapter 3: the six steps of the
# algorithm and the three propositions; Chapter 4 for the warnings)
#
# `tie_spread` names the method; `pcp_spread_ties()` is the function.
#
# Run in your own R session (requires ggpcp, tidyverse, palmerpenguins,
# janitor, patchwork, ggforce; GGally for the flea data in Section 12).
# Sources pcp_spread_ties.R and facet_zoom_side.R from the same directory.
#
#   1. One extra pipeline step
#   2. The warnings and the messages          Chapter 4
#   3. The algorithm, step by step            Steps 1-6
#   4. The three propositions                 Properties of the Construction
#   5. The separation parameter sigma         Step 3
#   6. The spacing argument                   Step 4
#   7. The resolution argument                Step 1
#   8. Direction and the initial axis         Step 5
#   9. Per-axis spreading with `vars`
#  10. The cue: boxes, labels, zoom           Annotation and Visual Cue Design
#  11. The unified call
#  12. Three regimes
#  13. Beyond Chapter 3: pixels, pushed bands, marked boxes
# =============================================================================
library(ggpcp)
library(tidyverse)
library(palmerpenguins)
library(janitor)
library(patchwork)
library(ggforce)      # facet_zoom(), used through facet_zoom_side()

source(here::here("comprehensive_exam/numerical_tie_attempts/pcp_spread_ties.R"))
source(here::here("comprehensive_exam/numerical_tie_attempts/facet_zoom_side.R"))
theme_set(theme_bw())

# Okabe-Ito qualitative palette, for accessibility.
species_colors <- c("setosa" = "#E69F00", "versicolor" = "#CC79A7", "virginica" = "#009E73")
penguin_colors <- c("Adelie" = "#E69F00", "Chinstrap" = "#CC79A7", "Gentoo" = "#009E73")
flea_colors    <- c("#E69F00", "#56B4E9", "#009E73")

sigma       <- 0.9      # separation parameter, provisional default (RQ2)
min_gap     <- 0.005    # threshold of the gap warning, a fraction of the axis
min_spacing <- 0.001    # threshold of the spacing warning, a fraction of the axis

iris_clean <- iris %>%
  na.omit() %>%
  clean_names()

penguins_clean <- penguins %>%
  na.omit() %>%
  clean_names()

iris_axes <- c("sepal_length", "sepal_width", "petal_length", "petal_width")
peng_axes <- c("bill_length_mm", "bill_depth_mm", "flipper_length_mm", "body_mass_g")

make_panel <- function(data, title, colors = species_colors) {
  data %>%
    ggplot(aes_pcp()) +
    geom_pcp_axes() +
    geom_pcp(aes(colour = species), alpha = 0.5) +
    geom_pcp_labels() +
    theme_pcp() +
    scale_color_manual(values = colors) +
    labs(title = title) +
    theme(legend.position = "none",
          axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1))
}

# warnings_of(), messages_of(): the warnings or messages that an expression
# raises, as text, without printing them. Used to check that a warning reports
# what was predicted.
warnings_of <- function(expr) {
  w <- character(0)
  withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, conditionMessage(c))
    invokeRestart("muffleWarning")
  })
  w
}
messages_of <- function(expr) {
  m <- character(0)
  withCallingHandlers(expr, message = function(c) {
    m <<- c(m, conditionMessage(c))
    invokeRestart("muffleMessage")
  })
  m
}
# named_in(): is an axis named in a warning?
named_in <- function(msg, axes) map_lgl(axes, ~ any(grepl(paste0(.x, " \\("), msg)))

# -----------------------------------------------------------------------------
# Helpers for the cue (used from Section 5 on)
# -----------------------------------------------------------------------------
# cue_plot(): one plot built from the three elements of the cue, each of which
# geom_pcp_tieboxes() draws or leaves out:
#   box     the gray box, always behind the lines
#   labels  the value labels, "behind" the lines, in "front" of them, or "none"
#   counts  the count labels, "n = k", drawn with the value labels
# geom_pcp_tieboxes() draws its layers in the order they are added, so boxes
# go in one call before geom_pcp() and, for labels in front, the labels go in
# a second call after it. `min_n` thins the labels: only bands with at least
# that many observations are labelled.
cue_plot <- function(data, boxes, labels = c("front", "behind", "none"), min_n = 2,
                     colors = species_colors, boxwidth = 0.2, box = TRUE,
                     counts = TRUE, ...) {
  labels <- match.arg(labels)
  label_layers <- geom_pcp_tieboxes(boxes[boxes$n >= min_n, , drop = FALSE],
                                    box = FALSE, labels = TRUE,
                                    counts = counts, count_min_n = min_n)
  p <- ggplot(data, aes_pcp())
  if (box) p <- p + geom_pcp_tieboxes(boxes, ...)         # boxes only
  if (labels == "behind") p <- p + label_layers
  p <- p +
    geom_pcp_axes() +
    geom_pcp(aes(colour = species), alpha = 0.5)
  if (labels == "front") p <- p + label_layers
  if (any(data$pcp_class == "factor")) {                  # categorical boxes and labels
    p <- p + geom_pcp_boxes(boxwidth = boxwidth) + geom_pcp_labels()
  }
  p +
    theme_pcp() +
    scale_color_manual(values = colors) +
    theme(legend.position = "none",
          axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1))
}

# keep_axes(): restrict a spread layout and its tie boxes to two or three
# ADJACENT axes. Positions are not recomputed, so every line segment is the
# one drawn in the full plot. ggforce::facet_zoom() does not zoom a discrete
# scale, and the axis variable of a ggpcp plot is discrete; plotting only the
# axes of interest is how the zoom is narrowed to them.
#
# The zoomed figures use facet_zoom_side() from facet_zoom_side.R. It is
# ggforce::facet_zoom() with a choice of side: the full plot is drawn on the
# left and the magnified panel on the right. facet_zoom() has no argument for
# this and draws them the other way round; side = "left" gives that layout.
keep_axes <- function(data, boxes, axes) {
  all_axes <- levels(data$pcp_x)
  stopifnot(all(axes %in% all_axes), all(diff(match(axes, all_axes)) == 1))
  offset <- match(axes[1], all_axes) - 1
  list(
    data  = data %>%
      ungroup() %>%
      filter(pcp_x %in% axes) %>%
      mutate(pcp_x = droplevels(pcp_x)),
    boxes = boxes %>%
      filter(pcp_x %in% axes) %>%
      mutate(axis_index = axis_index - offset, xmin = xmin - offset,
             xmax = xmax - offset)
  )
}

# -----------------------------------------------------------------------------
# 1. ONE EXTRA PIPELINE STEP
#    pcp_scale() scales every variable to [0, 1]. pcp_arrange() breaks the
#    ties on categorical axes. pcp_spread_ties() is the fourth step and breaks
#    the ties on numeric axes.
# -----------------------------------------------------------------------------
before <- iris_clean %>%
  pcp_select(sepal_length:species) %>%
  pcp_scale("uniminmax") %>%
  pcp_arrange("from-right")        # categorical ties (existing ggpcp)

# A plain call draws the construction of Chapter 3. It warns here; the warning
# is the method reporting a limit, and Section 2 explains it.
iris_pcp <- before %>%
  pcp_spread_ties("from-right", sigma = sigma)

print(make_panel(before, "Categorical ties only") |
        make_panel(iris_pcp, "With pcp_spread_ties()"))

# -----------------------------------------------------------------------------
# 2. THE WARNINGS AND THE MESSAGES
#    The function reports the limits of the method to the analyst. Both
#    warnings follow from quantities the method gives in closed form, so they
#    can be predicted before the function is called. The thresholds are
#    fractions of the axis: min_gap = 0.005 and min_spacing = 0.001, both
#    provisional.
# -----------------------------------------------------------------------------
# predict_axis(): the layout of one axis from the raw variable alone, by the
# equations of Chapter 3.
#   r_j         the resolution in the units of the data, the smallest gap
#               between two distinct values
#   delta_j     the same on the scaled axis: r_j / range
#   values      the number of distinct values
#   k_max       the largest multiplicity
#   d_j         the common spacing, sigma * delta_j / (k_max - 1)
#   at_ceiling  the number of bands that the ceiling sigma * S(v) cuts off
#   floor       the least gap two bands can leave, (1 - sigma) * delta_j
#   gap         the smallest gap that the layout leaves between the bands of
#               adjacent values
predict_axis <- function(x, sigma, spacing = NULL) {
  v <- sort(unique(x)); k <- as.vector(table(x)); m <- length(v)
  y <- (v - min(v)) / diff(range(v))                          # scaled values
  delta <- min(diff(y))                                       # Step 1
  L <- pmax(0, y - delta / 2); U <- pmin(1, y + delta / 2)    # Step 3
  S <- U - L
  d <- if (is.null(spacing)) sigma * delta / (max(k) - 1) else spacing   # Step 4
  h <- ifelse(k > 1, pmin((k - 1) * d, sigma * S), 0)
  lo <- ifelse(k > 1, (L + U) / 2 - h / 2, y)
  between <- lo[-1] - (lo + h)[-m]
  tied <- k > 1
  tibble(r_j = min(diff(v)), delta_j = delta, values = m, k_max = max(k), d_j = d,
         at_ceiling = sum(tied & (k - 1) * d > sigma * S * (1 + 1e-9)),
         floor = (1 - sigma) * delta,
         gap = min(between[tied[-1] | tied[-m]]))
}
resolution_table <- function(raw, axes, sigma, spacing = NULL) {
  tibble(axis = axes) %>%
    mutate(map_dfr(axis, ~ predict_axis(raw[[.x]], sigma, spacing)))
}

iris_res <- resolution_table(iris_clean, iris_axes, sigma)
print(iris_res)

# The function records the same quantities for every spread axis, in the
# attribute "pcp_axes".
iris_meta <- attr(iris_pcp, "pcp_axes") %>% as_tibble()
print(iris_meta)
stopifnot(all.equal(iris_meta$resolution, iris_res$r_j),
          all.equal(iris_meta$delta, iris_res$delta_j),
          all.equal(iris_meta$spacing, iris_res$d_j),
          all.equal(iris_meta$gap, iris_res$gap),
          iris_meta$k_max == iris_res$k_max, iris_meta$values == iris_res$values)

iris_warnings <- warnings_of(
  pcp_spread_ties(before, "from-right", sigma = sigma))
writeLines(strwrap(iris_warnings, exdent = 2))
stopifnot(length(iris_warnings) == 1, grepl("^Inter-band gap", iris_warnings))

# (a) The gap warning. It fires when the smallest gap that the layout leaves
#     between the bands of adjacent values is below `min_gap`, and it names
#     the axes that the table predicts. On petal_length 1.4 cm and 1.5 cm are
#     each shared by 13 flowers: both bands fill the share sigma, and the gap
#     between them is the floor, (1 - sigma) * delta_j = 0.0017. On
#     sepal_length 5.0 cm and 5.1 cm are shared by 10 and 9. The floor is
#     below min_gap whenever delta_j < 0.05, that is, on any axis whose range
#     spans more than twenty grid steps: the many-valued regime the method is
#     built for can trigger the warning at the provisional defaults.
stopifnot(named_in(iris_warnings, iris_axes) == (iris_res$gap < min_gap),
          all(iris_res$gap >= iris_res$floor - 1e-12),
          all.equal((1 - sigma) * 0.05, min_gap))

# (b) The spacing warning. It fires when the common spacing d_j is below
#     `min_spacing`, the regime in which individual observations overplot.
#     One spacing serves the whole axis, so a whole axis reaches the regime
#     at once. No iris axis is there at sigma = 0.9.
stopifnot(all(iris_res$d_j >= min_spacing))

#     The 333 penguins are: one very frequent value on each measurement sets a
#     spacing below the threshold for every tie on its axis. The warning
#     names the axes, and on each the value that sets the spacing.
peng_res <- resolution_table(penguins_clean, peng_axes, sigma)
print(peng_res)

peng_before <- penguins_clean %>%
  pcp_select(bill_length_mm:body_mass_g, island, species) %>%
  pcp_scale("uniminmax")
peng_warnings <- warnings_of(
  peng_warned <- pcp_arrange_unified(peng_before, "from-right", sigma = sigma))
writeLines(strwrap(peng_warnings, exdent = 2))
stopifnot(length(peng_warnings) == 2,
          named_in(peng_warnings[1], peng_axes) == (peng_res$gap < min_gap),
          named_in(peng_warnings[2], peng_axes) == (peng_res$d_j < min_spacing),
          grepl("hard to distinguish visually", peng_warnings[2]),
          grepl("body_mass_g \\(d_j = 0.00057, set by the 12 observations at 3800\\)",
                peng_warnings[2]))

#     Body mass is recorded on a 25 g grid over a range of 3600 g, so
#     delta_j = 25 / 3600. At sigma = 0.9 the common spacing falls below 0.001
#     once the largest tie holds eight birds, and nine values are shared by
#     that many.
stopifnot(all.equal(peng_res$delta_j[4], 25 / 3600),
          sigma * (25 / 3600) / (8 - 1) < min_spacing,
          sigma * (25 / 3600) / (7 - 1) >= min_spacing,
          sum(table(penguins_clean$body_mass_g) >= 8) == 9)

#     Every band on such an axis is flagged `congested` in the metadata.
stopifnot(all(attr(peng_warned, "pcp_ties")$congested))

# (c) Two messages and a third warning report on the data. They are shown
#     where they arise: the values that a declared `resolution` has rounded,
#     and the pair of values that makes the resolution suspiciously small
#     (Section 7); the axes that have no ties to spread (Section 12).

# A warning is seen once, at the console, by the person who made the figure.
# `min_gap = 0` and `min_spacing = 0` acknowledge the two warnings; from here
# on they are acknowledged. The boxes of Section 10 still carry both
# conditions to the reader of the plot.

# -----------------------------------------------------------------------------
# 3. THE ALGORITHM, STEP BY STEP (Steps 1-6)
#    pcp_spread_ties() records every band in attr(, "pcp_ties"), one row for
#    each tied value, and every axis in attr(, "pcp_axes"). Their columns are
#    the quantities of Steps 1 to 4, on the scaled axis.
# -----------------------------------------------------------------------------
iris_pcp <- before %>%
  pcp_spread_ties("from-right", sigma = sigma, min_gap = 0)

framework <- attr(iris_pcp, "pcp_ties") %>%
  as_tibble() %>%
  inner_join(transmute(iris_meta, pcp_x, delta_j = delta, d_j = spacing, k_max),
             by = "pcp_x") %>%
  transmute(
    axis    = pcp_x,
    level,                           # tied value in the units of the data
    v       = value,                 # tied value on the scaled axis
    k       = n,                     # observations that share it      Step 2
    L       = ymin,                  # allocation [L(v), U(v)]         Step 3
    U       = ymax,
    S       = ymax - ymin,           # S(v) = U(v) - L(v)
    h       = inner_max - inner_min, # height of the band              Step 4
    Delta   = spacing,               # spacing inside the band
    S_minus = inner_min - ymin,      # margin below the band
    S_plus  = ymax - inner_max,      # margin above the band
    lo      = inner_min,             # the interior region
    hi      = inner_max,
    delta_j, d_j, k_max, capped
  )
print(framework)

# Step 1. One resolution per axis: delta_j = r_j / range. Every iris
# measurement is recorded to 0.1 cm.
stopifnot(all.equal(iris_meta$resolution, rep(0.1, 4)),
          all.equal(iris_meta$delta, 0.1 / map_dbl(iris_axes, ~ diff(range(iris_clean[[.x]])))))

# Step 3. Away from the ends of the axis every allocation is S(v) = delta_j,
# whatever the multiplicity of its value: it is a budget, not the band. At
# an end of the axis the allocation is clamped and half as tall.
clamped <- filter(framework, S < delta_j - 1e-12)
print(select(clamped, axis, level, k, L, U, S, delta_j))   # ties at v = 0 or v = 1
stopifnot(all.equal(filter(framework, S >= delta_j - 1e-12)$S,
                    filter(framework, S >= delta_j - 1e-12)$delta_j),
          all.equal(clamped$S, clamped$delta_j / 2),
          all(clamped$v %in% c(0, 1)))

# Step 4. One spacing for the whole axis, set by its largest tie:
#   d_j = sigma * delta_j / (k_max - 1).
# The band at a value shared by k observations has height
#   h(v) = min{(k - 1) * d_j, sigma * S(v)},
# its observations are Delta(v) = h(v) / (k - 1) apart, and it is centered in
# its allocation, with equal margins.
stopifnot(
  all.equal(framework$d_j, sigma * framework$delta_j / (framework$k_max - 1)),
  all.equal(framework$h, pmin((framework$k - 1) * framework$d_j, sigma * framework$S)),
  all.equal(framework$Delta, framework$h / (framework$k - 1)),
  all.equal(framework$S_minus, framework$S_plus),
  all.equal(framework$S_minus, (framework$S - framework$h) / 2),
  all.equal((framework$lo + framework$hi) / 2, (framework$L + framework$U) / 2))

# The most frequent value of an axis fills the share sigma of its allocation,
# and every other band is shorter in the ratio of k - 1. On petal_width the
# 29 flowers at 0.2 cm set the spacing: a pair there is 1/28 of that band.
tallest <- framework %>%
  group_by(axis) %>%
  slice_max(k, n = 1, with_ties = FALSE) %>%
  transmute(axis, level, k, h, share = h / S, pair = d_j, pair_of_tallest = d_j / h)
print(tallest)
stopifnot(all.equal(tallest$share, rep(sigma, 4)))

# The second term of h(v) is a ceiling. Under the default spacing it binds
# only where the allocation is clamped at an end of the axis, and there only
# for a tie whose k - 1 is more than half of k_max - 1. No iris band is cut
# off.
stopifnot(!any(framework$capped))

# Steps 5 and 6 on one band. Under from-right the reference axis A_j of
# petal_width is species; kappa_i is the position there. The m-th
# observation of the band, in that order, sits at L + S_minus + (m - 1) * Delta.
positions <- function(d) {
  d %>%
    ungroup() %>%
    as_tibble() %>%
    transmute(pcp_id, axis = as.character(pcp_x), y = pcp_y)
}
wide <- function(d) pivot_wider(positions(d), names_from = axis, values_from = y)

band <- framework %>%
  filter(axis == "petal_width", k == 5, S > 0.03) %>%
  slice(1)
members <- wide(before) %>%
  filter(abs(petal_width - band$v) < 1e-10) %>%
  select(pcp_id) %>%
  inner_join(wide(iris_pcp), by = "pcp_id") %>%
  transmute(pcp_id, kappa = species, y_adj = petal_width) %>%
  arrange(kappa) %>%
  mutate(m = row_number(),
         placed = band$L + band$S_minus + (m - 1) * band$Delta)
print(members)
stopifnot(all.equal(members$y_adj, members$placed, check.attributes = FALSE))

# -----------------------------------------------------------------------------
# 4. THE THREE PROPOSITIONS
#    What the construction guarantees, checked on the iris layout.
# -----------------------------------------------------------------------------
moved <- positions(before) %>%
  inner_join(rename(positions(iris_pcp), y_adj = y), by = c("pcp_id", "axis")) %>%
  filter(axis %in% iris_axes) %>%
  inner_join(transmute(iris_res, axis, delta_j), by = "axis")

# Metric preservation.
# (i) Values keep their order: the observations of two values never
#     interleave, so every gap between adjacent values is positive.
# (iv) The gap between two bands is at least the two margins between them,
#     which is never less than (1 - sigma) * delta_j away from the ends.
gaps <- moved %>%
  group_by(axis, delta_j, y) %>%
  summarise(lo = min(y_adj), hi = max(y_adj), k = n(), .groups = "drop_last") %>%
  arrange(y, .by_group = TRUE) %>%
  mutate(gap  = lo - lag(hi),
         tied = k > 1 | lag(k) > 1,
         both = k > 1 & lag(k) > 1) %>%
  filter(!is.na(gap)) %>%
  summarise(min_gap_all = min(gap), min_gap_bands = min(gap[tied]),
            min_gap_two_bands = min(gap[both]), .groups = "drop") %>%
  mutate(floor = (1 - sigma) * delta_j)
print(gaps)
stopifnot(all(gaps$min_gap_all > 0),
          all(gaps$min_gap_two_bands >= gaps$floor - 1e-12),
          all.equal(gaps$min_gap_bands[match(iris_axes, gaps$axis)], iris_res$gap))

# (ii) Every observation is displaced by less than half the resolution. In
#      iris the largest displacement on every axis is at the largest tie:
#      half the height of its band, sigma * delta_j / 2.
# (iii) Away from the ends of the axis a band is centered at its value, so
#      the distances between band centers are the distances between the
#      values.
displaced <- moved %>%
  group_by(axis) %>%
  summarise(delta_j = first(delta_j), max_move = max(abs(y_adj - y)),
            half_largest_band = sigma * first(delta_j) / 2)
print(displaced)
inner <- anti_join(framework, clamped, by = c("axis", "v"))
stopifnot(all(displaced$max_move < displaced$delta_j / 2),
          all.equal(displaced$max_move, displaced$half_largest_band),
          all.equal((inner$lo + inner$hi) / 2, inner$v))

# No within-band crossings. Within each band, the order on the axis agrees
# with the order on the reference axis.
band_inversions <- function(spread, exact, axis, reference) {
  wide(exact) %>%
    transmute(pcp_id, v = .data[[axis]]) %>%
    inner_join(wide(spread), by = "pcp_id") %>%
    group_by(v) %>%
    filter(n() > 1) %>%
    arrange(.data[[axis]], .by_group = TRUE) %>%
    summarise(inversions = sum(diff(.data[[reference]]) < 0), .groups = "drop") %>%
    summarise(bands = n(), inversions = sum(inversions))
}

axes_all   <- levels(before$pcp_x)
from_right <- tibble(axis = iris_axes, reference = axes_all[match(iris_axes, axes_all) + 1])
crossings  <- from_right %>%
  mutate(map2_dfr(axis, reference, ~ band_inversions(iris_pcp, before, .x, .y)))
print(crossings)
stopifnot(all(crossings$inversions == 0))

# The guarantee concerns one band and its reference axis. Bands ordered from
# the left are free of crossings on their left side and not on their right.
iris_left <- before %>%
  pcp_spread_ties("from-left", sigma = sigma, min_gap = 0)
print(from_right %>%
        mutate(map2_dfr(axis, reference, ~ band_inversions(iris_left, before, .x, .y))))

# Height orders frequency. On one axis, among the tied values whose
# allocation is not clamped, a value with more observations has the taller
# band, and the heights are in the ratio of k - 1.
ordered <- inner %>%
  group_by(axis) %>%
  summarise(bands = n(),
            agree = all(rank(round(h, 12)) == rank(k)),
            ratio = all.equal(h / max(h), (k - 1) / (max(k) - 1)))
print(ordered)
stopifnot(all(ordered$agree), all(ordered$ratio == "TRUE"))

# The statement is about one axis. The common spacing differs from axis to
# axis, so the heights of bands on different axes are not comparable: a pair
# is 0.0028 tall on sepal_length and 0.0013 on petal_length.
print(select(iris_meta, pcp_x, k_max, spacing))

# The method has a cost, and it belongs beside the guarantee. The most
# crowded value sets the spacing for every tie on its axis: on an axis with
# one very large tie the small ties are drawn close together. The `spacing`
# argument trades this the other way (Section 6).

# -----------------------------------------------------------------------------
# 5. THE SEPARATION PARAMETER sigma (Step 3)
#    sigma is the largest share of its allocation that a band may fill. It is
#    greater than 0 and less than 1, so at least (1 - sigma) of every
#    allocation stays empty and adjacent bands never touch. The choice of
#    default is RQ2.
# -----------------------------------------------------------------------------
# The window of the zoomed figures: three adjacent axes, and petal widths 1.0
# to 1.5 cm, in which every value on the 0.1 cm grid is tied. The allocation
# does not depend on sigma, so the window is the same at every sigma.
iris_axes3  <- c("sepal_width", "petal_length", "petal_width")
iris_window <- framework %>%
  filter(axis == "petal_width", level >= 1.0 - 1e-9, level <= 1.5 + 1e-9) %>%
  with(c(min(L), max(U)) + c(-0.005, 0.005))

window_panel <- function(spread, title) {
  three <- keep_axes(spread, pcp_tie_boxes(spread, boxwidth = 0.25), iris_axes3)
  cue_plot(three$data, three$boxes, labels = "none") +
    coord_cartesian(ylim = iris_window) +
    labs(title = title)
}

sigma_panels <- lapply(c(0.5, 0.7, 0.9), function(s) {
  before %>%
    pcp_spread_ties("from-right", sigma = s, min_gap = 0, min_spacing = 0) %>%
    window_panel(title = bquote(sigma == .(s)))
})
print(wrap_plots(sigma_panels, nrow = 1))

# What the parameter trades, on petal_width (delta_j = 0.042). At sigma = 0.5
# at least half of each allocation is gap, and the largest band is packed
# into half the resolution, which tightens the common spacing of the whole
# axis. At sigma = 0.9 the largest band has nearly the whole resolution, and
# the gap to its neighbors can be as small as a tenth of it.
print(tibble(sigma = c(0.5, 0.7, 0.9)) %>%
        mutate(map_dfr(sigma, ~ predict_axis(iris_clean$petal_width, .x))) %>%
        select(sigma, delta_j, floor, d_j, gap))

# A smaller sigma tightens the spacing of every axis. At 0.5 the spacing
# warning fires on three iris axes, and at 0.7 on one.
sigma_warnings <- map(c(0.5, 0.7, 0.9), ~ warnings_of(
  pcp_spread_ties(before, "from-right", sigma = .x, min_gap = 0)))
print(map_int(sigma_warnings, length))
stopifnot(map_int(sigma_warnings, length) == c(1, 1, 0),
          sum(named_in(sigma_warnings[[1]], iris_axes)) == 3,
          sum(named_in(sigma_warnings[[2]], iris_axes)) == 1)

# sigma = 1 is rejected: a band can never fill its allocation.
stopifnot(inherits(try(pcp_spread_ties(before, sigma = 1), silent = TRUE), "try-error"))

# -----------------------------------------------------------------------------
# 6. THE SPACING ARGUMENT (Step 4)
#    `spacing` sets the common spacing d_j directly, as a fraction of the
#    axis. A value larger than the default separates the small ties further
#    and holds the largest bands at the ceiling, where their heights no
#    longer distinguish them and the count label carries their frequency.
# -----------------------------------------------------------------------------
iris_wide <- before %>%
  pcp_spread_ties("from-right", sigma = sigma, spacing = 0.004, min_gap = 0)

# At 0.004 a pair is about three times as tall as under the default on three
# of the axes. The price: the bands of the most frequent values stop at the
# ceiling sigma * delta_j.
wide_ties <- attr(iris_wide, "pcp_ties") %>% as_tibble()
print(wide_ties %>%
        group_by(axis = pcp_x) %>%
        summarise(bands = n(), at_ceiling = sum(capped),
                  smallest_at_ceiling = if (any(capped)) min(n[capped]) else NA_integer_,
                  pair = min(inner_max - inner_min)) %>%
        inner_join(transmute(iris_meta, axis = pcp_x, default_d_j = spacing), by = "axis"))
stopifnot(all.equal(attr(iris_wide, "pcp_axes")$spacing, rep(0.004, 4)),
          wide_ties$capped == ((wide_ties$n - 1) * 0.004 >
                                 sigma * (wide_ties$ymax - wide_ties$ymin) * (1 + 1e-9)))

# Bands at the ceiling are equally tall whatever they hold, and their
# observations are closer than the spacing: Delta(v) = sigma * S(v) / (k - 1).
at_ceiling <- wide_ties %>%
  filter(pcp_x == "petal_length", capped) %>%
  transmute(axis = pcp_x, level, k = n, h = inner_max - inner_min, Delta = spacing)
print(at_ceiling)
stopifnot(nrow(at_ceiling) >= 2, n_distinct(at_ceiling$k) >= 2,
          diff(range(at_ceiling$h)) < 1e-12, all(at_ceiling$Delta < 0.004))

# spacing = Inf holds every band at the ceiling. This is the earlier
# construction, in which every band on an axis had the same height.
iris_equal <- before %>%
  pcp_spread_ties("from-right", sigma = sigma, spacing = Inf, min_gap = 0)
equal_ties <- attr(iris_equal, "pcp_ties")
stopifnot(all(equal_ties$capped),
          all.equal(equal_ties$inner_max - equal_ties$inner_min,
                    sigma * (equal_ties$ymax - equal_ties$ymin)))

print(window_panel(iris_pcp, "spacing = NULL (default)") |
        window_panel(iris_wide, "spacing = 0.004") |
        window_panel(iris_equal, "spacing = Inf"))

# `spacing` is a fraction of the axis. A number of pixels is turned into one
# with pcp_px() (Section 13); a value of 1 or more draws a warning.
stopifnot(grepl("fraction of the axis",
                warnings_of(pcp_spread_ties(before, spacing = 1, min_gap = 0))))

# -----------------------------------------------------------------------------
# 7. THE RESOLUTION ARGUMENT (Step 1)
#    The resolution is the grid on which the variable is recorded, and the
#    smallest observed gap is the default estimate of that grid. The estimate
#    is not robust: a single pair of values recorded more finely than the
#    rest shrinks every band on the axis. `resolution` declares the grid in
#    the units of the data: the values are rounded to it first.
# -----------------------------------------------------------------------------
# One flower recorded as 3.51 cm instead of 3.5.
iris_stray <- iris_clean
iris_stray$sepal_width[1] <- 3.51

before_stray <- iris_stray %>%
  pcp_select(sepal_length:species) %>%
  pcp_scale("uniminmax") %>%
  pcp_arrange("from-right")

# The resolution of sepal_width drops from 0.1 cm to 0.01 cm, and the common
# spacing and every band with it, to a tenth. A warning names the axis, the
# pair of values responsible, and the two gaps.
print(bind_rows(clean = predict_axis(iris_clean$sepal_width, sigma),
                stray = predict_axis(iris_stray$sepal_width, sigma),
                .id = "data") %>%
        select(data, r_j, delta_j, d_j))
stray_warnings <- warnings_of(
  iris_shrunk <- before_stray %>%
    pcp_spread_ties("from-right", sigma = sigma, min_gap = 0, min_spacing = 0))
writeLines(strwrap(stray_warnings, exdent = 2))
stopifnot(length(stray_warnings) == 1,
          grepl("sepal_width \\(3.5 and 3.51 are 0.01 apart; the typical step is 0.1\\)",
                stray_warnings))

# With the grid declared, 3.51 counts as 3.5. The flower is drawn in the band
# of 3.5, which has its six flowers again, and the layout is that of the
# clean data. A message names the value that was rounded.
round_messages <- messages_of(
  iris_rounded <- before_stray %>%
    pcp_spread_ties("from-right", sigma = sigma,
                    resolution = c(sepal_width = 0.1), min_gap = 0))
writeLines(strwrap(round_messages, exdent = 2))
stopifnot(length(round_messages) == 1,
          grepl("sepal_width \\(1 value: 3.51 to 3.5\\)", round_messages))

room <- function(d, at) {
  attr(d, "pcp_ties") %>%
    as_tibble() %>%
    filter(pcp_x == "sepal_width", abs(level - at) < 1e-9) %>%
    transmute(level, n, allocation = ymax - ymin, band = inner_max - inner_min)
}
print(bind_rows(stray = room(iris_shrunk, 3.5), rounded = room(iris_rounded, 3.5),
                clean = room(iris_pcp, 3.5), .id = "data"))
stopifnot(all.equal(room(iris_rounded, 3.5), room(iris_pcp, 3.5)),
          all.equal(iris_rounded$pcp_y, iris_pcp$pcp_y))

print(make_panel(iris_shrunk, "One stray value on sepal_width") |
        make_panel(iris_rounded, "resolution = c(sepal_width = 0.1)"))

# On clean data a declared grid changes nothing: the values are on it
# already, and there is nothing to report. One number declares the same grid
# for every spread axis.
declared_messages <- messages_of(
  iris_declared <- before %>%
    pcp_spread_ties("from-right", sigma = sigma, resolution = 0.1, min_gap = 0))
stopifnot(all.equal(iris_declared$pcp_y, iris_pcp$pcp_y),
          length(declared_messages) == 0)

# Any step is a grid, not only a power of ten: body mass is recorded to 25 g.
# For an integer column ggplot2::resolution() returns 1 whatever the gaps;
# the method takes the smallest gap.
stopifnot(is.integer(penguins_clean$body_mass_g),
          ggplot2::resolution(penguins_clean$body_mass_g, zero = FALSE) == 1,
          all.equal(peng_res$r_j[4], 25))

# A grid coarser than that of the data is a way to bin: at 100 g the ties are
# fewer and larger, every observation is drawn at its grid value, and the
# message says how many values were moved.
bin_messages <- messages_of(
  peng_100 <- penguins_clean %>%
    pcp_select(bill_length_mm:body_mass_g, species) %>%
    pcp_scale("uniminmax") %>%
    pcp_arrange("from-right") %>%
    pcp_spread_ties("from-right", vars = body_mass_g,
                    resolution = c(body_mass_g = 100), min_gap = 0, min_spacing = 0))
writeLines(strwrap(bin_messages, exdent = 2))
print(attr(peng_100, "pcp_ties") %>%
        as_tibble() %>%
        summarise(ties = n(), largest = max(n), allocation = max(ymax - ymin),
                  on_grid = all(abs(level / 100 - round(level / 100)) < 1e-9)))

# -----------------------------------------------------------------------------
# 8. DIRECTION AND THE INITIAL AXIS (Step 5)
#    The construction is the same in every mode; only the sweep and the
#    reference axis A_j change. The first axis of a sweep has no A_j, so its
#    ties are spread in input order.
# -----------------------------------------------------------------------------
# from-left: axes 1..p, A_j is the left neighbor (built above as iris_left).

# from-both: outward from `center`, each axis referencing the neighbor nearer
# the center. `center_reference` seeds the center from one adjacent axis
# instead of input order.
iris_both <- iris_clean %>%
  pcp_select(sepal_length:species) %>%
  pcp_scale("uniminmax") %>%
  pcp_arrange("from-both") %>%
  pcp_spread_ties("from-both", center = "petal_length",
                  center_reference = "petal_width", min_gap = 0)

print(make_panel(iris_left, "from-left") | make_panel(iris_both, "from-both, center = petal_length"))

# The direction changes the order inside the bands and nothing else: the
# bands themselves are the same in every mode.
band_columns <- c("value", "n", "ymin", "ymax", "inner_min", "inner_max", "spacing")
stopifnot(all.equal(attr(iris_left, "pcp_ties")[band_columns],
                    attr(iris_pcp, "pcp_ties")[band_columns]),
          all.equal(attr(iris_both, "pcp_ties")[band_columns],
                    attr(iris_pcp, "pcp_ties")[band_columns]))

# -----------------------------------------------------------------------------
# 9. PER-AXIS SPREADING WITH `vars`
#    `vars` takes a tidyselect specification. Axes not selected, and factor
#    axes, are left at their values.
# -----------------------------------------------------------------------------
peng_selective <- penguins_clean %>%
  pcp_select(bill_length_mm:body_mass_g, species) %>%
  pcp_scale("uniminmax") %>%
  pcp_arrange("from-right") %>%
  pcp_spread_ties("from-right", vars = c(flipper_length_mm, body_mass_g),
                  min_gap = 0, min_spacing = 0)

unique(attr(peng_selective, "pcp_ties")$pcp_x)   # only the two selected axes
attr(peng_selective, "pcp_axes")$pcp_x

# -----------------------------------------------------------------------------
# 10. THE CUE: BOXES, LABELS, ZOOM
#     Three elements: the box says where the tie is, how far the spread
#     extends, and how its count ranks on the axis; the value label says what
#     the tied value is; and the count label says how many observations share
#     it.
# -----------------------------------------------------------------------------
# A box covers the dot-placement region of a tied value and is labelled with
# the ORIGINAL tied value. Every band is kept here (min_n = 2); labels are
# thinned with `min_n` in cue_plot().
iris_boxes <- pcp_tie_boxes(iris_pcp, boxwidth = 0.2, original = iris_clean)

# At full scale a band is thin. The zoom is set on three adjacent axes and on
# the window of Section 5. The full plot is on the left and the magnified
# panel on the right.
iris_zoom <- keep_axes(iris_pcp, iris_boxes, iris_axes3)

# (a) The extent of the box. With extent = "allocation" the box is the full
#     allocation [L(v), U(v)]. Allocations at adjacent values share an edge,
#     so on petal width the boxes merge into one gray column although the
#     values differ. With the default, extent = "inner", the box is the
#     dot-placement region: it grows with the count, and boxes at adjacent
#     values are separated by the gap between the bands.
iris_alloc <- keep_axes(iris_pcp,
                        pcp_tie_boxes(iris_pcp, boxwidth = 0.2, original = iris_clean,
                                      extent = "allocation"),
                        iris_axes3)

p_alloc <- cue_plot(iris_alloc$data, iris_alloc$boxes, labels = "none") +
  labs(title = 'extent = "allocation": boxes at adjacent values merge') +
  facet_zoom_side(ylim = iris_window, zoom.size = 1.5)

p_inner <- cue_plot(iris_zoom$data, iris_zoom$boxes, labels = "none") +
  labs(title = 'extent = "inner" (default): one box per tied value, taller with its count') +
  facet_zoom_side(ylim = iris_window, zoom.size = 1.5)

print(p_alloc / p_inner)

# (b) Where the labels are drawn is a design decision, and part of RQ2.
#   Behind the lines: the lines stay traceable through the band, and a label
#     is hidden wherever many lines pass over it.
#   In front of the lines: the label is always legible, and it covers the
#     lines inside the band, which is where tracing happens.
# Both placements, on the same axes and in the same window:
p_behind <- cue_plot(iris_zoom$data, iris_zoom$boxes, labels = "behind", min_n = 5) +
  labs(title = "Labels behind the lines") +
  facet_zoom_side(ylim = iris_window, zoom.size = 1.5)

p_front <- cue_plot(iris_zoom$data, iris_zoom$boxes, labels = "front", min_n = 5) +
  labs(title = "Labels in front of the lines") +
  facet_zoom_side(ylim = iris_window, zoom.size = 1.5)

print(p_behind / p_front)

# (c) Whether to draw the box at all. The box is the provisional default, and
#     there is a perceptual case against it on a numeric axis:
#       - enclosure groups strongly, so tied values read as bins and the
#         metric axis as a set of levels (common region);
#       - the height of a categorical box is a frequency; the height of a
#         numeric box rises with the count as k - 1 times a spacing that
#         changes from axis to axis, and only up to a ceiling;
#       - boxes add filled area and edges where the lines converge (clutter);
#       - their edges cross every line through a tie and may slow tracing.
#     With the value and count labels present, what the box alone still shows
#     is the extent of the spread. Both cues, in the same window, for RQ2:
p_box <- cue_plot(iris_zoom$data, iris_zoom$boxes, labels = "front", min_n = 5) +
  labs(title = "Box with value and count labels") +
  facet_zoom_side(ylim = iris_window, zoom.size = 1.5)

p_nobox <- cue_plot(iris_zoom$data, iris_zoom$boxes, labels = "front", min_n = 5,
                    box = FALSE) +
  labs(title = "Value and count labels alone") +
  facet_zoom_side(ylim = iris_window, zoom.size = 1.5)

print(p_box / p_nobox)

# (d) The count label is an option of geom_pcp_tieboxes(). By default it is
#     drawn whenever the value labels are (counts = labels), for boxes holding
#     at least `count_min_n` observations (3 unless changed):
#
#       geom_pcp_tieboxes(boxes, labels = TRUE)                   # values and counts
#       geom_pcp_tieboxes(boxes, labels = TRUE, counts = FALSE)   # values only
#       geom_pcp_tieboxes(boxes, counts = TRUE)                   # counts only
#       geom_pcp_tieboxes(boxes, labels = TRUE, count_min_n = 10) # counts for n >= 10
#
#     The height of a box ranks the tied values of its axis by frequency; it
#     does not state a count. The count label does. For a band at the ceiling
#     it is the primary reading. With and without it, in the same window:
p_counts <- cue_plot(iris_zoom$data, iris_zoom$boxes, labels = "front", min_n = 5) +
  labs(title = "counts = TRUE (default with value labels)") +
  facet_zoom_side(ylim = iris_window, zoom.size = 1.5)

p_nocounts <- cue_plot(iris_zoom$data, iris_zoom$boxes, labels = "front", min_n = 5,
                       counts = FALSE) +
  labs(title = "counts = FALSE") +
  facet_zoom_side(ylim = iris_window, zoom.size = 1.5)

print(p_counts / p_nocounts)

# (e) The box is also how the limits of the method reach the reader. Two
#     boxes that nearly touch are bands near the least gap the method leaves:
#     on petal_length the boxes of 1.4 cm and 1.5 cm, 13 flowers each. The
#     warning of Section 2 says the same to the analyst, once.
near <- keep_axes(iris_pcp, iris_boxes, c("sepal_width", "petal_length", "petal_width"))
near_window <- near$boxes %>%
  filter(pcp_x == "petal_length", between(as.numeric(label), 1.3, 1.6)) %>%
  with(range(ymin, ymax) + c(-0.004, 0.004))
p_near <- cue_plot(near$data, near$boxes, labels = "front", min_n = 5) +
  labs(title = "Boxes near the least gap: petal lengths 1.3 to 1.6 cm") +
  facet_zoom_side(ylim = near_window, zoom.size = 1.5)
print(p_near)

# The same calls on the full plot, straight from the package functions:
print(iris_pcp %>%
        ggplot(aes_pcp()) +
        geom_pcp_tieboxes(iris_boxes) +
        geom_pcp_axes() +
        geom_pcp(aes(colour = species), alpha = 0.5) +
        geom_pcp_tieboxes(filter(iris_boxes, n >= 10), box = FALSE, labels = TRUE) +
        geom_pcp_boxes(boxwidth = 0.2) +
        geom_pcp_labels() +
        theme_pcp() +
        scale_color_manual(values = species_colors) +
        labs(title = "Iris: boxes behind the lines, value and count labels in front",
             subtitle = "Labels shown for tied values shared by at least 10 flowers") +
        theme(legend.position = "none",
              axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)))

# -----------------------------------------------------------------------------
# 11. THE UNIFIED CALL
#     Both axis types follow one pattern: spacing = (allocation - margins) /
#     (n - 1). A categorical axis shares out its whole length among its
#     levels, by frequency. A numeric allocation is anchored to the
#     resolution, the same at every value, and the band grows inside it with
#     the count, up to a ceiling. pcp_arrange_unified() applies both, with
#     one direction of sorting.
# -----------------------------------------------------------------------------
peng_pcp <- peng_before %>%
  pcp_arrange_unified("from-right", sigma = sigma,   # categorical + numerical
                      min_gap = 0, min_spacing = 0)

peng_boxes <- pcp_tie_boxes(peng_pcp, boxwidth = 0.15, original = penguins_clean)

# The four measurements are in the saturation regime of Section 2: the count
# label, and not the spread, carries the information, so boxes and labels are
# kept for bands of at least eight birds. A figure that raises min_n should
# say so: the absence of a box here does not show the absence of a tie.
print(peng_pcp %>%
        ggplot(aes_pcp()) +
        geom_pcp_tieboxes(filter(peng_boxes, n >= 8)) +
        geom_pcp_axes() +
        geom_pcp(aes(colour = species), alpha = 0.5) +
        geom_pcp_tieboxes(filter(peng_boxes, n >= 8), box = FALSE, labels = TRUE) +
        geom_pcp_boxes(boxwidth = 0.15) +
        geom_pcp_labels() +
        theme_pcp() +
        scale_color_manual(values = penguin_colors) +
        labs(title = "Penguins: factor and numeric ties in one call",
             subtitle = "Boxes and labels for bands of at least eight birds") +
        theme(legend.position = "none",
              axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)))

# The zoom takes the three adjacent measurements and body masses from 3700
# to 3900 g. The band at 3800 g, the most frequent value, fills the share
# sigma of its allocation with 12 birds.
peng_zoom   <- keep_axes(peng_pcp, peng_boxes,
                         c("bill_depth_mm", "flipper_length_mm", "body_mass_g"))
peng_window <- peng_zoom$boxes %>%
  filter(pcp_x == "body_mass_g", between(as.numeric(label), 3700, 3900)) %>%
  with(range(ymin, ymax) + c(-0.005, 0.005))

p_peng <- cue_plot(peng_zoom$data, peng_zoom$boxes, labels = "front", min_n = 8,
                   colors = penguin_colors, boxwidth = 0.15) +
  labs(title = "Penguins: three adjacent measurements, zoomed on 3700 to 3900 g",
       subtitle = "Labels suppressed below tie multiplicity 8 (min_n)") +
  facet_zoom_side(ylim = peng_window, zoom.size = 1.5)

print(p_peng)

# -----------------------------------------------------------------------------
# 12. THREE REGIMES
#     Which treatment a numeric variable needs depends on how many distinct
#     values it takes.
# -----------------------------------------------------------------------------
# Regime 3, near-continuous: ties are absent, there is nothing to spread, and
# the method leaves the axis unchanged and reports that it did so.
set.seed(2026)
continuous <- tibble(a = rnorm(50), b = rnorm(50)) %>%
  pcp_select(a, b) %>%
  pcp_scale("uniminmax")
continuous_messages <- messages_of(continuous_spread <- pcp_spread_ties(continuous))
writeLines(continuous_messages)
stopifnot(identical(continuous$pcp_y, continuous_spread$pcp_y),
          nrow(attr(continuous_spread, "pcp_ties")) == 0,
          grepl("No ties to spread on axis/axes: a, b", continuous_messages))

if (requireNamespace("GGally", quietly = TRUE)) {
  data(flea, package = "GGally")

  # aede2 takes 9 values and head 13; the other four take 33 to 46.
  print(summarise(flea, across(where(is.numeric), n_distinct)))

  # Regime 1, few integer levels: coerce to a factor. aede2 is treated that way.
  # Regime 2, many values with scattered ties: tie_spread. head sits at the
  # boundary and is kept numeric here.
  flea_regimes <- flea %>%
    mutate(aede2 = factor(aede2)) %>%
    pcp_select(species, tars1:aede3, species) %>%
    pcp_scale("uniminmax") %>%
    pcp_arrange_unified("from-right", sigma = sigma, min_gap = 0)

  # What coercion does in regime 2: every axis becomes a ladder of thin,
  # equally spaced boxes and the metric scale is gone.
  flea_coerced <- flea %>%
    mutate(across(tars1:aede3, factor)) %>%
    pcp_select(species, tars1:aede3, species) %>%
    pcp_scale("uniminmax") %>%
    pcp_arrange("from-right")

  flea_boxes <- pcp_tie_boxes(flea_regimes, boxwidth = 0.15, original = flea)

  flea_panel <- function(data, title, boxes = NULL) {
    p <- ggplot(data, aes_pcp())
    if (!is.null(boxes)) p <- p + geom_pcp_tieboxes(boxes, labels = FALSE)
    p +
      geom_pcp_axes() +
      geom_pcp(aes(colour = species), alpha = 0.7) +
      geom_pcp_boxes(boxwidth = 0.15) +
      theme_pcp() +
      scale_color_manual(values = flea_colors) +
      labs(title = title) +
      theme(legend.position = "none")
  }

  print(flea_panel(flea_coerced, "Every axis coerced to a factor") /
          flea_panel(flea_regimes, "aede2 as a factor; the other axes spread", flea_boxes))

  # The cue on three adjacent axes, zoomed on head widths 49 to 52. tars1 and
  # tars2 are in the many-valued regime; head, with 13 values, is the boundary.
  flea_zoom   <- keep_axes(flea_regimes, flea_boxes, c("tars1", "tars2", "head"))
  flea_window <- flea_zoom$boxes %>%
    filter(pcp_x == "head", between(as.numeric(label), 49, 52)) %>%
    with(range(ymin, ymax) + c(-0.01, 0.01))

  names(flea_colors) <- levels(flea$species)
  p_flea <- cue_plot(flea_zoom$data, flea_zoom$boxes, labels = "front", min_n = 3,
                     colors = flea_colors, boxwidth = 0.15) +
    labs(title = "Flea beetles: tars1, tars2 and head, zoomed on head widths 49 to 52") +
    facet_zoom_side(ylim = flea_window, zoom.size = 1.5)
  print(p_flea)
}

# -----------------------------------------------------------------------------
# 13. BEYOND CHAPTER 3: PIXELS, PUSHED BANDS, MARKED BOXES
#     Three options that the chapters do not describe. None is on in a plain
#     call.
# -----------------------------------------------------------------------------
# (a) Pixels. `spacing`, `min_gap` and `min_spacing` are fractions of the
#     axis. pcp_px(n) is the length of n pixels as such a fraction, for a
#     stated figure: `height` and `dpi`, as for ggsave(). Without a plot the
#     axis is taken to span 80% of the height.
fig_height <- 5         # inches
fig_width  <- 8         # inches
fig_dpi    <- 96        # pixels per inch
axis_px    <- pcp_axis_px(fig_height, fig_dpi)
px         <- pcp_px(1, fig_height, fig_dpi)
print(c(axis_px = axis_px, one_pixel = px))
stopifnot(all.equal(px, 1 / axis_px))

#     The resolution and the common spacing of Section 2, counted in pixels of
#     this figure: under the default a pair is one pixel tall on sepal_length
#     and about half a pixel on the other three axes.
print(transmute(iris_res, axis, delta_px = delta_j / px, d_px = d_j / px))

#     spacing = pcp_px(1) draws the observations of a tie one pixel apart, on
#     every axis. A default ggplot2 line is about 1.4 px wide at 96 dpi, so
#     the lines of a tie touch and the band reads as a ribbon as tall as its
#     count. A tie too large for its share of the room stops at the ceiling.
iris_px <- before %>%
  pcp_spread_ties("from-right", sigma = sigma, spacing = px,
                  min_gap = 0, min_spacing = 0)
px_ties <- attr(iris_px, "pcp_ties") %>% as_tibble()
print(px_ties %>%
        group_by(axis = pcp_x) %>%
        summarise(bands = n(), at_ceiling = sum(capped),
                  smallest_at_ceiling = if (any(capped)) min(n[capped]) else NA_integer_,
                  closest_px = min(spacing) / px))
stopifnot(all.equal(px_ties$spacing[!px_ties$capped] / px,
                    rep(1, sum(!px_ties$capped))))

#     The thresholds can be counted in pixels the same way.
px_warnings <- warnings_of(
  pcp_spread_ties(before, "from-right", sigma = sigma, spacing = px,
                  min_gap = px, min_spacing = px))
writeLines(strwrap(px_warnings, exdent = 2))

#     Without a plot the 80% is an assumption. pcp_axis_px() and pcp_px()
#     measure the axis for a given plot: the plot of the data before
#     spreading has the layout of the final plot, so it will do.
px_exact <- pcp_px(1, fig_height, fig_dpi, width = fig_width,
                   plot = make_panel(before, "Any title"))
print(c(assumed = 1 / px, measured = 1 / px_exact))

# (b) crowding = "push". A band keeps the height (k - 1) * d_j whatever its
#     room. A band that does not fit between its neighbors starts just above
#     the value below it and pushes the values above it in turn, so the shift
#     adds up along the axis and ends where there is room again. A layout in
#     which no band is taller than its ceiling is left as Step 4 draws it.
iris_push <- before %>%
  pcp_spread_ties("from-right", sigma = sigma, spacing = px, crowding = "push",
                  min_gap = 0, min_spacing = 0)
push_ties <- attr(iris_push, "pcp_ties") %>% as_tibble()
print(push_ties %>%
        group_by(axis = pcp_x) %>%
        summarise(bands = n(), pushed = sum(pushed),
                  max_shift_px = max(abs(band_shift)) / px,
                  full = any(capped)))

#     Every band is as tall as its count, on every axis: one pixel for each
#     observation after the first.
stopifnot(all.equal((push_ties$inner_max - push_ties$inner_min) / px,
                    push_ties$n - 1))

#     That is paid for in position. A pushed band is not at its value, untied
#     values are moved as well, and metric preservation holds for the order
#     of the values only. With the default spacing nothing is pushed in iris:
#     no band is taller than its ceiling.
stopifnot(all.equal(pcp_spread_ties(before, "from-right", sigma = sigma,
                                    crowding = "push", min_gap = 0)$pcp_y,
                    iris_pcp$pcp_y))

#     The pushed boxes on petal width, 0.1 to 0.4 cm. The box of 0.2 cm holds
#     29 flowers and is 28 px tall where one step is 16 px. It starts above
#     the box of 0.1 cm, 5.2 px off its place, and pushes the box of 0.3 cm
#     by 7.8 px. The box of 0.4 cm is at its value again.
push_boxes <- pcp_tie_boxes(iris_push, boxwidth = 0.2)
push_zoom  <- keep_axes(iris_push, push_boxes, iris_axes3)
print(push_zoom$boxes %>%
        filter(pcp_x == "petal_width", level <= 0.5) %>%
        transmute(label, n, pushed, shift_px = band_shift / px,
                  value_px = value / px, box_from_px = ymin / px, box_to_px = ymax / px))
push_window <- push_zoom$boxes %>%
  filter(pcp_x == "petal_width", level <= 0.4) %>%
  with(range(ymin, ymax) + c(-0.01, 0.01))
p_pushed <- cue_plot(push_zoom$data, push_zoom$boxes, labels = "front", min_n = 5) +
  labs(title = 'crowding = "push": petal widths 0.1 to 0.4 cm',
       subtitle = "The box of 0.2 cm holds 29 flowers and pushes the box of 0.3 cm") +
  facet_zoom_side(ylim = push_window, zoom.size = 1.5)
print(p_pushed)

# (c) Marked boxes. A band whose observations are closer than `min_spacing`
#     is flagged `congested`. With mark_congested = TRUE, geom_pcp_tieboxes()
#     draws the box of such a band darker, with an outline and with its
#     count, so that the reader of the figure is told what the warning tells
#     the analyst:
#
#       geom_pcp_tieboxes(boxes, mark_congested = TRUE)
#       geom_pcp_tieboxes(boxes, mark_congested = TRUE, count_sep = 0.08)
#
#     The penguins in a figure 3 inches tall, one pixel per observation,
#     pushed: three of the four measurement axes cannot hold their bands.
#     They are full, their observations are less than a pixel apart, and
#     every box on them is marked. Where a whole axis is marked the counts
#     are thinned, so that the larger ties keep their labels. The mark has no
#     legend, so the caption says what it means. Draw or save this figure 3
#     inches tall, the size its layout was computed for.
small_height <- 3
small_px     <- pcp_px(1, small_height, fig_dpi)
small_warnings <- warnings_of(
  peng_small <- peng_before %>%
    pcp_arrange_unified("from-right", sigma = sigma, spacing = small_px,
                        min_gap = 0, min_spacing = small_px, crowding = "push"))
writeLines(strwrap(small_warnings, exdent = 2))
peng_small_boxes <- pcp_tie_boxes(peng_small, boxwidth = 0.15)
print(count(peng_small_boxes, pcp_x, congested))
stopifnot(length(small_warnings) == 1, grepl("the axis is full", small_warnings))

p_marked <- peng_small %>%
  ggplot(aes_pcp()) +
  geom_pcp_tieboxes(peng_small_boxes, mark_congested = TRUE) +
  geom_pcp_axes() +
  geom_pcp(aes(colour = species), alpha = 0.5) +
  geom_pcp_boxes(boxwidth = 0.15) +
  geom_pcp_labels() +
  theme_pcp() +
  scale_color_manual(values = penguin_colors) +
  labs(title = "Penguins in a figure 3 inches tall: three axes are full",
       caption = paste("Dark outlined boxes: the lines are less than 1 px apart, and the",
                       "values in the box\ncannot be told apart by eye.",
                       "n = number of birds.")) +
  theme(legend.position = "none")
print(p_marked)
# ggsave("penguins_marked.png", p_marked, width = fig_width, height = small_height, dpi = fig_dpi)
