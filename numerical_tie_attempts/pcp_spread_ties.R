#Resolution-anchored tie-breaking on numerical axes, for ggpcp
#Chapter 3 of Bradford (2026): a step after pcp_select(), pcp_scale() and pcp_arrange()
#Beyond Chapter 3, all off by default: pcp_px(), crowding = "push" and mark_congested
#Uses dplyr, tidyr, tibble, rlang, tidyselect and ggplot2, all of them imports of ggpcp
#The #' blocks are the reference documentation; source the file or place it in R/ of ggpcp

#The pipe, taken from dplyr so the file also runs when it is sourced
`%>%` <- dplyr::`%>%`

#Columns named in the pipelines below, declared for R CMD check
utils::globalVariables(c(
  ".axis", ".spread", "axis_index", "band_shift", "capped", "first", "from",
  "h", "inner_max", "inner_min", "k", "level", "n", "pcp_class", "pcp_id",
  "pcp_level", "pcp_x", "pcp_y", "pcp_yend", "pushed", "row", "S", "tied",
  "value", "ymax", "ymin"
))


#Group the values of an axis into ties under the tolerance (Step 2), numbered in order of value
tie_groups <- function(y, tol = 1e-10) {
  grp <- rep(NA_integer_, length(y))
  ok <- which(!is.na(y))
  if (length(ok) == 0L) return(grp)
  o <- ok[order(y[ok])]
  grp[o] <- cumsum(c(TRUE, diff(y[o]) > tol))
  grp
}

#The resolution of an axis (Step 1): the smallest difference between its distinct values
axis_resolution <- function(rep_values) {
  if (length(rep_values) < 2L) return(NA_real_)
  min(diff(sort(rep_values)))
}

#The linear map y = a + b * x from data units to the scaled axis, or NULL when there is none
axis_map <- function(x, y) {
  ok <- which(!is.na(x) & !is.na(y))
  if (length(ok) < 2L) return(NULL)
  lo <- ok[which.min(x[ok])]
  hi <- ok[which.max(x[ok])]
  if (x[hi] == x[lo]) return(NULL)
  b <- (y[hi] - y[lo]) / (x[hi] - x[lo])
  a <- y[lo] - b * x[lo]
  off <- max(abs(a + b * x[ok] - y[ok]))
  if (off > 1e-6 * max(1, diff(range(y[ok])))) return(NULL)
  list(a = a, b = b)
}

#One column of the long data as a matrix: a row for each pcp_id, a column for each axis
long_to_wide <- function(data, column, ids, axes) {
  wide <- data %>%
    dplyr::ungroup() %>%
    dplyr::transmute(pcp_id,
                     pcp_x = factor(as.character(pcp_x), levels = axes),
                     value = as.numeric({{ column }})) %>%
    tidyr::pivot_wider(names_from = pcp_x, values_from = value,
                       names_expand = TRUE)
  as.matrix(wide[match(ids, wide$pcp_id), axes])
}

#Empty versions of the two attributes and of the boxes
empty_ties <- function() {
  tibble::tibble(value = numeric(0), level = numeric(0), n = integer(0),
                 ymin = numeric(0), ymax = numeric(0),
                 inner_min = numeric(0), inner_max = numeric(0),
                 spacing = numeric(0), capped = logical(0),
                 pushed = logical(0), band_shift = numeric(0),
                 congested = logical(0),
                 pcp_x = character(0), axis_index = integer(0))
}

empty_axes <- function() {
  tibble::tibble(pcp_x = character(0), axis_index = integer(0),
                 resolution = numeric(0), delta = numeric(0),
                 values = integer(0), ties = integer(0), k_max = integer(0),
                 spacing = numeric(0), gap = numeric(0))
}

empty_boxes <- function() {
  tibble::tibble(xmin = numeric(0), xmax = numeric(0),
                 ymin = numeric(0), ymax = numeric(0),
                 label = character(0), n = integer(0),
                 congested = logical(0), pcp_x = character(0))
}


#Spread the tied observations on one axis (Steps 1 to 6)
#key: the positions on the reference axis, or NULL on the first axis of the sweep
#Returns the new positions, the metadata of the ties, and what the reports need
spread_one_axis <- function(y, key = NULL, sigma = 0.9, spacing = NULL,
                            delta = NULL, tol = 1e-10,
                            crowding = c("cap", "push")) {
  crowding <- match.arg(crowding)
  out <- y
  grp <- tie_groups(y, tol = tol)
  obs <- tibble::tibble(row = seq_along(y), y = y, grp = grp,
                        key = if (is.null(key)) NA_real_ else key)

  #Step 2: one row for each distinct value, in order; its first observation gives the value
  values <- obs %>%
    dplyr::filter(!is.na(grp)) %>%
    dplyr::group_by(grp) %>%
    dplyr::summarise(value = y[1], k = dplyr::n(), first = row[1], .groups = "drop") %>%
    dplyr::mutate(tied = k > 1L)
  distinct <- as.numeric(values$value)
  m <- nrow(values)

  #Step 1: the resolution, unless a grid was declared
  delta_j <- if (is.null(delta)) axis_resolution(distinct) else delta

  #The steps between distinct values, for the resolution diagnostic
  steps <- NULL
  if (m >= 2L) {
    d <- diff(distinct)
    steps <- list(smallest = min(d), lower = distinct[which.min(d)],
                  upper = distinct[which.min(d) + 1L],
                  typical = stats::median(d), n = length(d))
  }

  none <- list(y = out, ties = empty_ties(), delta = delta_j,
               spacing = NA_real_, values = m,
               k_max = if (m > 0L) max(values$k) else 0L,
               setter = NA_integer_, gap = NA_real_, steps = steps,
               full = FALSE)
  if (!any(values$tied)) return(none)

  #A single value gives no resolution, so its ties stay at the value
  if (is.na(delta_j)) {
    warning("Axis has a single unique value; ties left centered (no spread).",
            call. = FALSE)
    return(none)
  }

  #The ends of the axis: 0 and 1, or the extreme values where they lie outside
  lim <- range(c(0, 1, y), na.rm = TRUE)

  #Step 4: one spacing for the whole axis, set by its largest tie
  k_max <- max(values$k)
  d_j <- if (is.null(spacing)) sigma * delta_j / (k_max - 1) else spacing

  #Beyond Chapter 3: under push the bands keep their height and move along the axis
  drawn <- NULL
  if (crowding == "push") {
    drawn <- push_bands(distinct, values$k, delta_j, d_j, sigma, lim)
    d_j <- drawn$d_j
  }

  #Steps 3 and 4: the allocation of each tied value, and the band centered in it
  bands <- values %>%
    dplyr::filter(tied) %>%
    dplyr::mutate(ymin = pmax(lim[1], value - delta_j / 2),
                  ymax = pmin(lim[2], value + delta_j / 2),
                  S = ymax - ymin,
                  h = pmin((k - 1) * d_j, sigma * S),
                  inner_min = (ymin + ymax) / 2 - h / 2,
                  inner_max = (ymin + ymax) / 2 + h / 2,
                  capped = (k - 1) * d_j > sigma * S * (1 + 1e-9),
                  band_shift = 0)

  #Beyond Chapter 3: the bands where push draws them
  if (!is.null(drawn)) {
    bands <- bands %>%
      dplyr::mutate(h = drawn$h[grp],
                    inner_min = drawn$lo[grp],
                    inner_max = drawn$hi[grp],
                    capped = drawn$full,
                    band_shift = drawn$shift[grp])
  }

  #Steps 5 and 6: sort each band by the reference axis, then place it at equal steps
  placed <- obs %>%
    dplyr::inner_join(dplyr::select(bands, grp, inner_min, inner_max), by = "grp") %>%
    dplyr::arrange(grp, key, row) %>%
    dplyr::group_by(grp) %>%
    dplyr::mutate(spread_y = seq(inner_min[1], inner_max[1], length.out = dplyr::n())) %>%
    dplyr::ungroup()
  out[placed$row] <- placed$spread_y

  #Where each value is drawn: its band, or the point of an untied value
  lo_all <- hi_all <- distinct
  lo_all[bands$grp] <- bands$inner_min
  hi_all[bands$grp] <- bands$inner_max

  #Beyond Chapter 3: under push an untied value in the way of a band moves too
  if (!is.null(drawn)) {
    moved <- setdiff(which(drawn$lo != distinct), bands$grp)
    out[grp %in% moved] <- drawn$lo[grp[grp %in% moved]]
    lo_all[moved] <- hi_all[moved] <- drawn$lo[moved]
  }

  #The metadata of each tied value
  ties <- bands %>%
    dplyr::mutate(n = k, spacing = h / (k - 1), pushed = abs(band_shift) > 1e-12) %>%
    dplyr::select(value, n, ymin, ymax, inner_min, inner_max, spacing, capped,
                  pushed, band_shift, first)

  #The value that sets the spacing: the closest lines and, among equals, the largest tie
  setter <- order(signif(ties$spacing, 8), -ties$n)[1]

  #The smallest gap between the bands of adjacent values, at least one of them tied
  gap <- NA_real_
  if (m >= 2L) {
    between <- lo_all[-1] - hi_all[-m]
    gap <- min(between[values$tied[-1] | values$tied[-m]])
  }

  list(y = out, ties = ties, delta = delta_j, spacing = d_j, values = m,
       k_max = k_max, setter = setter, gap = gap, steps = steps,
       full = !is.null(drawn) && drawn$full)
}

#Beyond Chapter 3: where the values of one axis are drawn under crowding = "push"
#Every band keeps the height (k - 1) * d_j; a band that does not fit is pushed along the axis
push_bands <- function(distinct, k_all, delta_j, d_j, sigma, lim) {
  m <- length(distinct)
  tied <- k_all > 1L

  #The allocation of every value, as in Step 3
  L_all <- pmax(lim[1], distinct - delta_j / 2)
  U_all <- pmin(lim[2], distinct + delta_j / 2)
  S_all <- U_all - L_all

  #Between neighbors the gap of Step 4 stays empty: (1 - sigma) * delta_j away from the ends
  range_j <- lim[2] - lim[1]
  gaps <- (1 - sigma) * (S_all[-m] + S_all[-1]) / 2
  if (sum(gaps) > (1 - sigma) * range_j) {
    gaps <- gaps * (1 - sigma) * range_j / sum(gaps)
  }

  #A full axis: bands and gaps need more than its length, so the bands share what is left
  fit <- (range_j - sum(gaps)) / sum(k_all - 1L)
  full <- d_j > fit * (1 + 1e-9)
  if (full) d_j <- fit
  h_all <- (k_all - 1) * d_j
  #A band no taller than its ceiling has the height of Step 4
  below_ceiling <- which(tied & h_all <= sigma * S_all * (1 + 1e-9))
  h_all[below_ceiling] <- pmin(h_all, sigma * S_all)[below_ceiling]

  #The place of each value alone: centered as in Step 4, and kept on the axis
  center <- distinct
  center[tied] <- ((L_all + U_all) / 2)[tied]
  alone <- pmax(lim[1], pmin(center - h_all / 2, lim[2] - h_all))

  #Upward: a value starts at its place or just above the value below, so shifts accumulate
  start <- alone
  for (i in seq_len(m)[-1]) {
    above_last <- start[i - 1L] + h_all[i - 1L] + gaps[i - 1L]
    if (above_last > alone[i] + 1e-12) start[i] <- above_last
  }
  #Downward: a value pushed past the top is held there and pushes the values below back down
  top <- lim[2] - h_all[m]
  for (i in rev(seq_len(m))) {
    if (i < m) top <- top - gaps[i] - h_all[i]
    if (start[i] > top + 1e-12) start[i] <- top
  }
  start <- pmax(start, lim[1])

  lo_all <- start
  hi_all <- start + h_all
  #A band where Step 4 draws it keeps the edges of Step 4 exactly
  as_drawn <- start == alone & alone == center - h_all / 2
  hi_all[as_drawn] <- (center + h_all / 2)[as_drawn]

  list(lo = lo_all, hi = hi_all, h = h_all, shift = start - alone,
       d_j = d_j, full = full)
}


#' Break ties on numerical axes
#'
#' @description
#' Spreads the observations that share a value on a numerical axis, so that
#' each line can be followed through the tie. `pcp_spread_ties()` is a fourth
#' data wrangling step, after [pcp_select()], [pcp_scale()] and
#' [pcp_arrange()]: `pcp_arrange()` breaks the ties on categorical axes and
#' this step breaks the ties on numerical ones. `tie_spread()` is the same
#' function under the name of the method.
#'
#' @details
#' The method is *resolution-anchored* tie-breaking. Each numerical axis `j` is
#' treated in six steps.
#'
#' 1. **Resolution.** `delta_j` is the smallest gap between two distinct
#'    scaled values on the axis. It is the room of a tie. `resolution`
#'    declares it instead, in the units of the data.
#' 2. **Ties.** A value is tied when more than one observation takes it.
#'    Untied observations are never moved.
#' 3. **Allocation.** A tied value `v` is given the interval from
#'    `L(v) = max(0, v - delta_j/2)` to `U(v) = min(1, v + delta_j/2)`, of
#'    height `S(v)`. The allocation is the same for every tied value on the
#'    axis, whatever its multiplicity; at an end of the axis it is clamped
#'    and half as tall.
#' 4. **Height and spacing.** One spacing serves the whole axis,
#'    `d_j = sigma * delta_j / (k_max - 1)`, where `k_max` is the largest
#'    multiplicity on the axis. A value shared by `k` observations has a band
#'    of height `h(v) = min((k - 1) * d_j, sigma * S(v))`, centered in its
#'    allocation. The second term is a ceiling: `sigma` is less than 1, so a
#'    band never fills its allocation and two bands never touch.
#' 5. **Order.** The observations of a band are sorted by their positions on
#'    the reference axis, the neighbor that has already been processed. This
#'    is the sorting [pcp_arrange()] applies to the levels of a factor.
#' 6. **Positions.** The observations are placed at equal distances across
#'    the band, the first and the last on its edges.
#'
#' The axes are processed in one sweep. Under `"from-right"` the rightmost
#' axis is processed first and every other axis is sorted against the axis to
#' its right; `"from-left"` mirrors this; `"from-both"` starts at a center
#' axis and moves outward, each axis sorted against its neighbor nearer the
#' center. The first axis of the sweep has no processed neighbor. Its ties
#' are spread in the order of the rows of the data.
#'
#' @section Properties:
#' Three properties follow from the construction.
#'
#' * **Metric preservation.** Values keep their order. Every observation is
#'   displaced by less than half the resolution. Away from the ends of the
#'   axis a band is centered at its value, so the distances between band
#'   centers are the distances between the values. The gap between two bands
#'   is never less than `(1 - sigma) * delta_j` away from the ends.
#' * **No crossings inside a band.** Two observations of one band do not
#'   cross on their way in from the reference axis.
#' * **Height orders frequency.** On one axis a taller band holds more
#'   observations. Heights on different axes are not comparable, and a band
#'   at the ceiling says only that its count has reached it.
#'
#' With `crowding = "push"` the second and third still hold. The first
#' holds for the order of the values only.
#'
#' @section Warnings and messages:
#' The function reports the limits of the method to the analyst.
#'
#' * A warning names the axes on which the smallest gap between the bands of
#'   adjacent values is below `min_gap`. Adjacent bands may visually merge.
#' * A warning names the axes on which the common spacing is below
#'   `min_spacing`, and the value that sets the spacing. The values in such a
#'   band will be hard to distinguish visually. One spacing serves the whole
#'   axis, so a whole axis reaches this regime at once.
#' * A warning names the axis and the pair of values responsible when the
#'   smallest gap is far below the typical gap between adjacent values. A
#'   stray value shrinks every band on its axis; `resolution` is the remedy.
#' * A message names the values that a declared `resolution` has rounded to
#'   the grid.
#' * A message names the axes that have no ties. They are left unchanged.
#'
#' `min_gap = 0` and `min_spacing = 0` silence the first two for the analyst.
#' The tie boxes still carry both conditions to the reader of the plot; see
#' [geom_pcp_tieboxes()].
#'
#' @param data data frame, as produced by [pcp_select()] and [pcp_scale()]
#'   and, for the categorical axes, [pcp_arrange()]. It needs the columns
#'   `pcp_id`, `pcp_x`, `pcp_y` and `pcp_class`.
#' @param method the direction of the sweep, one of `"from-right"`,
#'   `"from-left"` or `"from-both"`, as in [pcp_arrange()].
#' @param sigma separation parameter, greater than 0 and less than 1: the
#'   largest share of its allocation that a band may fill. At least
#'   `1 - sigma` of every allocation stays empty, so adjacent bands never
#'   touch. The default, 0.9, is provisional.
#' @param spacing the common spacing `d_j`, as a fraction of the axis. `NULL`
#'   (default) gives `sigma * delta_j / (k_max - 1)` on every axis. A larger
#'   value separates the small ties further and holds the largest bands at
#'   the ceiling, where the count label carries their frequency. `Inf` holds
#'   every band at the ceiling. For a spacing in pixels use [pcp_px()].
#' @param resolution optional grid on which the data are recorded, in the
#'   units of the data: one number for every spread axis, or a named vector
#'   such as `c(Sepal.Width = 0.1)` for some of them. The values of the axis
#'   are rounded to the grid before ties are found, every line is drawn at
#'   its grid value, and the grid step is the resolution of the axis. A stray
#'   3.51 on a grid of 0.1 counts as 3.5 and is drawn in the band of 3.5. A
#'   message names the values that were rounded. Needs the `pcp_level` column
#'   that [pcp_select()] creates.
#' @param tol tolerance for the comparison of values: values within `tol` of
#'   one another form one tie.
#' @param vars optional selection of the axes to spread. `NULL` (default)
#'   spreads every axis of class numeric or integer. Takes a tidyselect
#'   specification, as [pcp_select()] does, or a character vector of axis
#'   names. Factor axes are never touched.
#' @param center for `method = "from-both"`: the axis at which the sweep
#'   begins, as a name or an index. Default: the middle axis.
#' @param center_reference for `method = "from-both"`: a neighbor of the
#'   center, as a name or an index, whose current positions order the ties of
#'   the center axis. Default: the order of the rows.
#' @param min_gap threshold for the first warning, as a fraction of the axis.
#'   The default, 0.005, is provisional.
#' @param min_spacing threshold for the second warning, as a fraction of the
#'   axis. A band whose lines are closer is also flagged `congested` in the
#'   metadata. The default, 0.001, is provisional.
#' @param crowding what happens to a band taller than the share `sigma` of
#'   its allocation. `"cap"` (default) stops the band at that ceiling, as in
#'   step 4. `"push"` lets the band keep the height `(k - 1) * d_j`: a band
#'   that does not fit between its neighbors starts just above the value
#'   below it and pushes the values above it in turn. The values then leave
#'   their places, untied ones included, and on an axis that cannot hold its
#'   bands they are stacked from end to end at one smaller spacing.
#'
#' @return The data frame `data`, with `pcp_y` and `pcp_yend` adjusted on the
#'   spread axes. Two attributes describe the layout.
#'
#'   `pcp_ties` has one row for each tied value:
#'   \describe{
#'     \item{`value`, `level`}{the tied value on the scaled axis and in the
#'       units of the data (`NA` without the `pcp_level` column)}
#'     \item{`n`}{its multiplicity}
#'     \item{`ymin`, `ymax`}{its allocation}
#'     \item{`inner_min`, `inner_max`}{its band: the interior region in which
#'       the observations are placed}
#'     \item{`spacing`}{the distance between adjacent observations}
#'     \item{`capped`}{`TRUE` for a band at the ceiling}
#'     \item{`pushed`, `band_shift`}{with `crowding = "push"`: whether the
#'       band has been moved, and how far (positive: upward)}
#'     \item{`congested`}{`TRUE` when the observations are closer than
#'       `min_spacing`}
#'     \item{`pcp_x`, `axis_index`}{the axis}
#'   }
#'
#'   `pcp_axes` has one row for each spread axis: its resolution in the units
#'   of the data and on the scaled axis (`resolution`, `delta`), the number
#'   of distinct values and of tied values (`values`, `ties`), the largest
#'   multiplicity (`k_max`), the common spacing (`spacing`) and the smallest
#'   gap between the bands of adjacent values (`gap`).
#'
#'   Verbs that rebuild the data frame, such as `dplyr::ungroup()`, drop the
#'   attributes.
#'
#' @seealso [pcp_arrange()] for categorical ties, [pcp_arrange_unified()] for
#'   both in one call, [pcp_tie_boxes()] and [geom_pcp_tieboxes()] for the
#'   boxes and labels that mark the spread.
#' @importFrom ggplot2 .data
#' @export
#' @examples
#' library(dplyr)
#' iris_pcp <- iris %>%
#'   pcp_select(Sepal.Length:Species) %>%
#'   pcp_scale() %>%
#'   pcp_arrange("from-right")       #ties on the factor axis
#'
#' #Ties on the numerical axes; min_gap = 0 acknowledges the gap warning
#' iris_ties <- iris_pcp %>%
#'   pcp_spread_ties("from-right", sigma = 0.9, min_gap = 0)
#'
#' head(attr(iris_ties, "pcp_ties"))
#' attr(iris_ties, "pcp_axes")
#'
#' library(ggplot2)
#' ggplot(iris_ties, aes_pcp()) +
#'   geom_pcp_axes() +
#'   geom_pcp(aes(colour = Species), alpha = 0.6) +
#'   geom_pcp_boxes() +
#'   geom_pcp_labels() +
#'   theme_pcp()
#'
#' #A common spacing given directly: the largest bands stop at the ceiling
#' wide <- iris_pcp %>%
#'   pcp_spread_ties(spacing = 0.004, min_gap = 0)
#' table(attr(wide, "pcp_ties")$capped)
#'
#' #Only the two width axes
#' widths <- iris_pcp %>%
#'   pcp_spread_ties(vars = ends_with("Width"), min_gap = 0)
#' unique(attr(widths, "pcp_ties")$pcp_x)
pcp_spread_ties <- function(data,
                            method = c("from-right", "from-left", "from-both"),
                            sigma = 0.9, spacing = NULL, resolution = NULL,
                            tol = 1e-10, vars = NULL,
                            center = NULL, center_reference = NULL,
                            min_gap = 0.005, min_spacing = 0.001,
                            crowding = c("cap", "push")) {
  method <- match.arg(method)
  crowding <- match.arg(crowding)

  #Check the arguments
  if (!is.numeric(sigma) || length(sigma) != 1L || is.na(sigma) ||
      sigma <= 0 || sigma >= 1) {
    stop("`sigma` must be a single number greater than 0 and less than 1.",
         call. = FALSE)
  }
  if (!is.null(spacing) &&
      (!is.numeric(spacing) || length(spacing) != 1L || is.na(spacing) ||
       spacing <= 0)) {
    stop("`spacing` must be a single positive number, a fraction of the ",
         "axis, or NULL.", call. = FALSE)
  }
  if (!is.null(spacing) && is.finite(spacing) && spacing >= 1) {
    warning("`spacing` is a fraction of the axis: spacing = ", format(spacing),
            " is the whole axis or more. For a spacing in pixels use ",
            "pcp_px(); for every band at its ceiling use Inf.", call. = FALSE)
  }
  for (nm in c("min_gap", "min_spacing")) {
    x <- get(nm)
    if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < 0) {
      stop("`", nm, "` must be a single number, 0 or more.", call. = FALSE)
    }
  }
  required <- c("pcp_id", "pcp_x", "pcp_y", "pcp_class")
  missing_cols <- setdiff(required, names(data))
  if (length(missing_cols) > 0L) {
    stop("`data` is missing column(s): ", paste(missing_cols, collapse = ", "),
         ". Run pcp_select() %>% pcp_scale() (and pcp_arrange()) first.",
         call. = FALSE)
  }

  #The axes in plot order, and the numerical ones among them
  axes <- if (is.factor(data$pcp_x)) levels(data$pcp_x) else unique(as.character(data$pcp_x))
  p <- length(axes)
  numeric_axes <- data %>%
    dplyr::ungroup() %>%
    dplyr::group_by(pcp_x = as.character(pcp_x)) %>%
    dplyr::summarise(pcp_class = as.character(pcp_class[1]), .groups = "drop") %>%
    dplyr::filter(pcp_class %in% c("numeric", "integer")) %>%
    dplyr::pull(pcp_x)
  numeric_axes <- intersect(axes, numeric_axes)

  #vars: a tidyselect selection, made against a one-row frame whose columns are the axes
  vars <- rlang::enquo(vars)
  if (!rlang::quo_is_null(vars)) {
    axes_df <- as.data.frame(stats::setNames(replicate(p, NA, simplify = FALSE), axes),
                             check.names = FALSE)
    selected <- names(tidyselect::eval_select(vars, data = axes_df))
    numeric_axes <- intersect(numeric_axes, selected)
  }

  #A declared resolution for each spread axis, in the units of the data
  grid_step <- stats::setNames(rep(NA_real_, p), axes)
  if (!is.null(resolution)) {
    if (!is.numeric(resolution) || anyNA(resolution) || any(resolution <= 0)) {
      stop("`resolution` must be positive: one number, or a named vector ",
           "such as c(axis = step).", call. = FALSE)
    }
    if (is.null(names(resolution))) {
      if (length(resolution) != 1L) {
        stop("`resolution` with more than one value must be named by axis.",
             call. = FALSE)
      }
      grid_step[numeric_axes] <- resolution
    } else {
      unknown <- setdiff(names(resolution), numeric_axes)
      if (length(unknown) > 0L) {
        stop("`resolution` names an axis that is not spread: ",
             paste(unknown, collapse = ", "), call. = FALSE)
      }
      grid_step[names(resolution)] <- resolution
    }
    if (!("pcp_level" %in% names(data))) {
      stop("`resolution` is in the units of the data and needs the ",
           "`pcp_level` column that pcp_select() creates.", call. = FALSE)
    }
  }

  if (length(numeric_axes) == 0L) {
    attr(data, "pcp_ties") <- empty_ties()
    attr(data, "pcp_axes") <- empty_axes()
    return(data)
  }

  as_axis_index <- function(x, what) {
    if (is.null(x)) return(NULL)
    if (is.character(x)) {
      i <- match(x, axes)
      if (is.na(i)) stop("`", what, "` axis not found: ", x, call. = FALSE)
      i
    } else {
      i <- as.integer(x)
      if (i < 1L || i > p)
        stop("`", what, "` index out of range: ", x, call. = FALSE)
      i
    }
  }

  #Positions on each axis, a row for each observation; pcp_y faces left, pcp_yend right
  ids <- unique(data$pcp_id)
  Y <- long_to_wide(data, pcp_y, ids, axes)
  Yend <- if ("pcp_yend" %in% names(data)) long_to_wide(data, pcp_yend, ids, axes) else Y

  num <- function(x) format(signif(x, 2))

  #Values in the units of the data, where pcp_level gives them, rounded to a declared grid
  X <- matrix(NA_real_, nrow = length(ids), ncol = p, dimnames = list(NULL, axes))
  to_scaled <- stats::setNames(vector("list", p), axes)
  delta_declared <- stats::setNames(rep(NA_real_, p), axes)
  rounded_msg <- character(0)
  if ("pcp_level" %in% names(data)) {
    X <- data %>%
      dplyr::filter(as.character(pcp_x) %in% numeric_axes) %>%
      dplyr::mutate(level = suppressWarnings(as.numeric(as.character(pcp_level)))) %>%
      long_to_wide(level, ids, axes)
    for (a in numeric_axes) {
      map <- axis_map(X[, a], Y[, a])
      if (!is.null(map)) to_scaled[[a]] <- map
      if (is.na(grid_step[a])) next
      if (is.null(map) || any(is.na(X[, a]) & !is.na(Y[, a]))) {
        stop("`resolution` cannot be translated to the scaled axis for '", a,
             "': the axis needs numeric values, two of them distinct, on a ",
             "linear scale.", call. = FALSE)
      }
      #Step 1 with a declared grid: every value is rounded to it
      on_grid <- round(X[, a] / grid_step[a]) * grid_step[a]
      off <- which(abs(on_grid - X[, a]) > 1e-9 * grid_step[a])
      #Report the values that were off the grid, and the observations at them
      if (length(off) > 0L) {
        pairs <- tibble::tibble(from = X[off, a], to = on_grid[off]) %>%
          dplyr::distinct() %>%
          dplyr::arrange(from)
        shown <- utils::head(pairs, 3L)
        n_values <- sprintf("%d value%s", nrow(pairs),
                            if (nrow(pairs) > 1L) "s" else "")
        rounded_msg <- c(rounded_msg, sprintf(
          "%s (%s: %s%s)", a,
          if (length(off) > nrow(pairs)) {
            sprintf("%d observations at %s", length(off), n_values)
          } else n_values,
          paste(sprintf("%s to %s", format(signif(shown$from, 6)),
                        format(signif(shown$to, 6))), collapse = ", "),
          if (nrow(pairs) > 3L) sprintf(", and %d more", nrow(pairs) - 3L) else ""))
      }
      X[, a] <- on_grid
      Y[, a] <- Yend[, a] <- map$a + map$b * X[, a]
      delta_declared[a] <- abs(map$b) * grid_step[a]
    }
  }
  in_data_units <- function(a, y) {
    map <- to_scaled[[a]]
    if (is.null(map)) NA_real_ else (y - map$a) / map$b
  }
  #A value in the units of the data where they are known, else on the scaled axis
  at_value <- function(a, y) {
    x <- in_data_units(a, y)
    if (is.na(x)) paste("scaled value", format(round(y, 3))) else format(signif(x, 6))
  }

  #The order of the sweep, and the reference axis A_j of each axis (NA for the first)
  if (method == "from-left") {
    order_idx <- seq_len(p)                                  #first axis: 1
    A <- c(NA_integer_, seq_len(p - 1))                      #A_j = j - 1
  } else if (method == "from-right") {
    order_idx <- rev(seq_len(p))                             #first axis: p
    A <- ifelse(order_idx < p, order_idx + 1L, NA_integer_)  #A_j = j + 1
  } else {
    #from-both: outward from the center, alternating sides
    c_idx <- as_axis_index(center, "center")
    if (is.null(c_idx)) c_idx <- as.integer(ceiling(p / 2))
    lower <- if (c_idx > 1) (c_idx - 1):1 else integer(0)
    upper <- if (c_idx < p) (c_idx + 1):p else integer(0)
    inter <- integer(0)
    for (i in seq_len(max(length(lower), length(upper)))) {
      if (i <= length(upper)) inter <- c(inter, upper[i])
      if (i <= length(lower)) inter <- c(inter, lower[i])
    }
    order_idx <- c(c_idx, inter)
    A <- vapply(order_idx, function(j) {
      if (j == c_idx) NA_integer_                 #center: no reference
      else if (j > c_idx) j - 1L                  #the neighbor nearer the center
      else j + 1L
    }, integer(1))
    #Optional: order the center by a neighbor's current positions
    cr <- as_axis_index(center_reference, "center_reference")
    if (!is.null(cr)) {
      if (abs(cr - c_idx) != 1L)
        stop("`center_reference` must be an axis adjacent to the center.",
             call. = FALSE)
      A[1] <- cr
    }
  }

  #One sweep over the axes; the reports are collected by axis and given in axis order
  all_ties <- list()
  all_axes <- list()
  gap_warn <- sat_warn <- stray_warn <- stats::setNames(rep(NA_character_, p), axes)
  no_ties <- character(0)

  for (s in seq_along(order_idx)) {
    j <- order_idx[s]
    axis_name <- axes[j]
    if (!(axis_name %in% numeric_axes)) next

    #Step 5: the key is the side of the reference axis that faces this one
    key <- if (is.na(A[s])) NULL
    else if (A[s] < j) Yend[, A[s]]
    else Y[, A[s]]

    declared <- !is.na(delta_declared[axis_name])
    res <- spread_one_axis(
      Y[, j], key = key, sigma = sigma, spacing = spacing,
      delta = if (declared) delta_declared[[axis_name]] else NULL,
      tol = tol, crowding = crowding)
    Y[, j] <- res$y
    Yend[, j] <- res$y

    #The row of pcp_axes for this axis
    unit_len <- abs(in_data_units(axis_name, 1) - in_data_units(axis_name, 0))
    all_axes[[axis_name]] <- tibble::tibble(
      pcp_x = axis_name, axis_index = j,
      resolution = if (declared) grid_step[[axis_name]] else res$delta * unit_len,
      delta = res$delta, values = as.integer(res$values),
      ties = nrow(res$ties), k_max = as.integer(res$k_max),
      spacing = res$spacing, gap = res$gap)

    if (nrow(res$ties) == 0L) {
      no_ties <- c(no_ties, axis_name)
      next
    }

    #First warning: the smallest gap between the bands of adjacent values
    if (!is.na(res$gap) && res$gap < min_gap * (1 - 1e-9)) {
      gap_warn[axis_name] <- sprintf("%s (%s)", axis_name, num(res$gap))
    }

    #Second warning: lines closer than min_spacing, and the value that sets the spacing
    sat <- res$ties$spacing < min_spacing * (1 - 1e-9)
    if (any(sat)) {
      b <- res$setter
      if (res$full) {
        why <- "the axis is full"
      } else if (res$spacing < min_spacing * (1 - 1e-9)) {
        why <- if (is.null(spacing)) {
          sprintf("set by the %d observations at %s", res$ties$n[b],
                  at_value(axis_name, res$ties$value[b]))
        } else "as given by `spacing`"
      } else {
        why <- NULL
      }
      sat_warn[axis_name] <- if (is.null(why)) {
        sprintf("%s (%d band%s at the ceiling; the %d observations at %s are %s apart)",
                axis_name, sum(sat), if (sum(sat) > 1L) "s" else "",
                res$ties$n[b], at_value(axis_name, res$ties$value[b]),
                num(res$ties$spacing[b]))
      } else {
        sprintf("%s (d_j = %s, %s)", axis_name, num(res$spacing), why)
      }
    }

    #Resolution diagnostic: the smallest step far below the typical step
    st <- res$steps
    if (!declared && !is.null(st) && st$n >= 3L &&
        st$smallest < st$typical / 10) {
      #Steps in the units of the data where they are known
      len <- if (is.na(unit_len)) 1 else unit_len
      stray_warn[axis_name] <- sprintf(
        "%s (%s and %s are %s apart; the typical step is %s)", axis_name,
        at_value(axis_name, st$lower),
        sub("^scaled value ", "", at_value(axis_name, st$upper)),
        num(st$smallest * len), num(st$typical * len))
    }

    #The ties of the axis, with the flag, the value in the units of the data, and the axis
    all_ties[[axis_name]] <- res$ties %>%
      dplyr::mutate(congested = sat, level = X[first, j],
                    pcp_x = axis_name, axis_index = j) %>%
      dplyr::select(dplyr::all_of(names(empty_ties())))
  }

  #The reports, with the axes named from left to right
  gap_warn <- gap_warn[!is.na(gap_warn)]
  sat_warn <- sat_warn[!is.na(sat_warn)]
  stray_warn <- stray_warn[!is.na(stray_warn)]
  no_ties <- axes[axes %in% no_ties]
  if (length(gap_warn) > 0L) {
    warning("Inter-band gap is below the perceptible threshold (min_gap = ",
            format(min_gap), ") on axis/axes: ",
            paste(gap_warn, collapse = ", "),
            ". Adjacent tie bands may visually merge; consider a smaller ",
            "sigma or fewer displayed values.", call. = FALSE)
  }
  if (length(sat_warn) > 0L) {
    warning("Common spacing is below the legibility threshold (min_spacing = ",
            format(min_spacing), ") -- band saturation at high tie ",
            "multiplicity -- on axis/axes: ", paste(sat_warn, collapse = "; "),
            ". The values in these bands will be hard to distinguish ",
            "visually: individual observations overplot. The count label ",
            "states how many observations a band holds.", call. = FALSE)
  }
  if (length(stray_warn) > 0L) {
    warning("The smallest step between values is far below the typical step ",
            "on axis/axes: ", paste(stray_warn, collapse = "; "),
            ". A stray value shrinks every band on its axis. If the axis is ",
            "recorded on a grid, declare its step with `resolution`: the ",
            "values are then rounded to the grid.", call. = FALSE)
  }
  if (length(rounded_msg) > 0L) {
    #One axis on each line: a message is not wrapped when it is printed
    message("`resolution`: values off the declared grid were rounded to it ",
            "on axis/axes:\n  ", paste(rounded_msg, collapse = ";\n  "), ".")
  }
  if (length(no_ties) > 0L) {
    message("No ties to spread on axis/axes: ", paste(no_ties, collapse = ", "),
            ". Left unchanged.")
  }

  #Write the spread positions back into the long data
  spread_long <- tibble::as_tibble(Y[, numeric_axes, drop = FALSE]) %>%
    dplyr::mutate(pcp_id = ids) %>%
    tidyr::pivot_longer(-pcp_id, names_to = ".axis", values_to = ".spread")
  data <- data %>%
    dplyr::mutate(.axis = as.character(pcp_x)) %>%
    dplyr::left_join(spread_long, by = c("pcp_id", ".axis")) %>%
    dplyr::mutate(pcp_y = dplyr::if_else(.axis %in% numeric_axes, .spread, pcp_y))
  if ("pcp_yend" %in% names(data)) {
    data <- data %>%
      dplyr::mutate(pcp_yend = dplyr::if_else(.axis %in% numeric_axes, pcp_y, pcp_yend))
  }
  data <- data %>%
    dplyr::select(-.axis, -.spread)

  #Both attributes in the order of the axes
  attr(data, "pcp_ties") <- dplyr::bind_rows(empty_ties(),
                                             all_ties[intersect(axes, names(all_ties))])
  attr(data, "pcp_axes") <- dplyr::bind_rows(empty_axes(),
                                             all_axes[intersect(axes, names(all_axes))])
  data
}

#' @rdname pcp_spread_ties
#' @export
tie_spread <- pcp_spread_ties


#' Break categorical and numerical ties in one call
#'
#' @description
#' A drop-in replacement for [pcp_arrange()]. It runs `pcp_arrange()` on the
#' factor axes and then [pcp_spread_ties()] on the numerical axes, with one
#' `method` for both.
#'
#' @details
#' The two steps follow one pattern: the observations that share a value are
#' spread within a box and sorted by a neighboring axis. A categorical axis
#' shares out its whole length among its levels. A numerical band is anchored
#' to the resolution of its axis and stops at a ceiling below it, so the
#' distances between values are kept.
#'
#' @inheritParams pcp_spread_ties
#' @param method method for breaking ties, one of `"from-right"`,
#'   `"from-left"` or `"from-both"`; `"from-both-keep"` is passed to
#'   [pcp_arrange()] and treated as `"from-both"` on the numerical axes.
#' @param space,.by_group passed to [pcp_arrange()].
#' @return The data frame `data`, with `pcp_y` and `pcp_yend` adjusted on the
#'   factor axes and on the spread numerical axes, and the attributes
#'   `pcp_ties` and `pcp_axes` of [pcp_spread_ties()].
#' @seealso [pcp_arrange()], [pcp_spread_ties()]
#' @export
#' @examples
#' library(dplyr)
#' iris %>%
#'   pcp_select(Sepal.Length:Species) %>%
#'   pcp_scale() %>%
#'   pcp_arrange_unified("from-right", sigma = 0.9, min_gap = 0) %>%
#'   attr("pcp_axes")
pcp_arrange_unified <- function(data, method = "from-right", space = 0.05,
                                .by_group = TRUE, sigma = 0.9, spacing = NULL,
                                resolution = NULL, tol = 1e-10,
                                vars = NULL, center = NULL,
                                center_reference = NULL,
                                min_gap = 0.005, min_spacing = 0.001,
                                crowding = c("cap", "push")) {
  crowding <- match.arg(crowding)
  #Categorical ties first, with pcp_arrange()
  has_factor <- any(data$pcp_class == "factor")
  if (has_factor) {
    data <- pcp_arrange(data, method = method, space = space,
                        .by_group = .by_group)
  }
  #Then the numerical ties, in the same direction
  spread_method <- if (method %in% c("from-both", "from-both-keep"))
    "from-both" else method
  pcp_spread_ties(data, method = spread_method, sigma = sigma,
                  spacing = spacing, resolution = resolution, tol = tol,
                  vars = {{ vars }}, center = center,
                  center_reference = center_reference,
                  min_gap = min_gap, min_spacing = min_spacing,
                  crowding = crowding)
}


#The label of each box: the value from pcp_level or `original`, else the scaled value
tie_labels <- function(value, level, pcp_x, inner_min, inner_max, data, original, digits) {
  fmt <- function(x) format(round(x, digits))
  ax_chr <- as.character(data$pcp_x)
  vapply(seq_along(value), function(r) {
    if (!is.na(level[r])) return(fmt(level[r]))
    member <- which(ax_chr == pcp_x[r] &
                      data$pcp_y >= inner_min[r] - 1e-12 &
                      data$pcp_y <= inner_max[r] + 1e-12)
    if (length(member) > 0L && !is.null(original) && pcp_x[r] %in% names(original)) {
      return(fmt(as.numeric(original[[pcp_x[r]]][data$pcp_id[member[1]]])))
    }
    fmt(value[r])
  }, character(1))
}

#' Boxes that mark the ties on numerical axes
#'
#' @description
#' Turns the band geometry that [pcp_spread_ties()] attaches to its result
#' into a data frame of rectangles, one for each tied value, ready for
#' [geom_pcp_tieboxes()].
#'
#' @details
#' A box drawn to the dot-placement region is separated from its neighbors by
#' the gap between the bands, never less than `(1 - sigma) * delta_j` away
#' from the ends of the axis, so distinct values read as distinct boxes.
#' Allocations at adjacent tied values share an edge: boxes drawn to the
#' allocation merge into one column wherever consecutive values are all tied.
#'
#' Because `min_n` suppresses the boxes of small ties, the absence of a box
#' shows the absence of a tie only when `min_n` is 2. A figure that raises it
#' should say so in its caption.
#'
#' @param data the result of [pcp_spread_ties()] or [pcp_arrange_unified()].
#' @param boxwidth width of the boxes, in units of the distance between two
#'   axes.
#' @param original optional data frame of the raw data, with one row for each
#'   `pcp_id`, from which the label of a tied value is taken when the data
#'   have no `pcp_level` column.
#' @param digits number of decimal places in the label.
#' @param min_n smallest multiplicity that gets a box. The default, 2, gives
#'   every tied value a box.
#' @param extent vertical extent of the box. `"inner"` (default) is the
#'   dot-placement region, the band in which the observations sit: its height
#'   grows with the count. `"allocation"` is the full allocation of the
#'   value.
#' @return A data frame with one row for each box: its corners `xmin`,
#'   `xmax`, `ymin`, `ymax`; `label`, the tied value in the units of the data
#'   (the grid value where a `resolution` was declared; the scaled value when
#'   the units of the data are not known); `n`, the multiplicity; and the
#'   other columns of the `pcp_ties` attribute.
#' @seealso [geom_pcp_tieboxes()], [pcp_spread_ties()]
#' @export
#' @examples
#' library(dplyr)
#' iris_ties <- iris %>%
#'   pcp_select(Sepal.Length:Species) %>%
#'   pcp_scale() %>%
#'   pcp_arrange_unified("from-right", min_gap = 0)
#'
#' boxes <- pcp_tie_boxes(iris_ties, boxwidth = 0.2, min_n = 8)
#' boxes %>%
#'   select(pcp_x, label, n, ymin, ymax) %>%
#'   head()
pcp_tie_boxes <- function(data, boxwidth = 0.2, original = NULL,
                          digits = 2, min_n = 2,
                          extent = c("inner", "allocation")) {
  if (identical(extent, "band")) {
    stop("`extent = \"band\"` has meant both the dot-placement region and ",
         "the allocation. Use \"inner\" for the dot-placement region or ",
         "\"allocation\".", call. = FALSE)
  }
  extent <- match.arg(extent)
  ties <- attr(data, "pcp_ties")
  if (is.null(ties) || nrow(ties) == 0L) return(empty_boxes())
  if (!("level" %in% names(ties))) ties$level <- NA_real_

  #A box for each tied value with at least min_n observations, centered on its axis
  boxes <- ties %>%
    dplyr::filter(n >= min_n) %>%
    dplyr::mutate(xmin = axis_index - boxwidth / 2,
                  xmax = axis_index + boxwidth / 2,
                  label = tie_labels(value, level, pcp_x, inner_min, inner_max,
                                     data, original, digits))
  if (nrow(boxes) == 0L) return(empty_boxes())

  #The box covers the band, or with extent = "allocation" the whole allocation
  if (extent == "inner") {
    boxes <- boxes %>%
      dplyr::mutate(ymin = inner_min, ymax = inner_max)
  }
  boxes
}


#' Draw the boxes and labels that mark numerical ties
#'
#' @description
#' The cue for a spread tie, mirroring [geom_pcp_boxes()] and
#' [geom_pcp_labels()] on categorical axes. It has three elements, and each
#' can be drawn or left out: a light gray box on the band, a value label, and
#' a count label.
#'
#' @details
#' The box says that a tie is present and that the positions inside it are
#' spread for legibility, not measured. Its height ranks the tied values of
#' its axis by frequency. The value label says which value the observations
#' share. The count label states how many they are; for a band at the ceiling
#' it is the primary reading.
#'
#' The box is also how the limits of the method reach the reader. Two boxes
#' that nearly touch are bands near the least gap the method leaves, and a
#' box whose lines cannot be told apart holds more observations than it can
#' show one by one.
#'
#' Layers are drawn in the order in which they are added. Add the boxes
#' before [geom_pcp()] so that they sit behind the lines. Labels added in the
#' same call sit behind the lines too; to put them in front, add them in a
#' second call after `geom_pcp()` with `box = FALSE`.
#'
#' With `mark_congested = TRUE` the box of a band flagged `congested` by
#' [pcp_spread_ties()] is drawn darker, with an outline, and its count is
#' drawn with it whatever `counts` and `count_min_n` say. Where a whole axis
#' is congested these counts are thinned: of two labels on one axis closer
#' than `count_sep`, the larger tie keeps its label. The mark has no legend,
#' so the caption should say what it means.
#'
#' @param boxes data frame of boxes, from [pcp_tie_boxes()].
#' @param fill,colour,alpha fill, outline and opacity of the boxes.
#' @param labels draw the value label, the tied value in the units of the
#'   data, at the center of each box?
#' @param label_fill,label_colour,label_size appearance of the value label.
#' @param counts draw the count label, `n = k`, beside each box that holds at
#'   least `count_min_n` observations? On by default whenever the value
#'   labels are drawn.
#' @param count_min_n smallest multiplicity that gets a count label.
#' @param count_fill,count_colour,count_size,count_nudge appearance of the
#'   count label, and its distance from the box.
#' @param box draw the boxes? `box = FALSE` with `labels = TRUE` returns the
#'   labels alone.
#' @param mark_congested mark the boxes of bands whose observations are
#'   closer than `min_spacing`? See Details.
#' @param congested_fill,congested_colour,congested_linewidth appearance of a
#'   marked box.
#' @param count_sep smallest distance on the scaled axis between two count
#'   labels of marked boxes on one axis; 0 draws them all.
#' @return A list of ggplot2 layers, to be added to a plot.
#' @seealso [pcp_tie_boxes()], [pcp_spread_ties()], [geom_pcp_boxes()],
#'   [geom_pcp_labels()]
#' @export
#' @examples
#' library(dplyr)
#' library(ggplot2)
#' iris_ties <- iris %>%
#'   pcp_select(Sepal.Length:Species) %>%
#'   pcp_scale() %>%
#'   pcp_arrange_unified("from-right", min_gap = 0)
#'
#' boxes <- pcp_tie_boxes(iris_ties, boxwidth = 0.2, min_n = 8)
#'
#' ggplot(iris_ties, aes_pcp()) +
#'   geom_pcp_tieboxes(boxes) +                              #boxes, behind
#'   geom_pcp_axes() +
#'   geom_pcp(aes(colour = Species), alpha = 0.6) +
#'   geom_pcp_tieboxes(boxes, box = FALSE, labels = TRUE) +  #labels, in front
#'   geom_pcp_boxes() +
#'   geom_pcp_labels() +
#'   theme_pcp()
geom_pcp_tieboxes <- function(boxes, fill = "grey85", colour = NA,
                              alpha = 0.9, labels = FALSE,
                              label_fill = "grey40", label_colour = "white",
                              label_size = 2.5,
                              counts = labels, count_min_n = 3,
                              count_fill = "white", count_colour = "grey15",
                              count_size = 0.9 * label_size, count_nudge = 0.02,
                              box = TRUE,
                              mark_congested = FALSE,
                              congested_fill = "grey55",
                              congested_colour = "grey10",
                              congested_linewidth = 0.3,
                              count_sep = 0.04) {
  stopifnot(is.logical(box), is.logical(labels), is.logical(counts),
            is.logical(mark_congested), length(mark_congested) == 1,
            is.numeric(count_min_n), length(count_min_n) == 1,
            is.numeric(count_sep), length(count_sep) == 1, count_sep >= 0)
  layers <- list()

  #The boxes to mark: lines closer than the legibility threshold
  marked <- rep(FALSE, nrow(boxes))
  if (mark_congested && "congested" %in% names(boxes)) {
    marked <- !is.na(boxes$congested) & boxes$congested
  }
  rect <- function(d, fill, colour, ...) {
    ggplot2::geom_rect(
      data = d,
      ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax,
                   ymin = .data$ymin, ymax = .data$ymax),
      fill = fill, colour = colour, alpha = alpha, inherit.aes = FALSE, ...
    )
  }

  #The boxes: the plain ones, then the marked ones
  if (box) {
    if (!all(marked) || nrow(boxes) == 0L) {
      layers <- c(layers, list(rect(boxes[!marked, , drop = FALSE],
                                    fill, colour)))
    }
    if (any(marked)) {
      layers <- c(layers, list(rect(boxes[marked, , drop = FALSE],
                                    congested_fill, congested_colour,
                                    linewidth = congested_linewidth)))
    }
  }

  #The value label, at the center of each box
  if (labels && nrow(boxes) > 0L) {
    layers <- c(layers, list(
      ggplot2::geom_label(
        data = boxes,
        ggplot2::aes(x = (.data$xmin + .data$xmax) / 2,
                     y = (.data$ymin + .data$ymax) / 2,
                     label = .data$label),
        fill = label_fill, colour = label_colour, size = label_size,
        label.padding = ggplot2::unit(0.1, "lines"),
        label.r = ggplot2::unit(0.1, "lines"),
        inherit.aes = FALSE
      )
    ))
  }

  #The count label: a marked box always gets one, since its lines cannot be counted by eye
  counted <- counts & boxes$n >= count_min_n
  forced <- (counts | box) & marked & !counted
  y_mid <- (boxes$ymin + boxes$ymax) / 2
  #Thin the forced counts: of two closer than count_sep, the larger tie keeps its label
  for (i in which(forced)[order(-boxes$n[forced], y_mid[forced])]) {
    near <- counted & abs(boxes$xmax - boxes$xmax[i]) < 1e-9 &
      abs(y_mid - y_mid[i]) < count_sep
    if (!any(near)) counted[i] <- TRUE
  }
  if (any(counted)) {
    layers <- c(layers, list(
      ggplot2::geom_label(
        data = boxes[counted, , drop = FALSE],
        ggplot2::aes(x = .data$xmax + count_nudge,
                     y = (.data$ymin + .data$ymax) / 2,
                     label = paste0("n = ", .data$n)),
        hjust = 0, fill = count_fill, colour = count_colour, size = count_size,
        label.padding = ggplot2::unit(0.1, "lines"),
        label.r = ggplot2::unit(0.1, "lines"),
        inherit.aes = FALSE
      )
    ))
  }

  layers
}


#' The length of the axis in pixels, and a pixel as a fraction of the axis
#'
#' @description
#' `spacing`, `min_gap` and `min_spacing` of [pcp_spread_ties()] are
#' fractions of the axis. These two functions tie them to what a reader can
#' see. `pcp_axis_px()` is the number of pixels between the axis values 0 and
#' 1 in a stated figure. `pcp_px(n)` is the length of `n` pixels as a
#' fraction of that axis, so `spacing = pcp_px(1)` draws the observations of
#' a tie one pixel apart.
#'
#' @details
#' A pixel is a length on the axis only for a stated figure. `height` and
#' `dpi` state it, as for [ggplot2::ggsave()]. On a vector device `dpi` names
#' the pixel: at 96 dpi a pixel is 1/96 inch. The layout is computed for that
#' size: a figure drawn at another size needs the same call with its own
#' `height` and `dpi`.
#'
#' Without a plot the axis is taken to span 80% of the figure height. That
#' holds within a few percent for a plain ggpcp plot 3 to 5 inches tall; a
#' title or rotated axis labels shorten the axis. With a plot the length is
#' measured: the panel height that the plot leaves at this figure size,
#' divided by the range of its y scale. Any plot with the layout of the final
#' one will do, for example the plot of the data before spreading. The
#' measured length agreed with rendered PNG files to within 1.5% for figures
#' 3 to 7 inches tall at 72 to 300 dpi. It is for plots with one panel, or
#' with panels of equal height.
#'
#' A default ggplot2 line is about 1.4 pixels wide at 96 dpi, so at one pixel
#' the lines of a tie touch and the band reads as a ribbon.
#'
#' @param height,dpi the figure: its height in inches and its resolution in
#'   pixels per inch.
#' @param plot optional ggplot from which the length of the axis is measured.
#' @param width width of the figure in inches; used with `plot` only.
#' @param n number of pixels.
#' @param axis_px the length of the axis in pixels, when it is already known.
#' @return `pcp_axis_px()`: the length of the unit axis in pixels.
#'   `pcp_px()`: the length of `n` pixels as a fraction of the axis.
#' @seealso [pcp_spread_ties()]
#' @export
#' @examples
#' library(dplyr)
#' pcp_axis_px(height = 4, dpi = 96)
#' pcp_px(1, height = 4, dpi = 96)
#'
#' iris_pcp <- iris %>%
#'   pcp_select(Sepal.Length:Species) %>%
#'   pcp_scale() %>%
#'   pcp_arrange("from-right")
#'
#' #The observations of a tie one pixel apart, in a figure 4 inches tall
#' px <- pcp_px(1, height = 4, dpi = 96)
#' one_px <- iris_pcp %>%
#'   pcp_spread_ties(spacing = px, min_gap = 0, min_spacing = 0)
#' table(attr(one_px, "pcp_ties")$capped)
pcp_axis_px <- function(height = 4, dpi = 96, plot = NULL, width = 7) {
  stopifnot(is.numeric(height), length(height) == 1, height > 0,
            is.numeric(dpi), length(dpi) == 1, dpi > 0)
  if (is.null(plot)) return(0.8 * height * dpi)

  #Text heights need a device: open one off screen, then restore the current one
  cur <- grDevices::dev.cur()
  grDevices::pdf(NULL, width = width, height = height)
  on.exit({
    grDevices::dev.off()
    if (cur > 1L) grDevices::dev.set(cur)
  }, add = TRUE)

  #The height the fixed rows leave to the panel
  gt <- ggplot2::ggplotGrob(plot)
  fixed <- sum(grid::convertHeight(gt$heights, "in", valueOnly = TRUE))
  is_null <- grid::unitType(gt$heights) == "null"   #rows that share the rest
  weights <- as.numeric(gt$heights)
  panel_row <- gt$layout$t[grepl("^panel", gt$layout$name)][1]
  if (is.na(panel_row) || !is_null[panel_row] || height <= fixed) {
    stop("pcp_axis_px() cannot measure the panel of this plot at this size.",
         call. = FALSE)
  }
  panel_in <- (height - fixed) * weights[panel_row] / sum(weights[is_null])

  #Pixels per unit of the y scale
  built <- ggplot2::ggplot_build(plot)
  layout <- tryCatch(built$layout, error = function(e) NULL)
  if (is.null(layout)) layout <- attr(built, "layout")
  y_range <- layout$panel_params[[1]]$y.range
  if (!is.numeric(y_range) || length(y_range) != 2L) {
    stop("pcp_axis_px() cannot read the y range of this plot.", call. = FALSE)
  }
  panel_in * dpi / diff(y_range)
}

#' @rdname pcp_axis_px
#' @export
pcp_px <- function(n = 1, height = 4, dpi = 96, plot = NULL, width = 7,
                   axis_px = NULL) {
  stopifnot(is.numeric(n), length(n) == 1, n >= 0)
  if (is.null(axis_px)) {
    axis_px <- pcp_axis_px(height = height, dpi = dpi, plot = plot,
                           width = width)
  }
  stopifnot(is.numeric(axis_px), length(axis_px) == 1, axis_px > 0)
  n / axis_px
}
