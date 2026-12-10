#Tests for pcp_spread_ties() against Chapter 3, "Resolution-Anchored Tie-Breaking"
#The six steps, the three propositions, the reports, the cue, and the options beyond them
#Sections that need ggplot2, png, ggforce, ggpcp, palmerpenguins or GGally skip without them
#Run from the directory that holds pcp_spread_ties.R, or from the project of the vignette
#The same checks are in tests/testthat/ for the package
#
#Tests 1-6    the algorithm, Steps 1 to 6
#Tests 7-9    direction and sequential processing
#Tests 10-11  the interface and the metadata
#Tests 12-13  the three propositions, on every axis and in every mode
#Tests 14-15  the spacing argument, and pixels (15b: a rendered PNG)
#Tests 16-17  the resolution argument, and the reports
#Test  18     the two warnings
#Tests 19-20  the cue: boxes and labels
#Tests 21-24  beyond Chapter 3: pushed bands, marked boxes
#Test  25     the numbers quoted in Chapters 3 and 4
#Test  26     facet_zoom_side()

library(dplyr)

#Pull in the functions
src <- "pcp_spread_ties.R"
if (!file.exists(src) && requireNamespace("here", quietly = TRUE)) {
  src <- here::here("comprehensive_exam/numerical_tie_attempts/pcp_spread_ties.R")
}
if (!file.exists(src)) stop("pcp_spread_ties.R not found: run from its directory.")
source(src)
src_dir <- dirname(src)

#A small harness: section() runs each test in an environment of its own, check() records
#one check, and needs() skips the rest of a section when a package is missing
n_checks <- 0
fails <- 0
check <- function(label, cond) {
  n_checks <<- n_checks + 1
  status <- if (isTRUE(cond)) "PASS" else { fails <<- fails + 1; "FAIL" }
  cat(sprintf("[%s] %s\n", status, label))
}
needs <- function(...) {
  pkgs <- c(...)
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0L) {
    stop(structure(class = c("skip_section", "condition"),
                   list(message = paste("needs", paste(missing, collapse = ", ")),
                        call = NULL)))
  }
}
section <- function(title, code) {
  cat(sprintf("\n-- %s\n", title))
  tryCatch(
    eval(substitute(code), new.env(parent = globalenv())),
    skip_section = function(c) cat(sprintf("[SKIP] %s\n", conditionMessage(c))),
    error = function(e) {
      fails <<- fails + 1
      cat(sprintf("[FAIL] error: %s\n", conditionMessage(e)))
    })
  invisible(NULL)
}


#Helpers

#Long data in the form of ggpcp from a matrix of scaled values
#levels, a matrix of the same shape in the units of the data, adds the pcp_level column
make_long <- function(W, classes = rep("numeric", ncol(W)), levels = NULL) {
  long <- tibble(pcp_id = rep(seq_len(nrow(W)), times = ncol(W)),
                 pcp_x = factor(rep(colnames(W), each = nrow(W)), levels = colnames(W)),
                 pcp_y = as.vector(W),
                 pcp_yend = pcp_y,
                 pcp_class = rep(classes, each = nrow(W)))
  if (!is.null(levels)) {
    long <- long %>%
      mutate(pcp_level = as.character(as.vector(levels)))
  }
  long
}

#The positions on one axis, in the order of pcp_id
getY <- function(d, ax) {
  d %>%
    filter(as.character(pcp_x) == ax) %>%
    arrange(pcp_id) %>%
    pull(pcp_y)
}

#The warnings of a call, without the deprecation warnings of the packages underneath
collect_warnings <- function(expr) {
  w <- character(0)
  withCallingHandlers(suppressMessages(expr), warning = function(c) {
    if (!inherits(c, "lifecycle_warning_deprecated")) w <<- c(w, conditionMessage(c))
    invokeRestart("muffleWarning") })
  w
}
#The messages of a call
collect_messages <- function(expr) {
  m <- character(0)
  withCallingHandlers(suppressWarnings(expr), message = function(c) {
    m <<- c(m, conditionMessage(c)); invokeRestart("muffleMessage") })
  m
}
fails_with <- function(expr) {
  inherits(tryCatch(suppressMessages(expr), error = function(e) e), "error")
}
#pcp_spread_ties() without the message about axes with no ties
spread <- function(...) suppressMessages(pcp_spread_ties(...))


#Fixtures

#The worked example of Chapter 3: B has tied groups at 0.70, 0.45 and 0.15 with 5, 3 and 2
#observations, delta_j = 0.25 and sigma = 0.9; A and C have no ties
set.seed(1)
we_B <- c(rep(0.70, 5), rep(0.45, 3), rep(0.15, 2))
we_A <- runif(10)
we_C <- runif(10)
we_long <- make_long(cbind(A = we_A, B = we_B, C = we_C))

#Untied values on a tied axis: B ties at 0.8, 0.5 and 0.2 (5, 3 and 2 observations)
#and has single values at 0.95 and 0.05; delta_j = 0.15, spacing 0.03375, ceiling 0.135
set.seed(2)
B <- c(rep(0.8, 5), rep(0.5, 3), rep(0.2, 2), 0.95, 0.05)
A <- runif(12)
C <- runif(12)
long <- make_long(cbind(A = A, B = B, C = C))

#Four gridded variables, 150 observations; D is zero-inflated, so its largest tie sits at the
#lower end of the axis, where the allocation is clamped and the ceiling binds
set.seed(42)
unit <- function(x) (x - min(x)) / (max(x) - min(x))
W2 <- cbind(A = unit(round(rnorm(150), 1)),
            B = unit(rpois(150, 3)),
            C = unit(round(runif(150), 1)),
            D = unit(rgeom(150, 0.3)))
long_big <- make_long(W2)
sig2 <- 0.8
#The reference axis A_j of each axis (NA: the first axis of the sweep)
ref_of <- list("from-right" = c(2, 3, 4, NA),
               "from-left"  = c(NA, 1, 2, 3),
               "from-both"  = c(2, NA, 2, 3))      #center = ceiling(4 / 2) = 2


#Reference layouts, computed a second way

#The layout of one axis from the equations of Chapter 3; y0 holds the scaled values
chapter_reference <- function(y0, sigma, spacing = NULL) {
  v <- sort(unique(y0)); k <- as.vector(table(y0)); tied <- k > 1
  delta <- min(diff(v))                                       #eq-resolution
  L <- pmax(0, v - delta / 2); U <- pmin(1, v + delta / 2)    #Step 3
  S <- U - L
  d <- if (is.null(spacing)) sigma * delta / (max(k) - 1) else spacing  #eq-common
  h <- ifelse(tied, pmin((k - 1) * d, sigma * S), 0)          #eq-height
  lo <- ifelse(tied, L + (S - h) / 2, v)                      #eq-margins, eq-inner
  list(v = v, k = k, tied = tied, delta = delta, L = L, U = U, S = S, d = d,
       h = h, lo = lo, hi = lo + h,
       at_ceiling = tied & (k - 1) * d > sigma * S * (1 + 1e-9))
}

#The six steps and the three propositions on every axis of a layout
#W: scaled values before spreading; r: pcp_spread_ties() on make_long(W); ref: A_j of each axis
check_chapter <- function(W, r, sigma, ref, spacing = NULL) {
  eps  <- 1e-12
  t2   <- attr(r, "pcp_ties")
  axm  <- attr(r, "pcp_axes")
  Yadj <- sapply(colnames(W), function(ax) getY(r, ax))
  ok <- c(steps = TRUE, meta = TRUE, order = TRUE, displacement = TRUE,
          centered = TRUE, gap = TRUE, crossing = TRUE, frequency = TRUE)
  also <- function(name, cond) ok[name] <<- ok[[name]] && isTRUE(cond)

  for (j in seq_len(ncol(W))) {
    ax <- colnames(W)[j]
    y0 <- W[, ax]; y1 <- Yadj[, ax]
    ta <- t2 %>% filter(pcp_x == ax)
    ex <- chapter_reference(y0, sigma, spacing)
    m  <- length(ex$v)
    tt <- ex$tied
    lo <- as.vector(tapply(y1, y0, min)); hi <- as.vector(tapply(y1, y0, max))
    unclamped <- ex$S > ex$delta - 1e-10

    #Steps 1 to 6: untied observations stay (Step 2), and the m-th observation of a band
    #is at L + S- + (m - 1) * Delta (eq-assign)
    also("steps", isTRUE(all.equal(lo, ex$lo)) && isTRUE(all.equal(hi, ex$hi)) &&
           identical(y1[y0 %in% ex$v[!tt]], y0[y0 %in% ex$v[!tt]]))
    also("steps", all(vapply(which(tt), function(i) {
      inside <- sort(y1[y0 == ex$v[i]])
      isTRUE(all.equal(inside, ex$lo[i] +
                         (seq_len(ex$k[i]) - 1) * ex$h[i] / (ex$k[i] - 1)))
    }, logical(1))))

    #The metadata records the same quantities
    also("meta", isTRUE(all.equal(ta$value, ex$v[tt])) &&
           identical(ta$n, as.integer(ex$k[tt])) &&
           isTRUE(all.equal(ta$ymin, ex$L[tt])) &&
           isTRUE(all.equal(ta$ymax, ex$U[tt])) &&
           isTRUE(all.equal(ta$inner_min, ex$lo[tt])) &&
           isTRUE(all.equal(ta$inner_max, ex$hi[tt])) &&
           isTRUE(all.equal(ta$spacing, (ex$h / (ex$k - 1))[tt])) &&
           identical(ta$capped, ex$at_ceiling[tt]) &&
           !any(ta$pushed) && all(ta$band_shift == 0))
    am <- axm %>% filter(pcp_x == ax)
    also("meta", nrow(am) == 1 && isTRUE(all.equal(am$delta, ex$delta)) &&
           isTRUE(all.equal(am$spacing, ex$d)) && am$values == m &&
           am$ties == sum(tt) && am$k_max == max(ex$k) &&
           isTRUE(all.equal(am$gap, min((lo[-1] - hi[-m])[tt[-1] | tt[-m]]))))

    #Metric preservation (i): values keep their order
    also("order", all(lo[-1] > hi[-m]))

    #(ii): every observation moves less than half the resolution, and away from the axis
    #ends at most half the height of its band
    i_of <- match(y0, ex$v)
    also("displacement", all(abs(y1 - y0) < ex$delta / 2) &&
           all(abs(y1 - y0)[unclamped[i_of]] <=
                 (ex$h[i_of] / 2)[unclamped[i_of]] + eps) &&
           all(ex$h[unclamped] <= sigma * ex$delta + eps))

    #(iii): away from the axis ends a band is centered at its value
    also("centered", isTRUE(all.equal(((lo + hi) / 2)[tt & unclamped],
                                      ex$v[tt & unclamped])))

    #(iv): the gap between two bands is at least the two margins, never less than
    #(1 - sigma) * (S(v) + S(v')) / 2, and positive
    pair    <- tt[-1] & tt[-m]
    gaps    <- lo[-1] - hi[-m]
    margin  <- (ex$S - ex$h) / 2
    also("gap", all(gaps > 0) &&
           all(gaps[pair] >= (margin[-1] + margin[-m])[pair] - eps) &&
           all((margin[-1] + margin[-m])[pair] >=
                 ((1 - sigma) * (ex$S[-1] + ex$S[-m]) / 2)[pair] - eps))

    #No within-band crossings: a band follows the reference axis strictly, the first
    #axis of the sweep follows input order
    a <- ref[j]
    for (i in which(tt)) {
      members <- which(y0 == ex$v[i])
      by_pos  <- members[order(y1[members])]
      also("crossing", if (is.na(a)) all(diff(by_pos) > 0)
           else all(diff(Yadj[by_pos, a]) > 0))
    }

    #Height orders frequency where the allocation is not clamped: more observations, a band
    #at least as tall and a spacing at most as wide; below the ceiling, equal spacing and
    #heights in the ratio (k - 1) / (k' - 1)
    un <- which(tt & unclamped)
    dl <- ex$h / (ex$k - 1)
    for (a_ in un) for (b_ in un) {
      if (ex$k[a_] >= ex$k[b_]) next
      also("frequency", ex$h[a_] <= ex$h[b_] + eps && dl[a_] >= dl[b_] - eps)
      if ((ex$k[b_] - 1) * ex$d <= sigma * ex$delta * (1 + 1e-9)) {
        also("frequency", isTRUE(all.equal(dl[c(a_, b_)], rep(ex$d, 2))) &&
               isTRUE(all.equal(ex$h[a_] / ex$h[b_],
                                (ex$k[a_] - 1) / (ex$k[b_] - 1))))
      }
    }
    if (is.null(spacing)) also("frequency", !any(ex$at_ceiling[un]))
  }
  ok
}
chapter_labels <- c(
  steps        = "Steps 1 to 6, the layout of the equations",
  meta         = "the metadata records the layout",
  order        = "metric preservation (i), values keep their order",
  displacement = "metric preservation (ii), displacement below delta_j / 2",
  centered     = "metric preservation (iii), bands centered at their values",
  gap          = "metric preservation (iv), the gap between bands",
  crossing     = "no within-band crossings",
  frequency    = "height orders frequency")

#The layout of one axis under crowding = "push", from the closed form of the cumulative rule
#With below the room that the values below take when stacked:
#start = cummax(alone - below) + below, then held under the top
push_reference <- function(y0, sigma, spacing = NULL) {
  v <- sort(unique(y0)); k <- as.vector(table(y0)); tied <- k > 1
  m <- length(v)
  delta <- min(diff(v))
  L <- pmax(0, v - delta / 2); U <- pmin(1, v + delta / 2); S <- U - L
  gaps <- (1 - sigma) * (S[-m] + S[-1]) / 2
  asked <- if (is.null(spacing)) sigma * delta / (max(k) - 1) else spacing
  fit <- (1 - sum(gaps)) / sum(k - 1)
  d <- min(asked, fit)
  h <- (k - 1) * d
  alone <- pmax(0, pmin(ifelse(tied, (L + U) / 2, v) - h / 2, 1 - h))
  below <- c(0, cumsum(h[-m] + gaps))
  start <- cummax(alone - below) + below
  start <- pmin(start, 1 - h[m] - below[m] + below)
  list(v = v, k = k, tied = tied, start = start, end = start + h, alone = alone,
       d = d, gaps = gaps, full = asked > fit * (1 + 1e-9))
}

#The rules of crowding = "push", and what is left of the propositions, on every axis
check_push <- function(W, r, sigma, ref, spacing = NULL) {
  eps  <- 1e-9
  t2   <- attr(r, "pcp_ties")
  Yadj <- sapply(colnames(W), function(ax) getY(r, ax))
  ok <- c(reference = TRUE, height = TRUE, gap = TRUE, order = TRUE,
          place = TRUE, crossing = TRUE, taller = TRUE, meta = TRUE)
  also <- function(name, cond) ok[name] <<- ok[[name]] && isTRUE(cond)

  for (j in seq_len(ncol(W))) {
    ax <- colnames(W)[j]
    y0 <- W[, ax]; y1 <- Yadj[, ax]
    ta <- t2 %>% filter(pcp_x == ax)
    ex <- push_reference(y0, sigma, spacing)
    m  <- length(ex$v)
    lo <- as.vector(tapply(y1, y0, min)); hi <- as.vector(tapply(y1, y0, max))
    tt <- ex$tied

    #The layout of the closed form, and it stays on the axis
    also("reference", isTRUE(all.equal(lo, ex$start)) &&
           isTRUE(all.equal(hi, ex$end)) && all(y1 >= -eps) && all(y1 <= 1 + eps))

    #Equal steps inside a band, one spacing on the axis, every band as tall as its count
    also("height", all(vapply(seq_len(m), function(i) {
      inside <- sort(y1[y0 == ex$v[i]])
      isTRUE(all.equal(inside, seq(lo[i], hi[i], length.out = ex$k[i])))
    }, logical(1))))
    also("height", isTRUE(all.equal(ta$spacing, rep(ex$d, nrow(ta)))) &&
           isTRUE(all.equal(ta$inner_max - ta$inner_min, (ta$n - 1) * ex$d)))

    #The gap of Step 4 between neighbors, and the cumulative rule: a value starts at its
    #place or just above the value below, unless it is held under the top of the axis
    also("gap", all(lo[-1] - hi[-m] >= ex$gaps - eps))
    up   <- pmax(ex$alone[-1], hi[-m] + ex$gaps)
    held <- lo[-1] < up - eps
    stacked_to_top <- rev(cumsum(rev(c(abs(lo[-1] - hi[-m] - ex$gaps) < eps, TRUE))) ==
                            seq_len(m))
    also("gap", all(lo[-1] <= up + eps) &&
           (!any(held) || (abs(hi[m] - 1) < eps && all(stacked_to_top[-1][held]))))

    #Values keep their order, and a value that is not pushed keeps its place
    also("order", all(lo[-1] > hi[-m]))
    also("place", isTRUE(all.equal(lo[abs(lo - ex$alone) < eps],
                                   ex$alone[abs(lo - ex$alone) < eps])))

    #No crossing inside a band on the side of the reference axis
    a <- ref[j]
    for (i in which(tt)) {
      members <- which(y0 == ex$v[i])
      by_pos  <- members[order(y1[members])]
      also("crossing", if (is.na(a)) all(diff(by_pos) > 0)
           else all(diff(Yadj[by_pos, a]) > 0))
    }

    #A taller band holds more observations, for every band
    H <- ta$inner_max - ta$inner_min
    also("taller", all(outer(H, H, "-")[outer(ta$n, ta$n, ">")] > 1e-10) &&
           all(abs(outer(H, H, "-")[outer(ta$n, ta$n, "==")]) < 1e-10))

    #The metadata, and the gap of the axis as it is drawn
    also("meta", isTRUE(all.equal(ta$value, ex$v[tt])) &&
           identical(ta$n, as.integer(ex$k[tt])) &&
           isTRUE(all.equal(ta$inner_min, lo[tt])) &&
           isTRUE(all.equal(ta$band_shift, (lo - ex$alone)[tt])) &&
           identical(ta$pushed, abs(ta$band_shift) > 1e-12) &&
           identical(ta$capped, rep(ex$full, nrow(ta))))
    fa <- attr(r, "pcp_axes") %>% filter(pcp_x == ax)
    also("meta", isTRUE(all.equal(fa$gap, min((lo[-1] - hi[-m])[tt[-1] | tt[-m]]))) &&
           isTRUE(all.equal(fa$spacing, ex$d)))
  }
  ok
}
push_labels <- c(
  reference = "the layout of the closed form, on the axis",
  height    = "one spacing per axis and every band as tall as its count",
  gap       = "the gap of Step 4 and the cumulative rule",
  order     = "values keep their order",
  place     = "a value that is not pushed keeps its place",
  crossing  = "no within-band crossings",
  taller    = "a taller band holds more observations, for every band",
  meta      = "the metadata records band, shift and full axis")


#The algorithm (Chapter 3, "The Algorithm")

section("Test 1: Steps 1 to 6 on the worked example of Chapter 3", {
  res  <- spread(we_long, method = "from-right", sigma = 0.9)
  Badj <- getY(res, "B")
  tb   <- attr(res, "pcp_ties")
  ax   <- attr(res, "pcp_axes")
  d    <- 0.9 * 0.25 / 4

  check("Step 1: delta_j = 0.25, the smallest gap between distinct values",
        isTRUE(all.equal(ax$delta[ax$pcp_x == "B"], 0.25)))
  check("Step 2: three tied values on B, with 2, 3 and 5 observations",
        nrow(tb) == 3 && all(tb$pcp_x == "B") && identical(tb$n, c(2L, 3L, 5L)) &&
          isTRUE(all.equal(tb$value, c(0.15, 0.45, 0.70))))
  check("Step 3: every tied value has the same allocation, S(v) = delta_j",
        isTRUE(all.equal(tb$ymax - tb$ymin, rep(0.25, 3))) &&
          isTRUE(all.equal((tb$ymin + tb$ymax) / 2, tb$value)))
  check("Step 4: the common spacing is 0.9 * 0.25 / 4 = 0.05625 (eq-common)",
        isTRUE(all.equal(ax$spacing[ax$pcp_x == "B"], 0.05625)) &&
          isTRUE(all.equal(tb$spacing, rep(0.05625, 3))))
  check("Step 4: the bands have heights 0.05625, 0.1125 and 0.225 (eq-height)",
        isTRUE(all.equal(tb$inner_max - tb$inner_min, c(0.05625, 0.1125, 0.225))))
  check("the band of five fills the share sigma, the band of three half of that, the band of two a quarter",
        isTRUE(all.equal((tb$inner_max - tb$inner_min) / (0.9 * 0.25),
                         c(0.25, 0.5, 1))) && !any(tb$capped))
  check("Step 4: each band is centered in its allocation, with equal margins",
        isTRUE(all.equal(tb$inner_min - tb$ymin, tb$ymax - tb$inner_max)) &&
          isTRUE(all.equal((tb$inner_min + tb$inner_max) / 2, tb$value)))

  for (v in c(0.70, 0.45, 0.15)) {
    idx <- which(we_B == v); band <- Badj[idx]; k <- length(idx)
    check(sprintf("v = %.2f: the band is [v - (k-1)d/2, v + (k-1)d/2]", v),
          isTRUE(all.equal(range(band), c(v - (k - 1) * d / 2, v + (k - 1) * d / 2))))
    check(sprintf("v = %.2f: Step 6, observations at the common spacing", v),
          isTRUE(all.equal(diff(sort(band)), rep(d, k - 1))))
    check(sprintf("v = %.2f: Step 5, the order in the band is the order on C", v),
          all(order(band) == order(we_C[idx])))
  }
  check("the axes without ties are unchanged",
        identical(getY(res, "A"), we_A) && identical(getY(res, "C"), we_C))
  check("pcp_yend mirrors pcp_y", isTRUE(all.equal(res$pcp_y, res$pcp_yend)))
})

section("Test 2: untied observations are never moved (Step 2)", {
  res  <- spread(long, method = "from-right", sigma = 0.9)
  Badj <- getY(res, "B")
  d    <- 0.9 * 0.15 / 4
  check("untied values on a tied axis keep their positions exactly",
        identical(Badj[B %in% c(0.95, 0.05)], c(0.95, 0.05)))
  h <- sapply(c(0.8, 0.5, 0.2), function(v) diff(range(Badj[B == v])))
  check("the bands have heights 4d, 2d and d at d = 0.03375",
        isTRUE(all.equal(h, c(4, 2, 1) * d)))
  b08 <- range(Badj[B == 0.8]); b05 <- range(Badj[B == 0.5])
  check("the gap between the bands at 0.5 and 0.8 is 0.3 - 3d",
        isTRUE(all.equal(b08[1] - b05[2], 0.3 - 3 * d)))
  check("the gap to an untied value is measured from its point",
        isTRUE(all.equal(attr(res, "pcp_axes")$gap[2], 0.95 - (0.8 + 2 * d))))
})

section("Test 3: one spacing per axis, heights in the ratio of k - 1 (Step 4)", {
  #A value shared by four and a value shared by eight: one spacing, and the band of eight
  #is the taller, in the ratio 7 : 3
  y <- c(rep(0.3, 4), rep(0.6, 8), 0, 1, 0.5)
  r <- spread_one_axis(y, sigma = 0.9)
  h <- r$ties$inner_max - r$ties$inner_min
  check("ties of 4 and 8 are drawn at the same spacing",
        isTRUE(all.equal(r$ties$spacing, rep(0.9 * 0.1 / 7, 2))) &&
          isTRUE(all.equal(r$spacing, 0.9 * 0.1 / 7)))
  check("the band of eight is the taller, in the ratio 7 : 3",
        isTRUE(all.equal(h[2] / h[1], 7 / 3)) && isTRUE(all.equal(h[2], 0.9 * 0.1)))
  check("the largest tie sets the spacing", r$k_max == 8 && r$setter == 2)
})

section("Test 4: the ends of the axis (Steps 3 and 4)", {
  #(a) The only tie is at v = 0, with delta = 0.5: its allocation is clamped to [0, 0.25],
  #and the spacing 0.45 asks for more than the ceiling 0.225, so the band stops there
  Wb <- cbind(A = c(.1, .9, .5), B = c(0, 0, 0.5))
  rb <- spread(make_long(Wb), method = "from-right", sigma = 0.9)
  tb <- attr(rb, "pcp_ties")
  check("a tie at 0: allocation [0, delta/2], S(v) = delta_j / 2",
        isTRUE(all.equal(c(tb$ymin, tb$ymax), c(0, 0.25))))
  check("a tie at 0: the band is at the ceiling and centered in the allocation",
        isTRUE(all.equal(range(getY(rb, "B")[1:2]), c(0.0125, 0.2375))) &&
          tb$capped && isTRUE(all.equal(tb$spacing, 0.225)))
  check("a tie at 0 stays within the unit interval", all(getY(rb, "B") >= 0))

  #(b) A pair at 0 beside a tie of 4 at 0.5: d = 0.9 * 0.5 / 3 = 0.15, and the pair has a
  #band of height d, centered in [0, 0.25]
  We <- cbind(A = (1:7) / 7, B = c(0, 0, 0.5, 0.5, 0.5, 0.5, 1))
  Be <- getY(spread(make_long(We), method = "from-right", sigma = 0.9), "B")
  check("a small tie at 0 is centered in its clamped allocation",
        isTRUE(all.equal(range(Be[1:2]), c(0.05, 0.20))))
  check("the interior tie sets the spacing and is centered at its value",
        isTRUE(all.equal(range(Be[3:6]), c(0.5 - 0.225, 0.5 + 0.225))) &&
          isTRUE(all.equal(diff(sort(Be[3:6])), rep(0.15, 3))))

  #(c) The largest tie at the upper end, three at 1 beside a pair at 0.5: d = 0.225, the
  #tie of three is cut off at the ceiling 0.225, and its observations are closer than d
  Wu <- cbind(A = (1:6) / 6, B = c(1, 1, 1, 0.5, 0.5, 0))
  ru <- spread(make_long(Wu), method = "from-right", sigma = 0.9)
  tu <- attr(ru, "pcp_ties")                         #rows: v = 0.5, 1
  check("the largest tie at 1 is cut off at the ceiling sigma * S(v)",
        isTRUE(all.equal(range(getY(ru, "B")[1:3]), c(0.7625, 0.9875))) &&
          identical(tu$capped, c(FALSE, TRUE)))
  check("a band at the ceiling has Delta(v) = sigma * S(v) / (k - 1) < d_j",
        isTRUE(all.equal(tu$spacing, c(0.225, 0.1125))) &&
          isTRUE(all.equal(attr(ru, "pcp_axes")$spacing[2], 0.225)))

  #(d) Height orders frequency only away from the ends: a tie of three at 0 is half as tall
  #as a tie of three at 0.5
  Wq <- cbind(A = (1:7) / 7, B = c(0, 0, 0, 0.5, 0.5, 0.5, 1))
  Bq <- getY(spread(make_long(Wq), method = "from-right", sigma = 0.9), "B")
  check("a tie of 3 at 0 is half as tall as a tie of 3 at 0.5",
        isTRUE(all.equal(diff(range(Bq[1:3])), 0.225)) &&
          isTRUE(all.equal(diff(range(Bq[4:6])), 0.45)))

  #(e) An axis with two values: both allocations are clamped, and the gap comes down to
  #(1 - sigma) * delta_j / 2 = 0.05
  W2v <- cbind(A = (1:5) / 5, B = c(0, 0, 0, 1, 1))
  B2v <- getY(spread(make_long(W2v), method = "from-right", sigma = 0.9), "B")
  check("two-value axis: bands [0.025, 0.475] and [0.525, 0.975]",
        isTRUE(all.equal(range(B2v[1:3]), c(0.025, 0.475))) &&
          isTRUE(all.equal(range(B2v[4:5]), c(0.525, 0.975))))
  check("two-value axis: the gap is (1 - sigma) * delta_j / 2",
        isTRUE(all.equal(min(B2v[4:5]) - max(B2v[1:3]), 0.05)))
})

section("Test 5: a scaling that leaves the unit interval", {
  #Allocations are clamped at the range of the values, not at 0 and 1
  Wr <- cbind(A = (1:6) / 6, B = c(10, 10, 12, 12, 12, 15))   #delta = 2
  Br <- getY(spread(make_long(Wr), method = "from-right", sigma = 0.9), "B")
  check("values outside [0, 1]: bands centered at their values, d = 0.9",
        isTRUE(all.equal(range(Br[1:2]), c(10 - 0.45, 10 + 0.45))) &&
          isTRUE(all.equal(range(Br[3:5]), c(12 - 0.9, 12 + 0.9))))
  r <- spread_one_axis(c(-1, -1, 0, 2), sigma = 0.9)          #delta = 1
  check("a tie at the lower end of such an axis is clamped there",
        isTRUE(all.equal(c(r$ties$ymin, r$ties$ymax), c(-1, -0.5))) &&
          isTRUE(all.equal(c(r$ties$inner_min, r$ties$inner_max), c(-0.975, -0.525))))
})

section("Test 6: the tolerance, and an axis with a single value", {
  Wt <- cbind(A = c(.1, .9, .5), B = c(0.3, 0.3 + 1e-14, 0.7))
  Bt <- getY(spread(make_long(Wt), method = "from-right", tol = 1e-10), "B")
  check("values within the tolerance form one tie and are spread",
        Bt[1] != Bt[2] && abs(mean(Bt[1:2]) - 0.3) < 1e-9)
  Bt0 <- getY(spread(make_long(Wt), method = "from-right", tol = 1e-16), "B")
  check("values further apart than the tolerance stay distinct",
        identical(Bt0, unname(Wt[, "B"])))

  Ws <- cbind(A = c(.1, .9), B = c(0.5, 0.5))
  w  <- collect_warnings(rs <- spread(make_long(Ws), method = "from-right"))
  check("single-value axis: the resolution is undefined, a warning is issued",
        length(w) == 1 && grepl("single unique value", w))
  check("single-value axis: the tied observations stay at their value",
        identical(getY(rs, "B"), c(0.5, 0.5)) && nrow(attr(rs, "pcp_ties")) == 0)
})


#Direction and sequential processing

section("Test 7: from-left sorts against the left neighbor", {
  res_l  <- spread(long, method = "from-left", sigma = 0.9)
  Badj_l <- getY(res_l, "B")
  ok <- TRUE
  for (v in c(0.8, 0.5, 0.2)) {
    idx <- which(B == v)
    ok <- ok && all(order(Badj_l[idx]) == order(A[idx]))
  }
  check("from-left: the order in each band is the order on A", ok)
  res_r <- spread(long, method = "from-right", sigma = 0.9)
  check("the direction changes the order within the bands, not the bands",
        isTRUE(all.equal(attr(res_l, "pcp_ties")[, 1:9], attr(res_r, "pcp_ties")[, 1:9])) &&
          !isTRUE(all.equal(Badj_l, getY(res_r, "B"))))
})

section("Test 8: the initial axis, and sequential keys", {
  #Ties on both B and C. From the right, C is the first axis and is spread in input order,
  #not by its left neighbor; B is then sorted by the adjusted positions on C
  B2 <- c(rep(0.5, 4), 0.1, 0.9)
  C2 <- c(rep(0.4, 4), 0.2, 0.8)
  A2 <- c(0.9, 0.1, 0.7, 0.3, 0.5, 0.6)   #would give a different order
  long2 <- make_long(cbind(A = A2, B = B2, C = C2))
  idx <- 1:4
  res2 <- spread(long2, method = "from-right", sigma = 0.9)
  B2a <- getY(res2, "B"); C2a <- getY(res2, "C")
  check("the initial axis (C) is spread in input order, not by its neighbor",
        all(order(C2a[idx]) == 1:4) && !all(order(C2a[idx]) == order(A2[idx])))
  check("sequential keys: B is ordered by the adjusted positions on C",
        all(order(B2a[idx]) == order(C2a[idx])))

  #The same data from the left: A is the first axis and has no ties, B sorts against A,
  #and C against the adjusted B
  res2l <- spread(long2, method = "from-left", sigma = 0.9)
  B2l <- getY(res2l, "B"); C2l <- getY(res2l, "C")
  check("from-left: B references A; C references the adjusted B",
        all(order(B2l[idx]) == order(A2[idx])) &&
          all(order(C2l[idx]) == order(B2l[idx])))
})

section("Test 9: from-both, center and center_reference", {
  B3 <- c(rep(0.5, 4), 0.1, 0.9)
  A3 <- c(rep(0.3, 4), 0.6, 0.9)
  C3 <- c(rep(0.4, 4), 0.2, 0.8)
  long3 <- make_long(cbind(A = A3, B = B3, C = C3))
  idx <- 1:4

  #With three axes the center defaults to the middle one, B
  fb <- spread(long3, method = "from-both", sigma = 0.9)
  A3a <- getY(fb, "A"); B3a <- getY(fb, "B"); C3a <- getY(fb, "C")
  check("from-both: the center axis (B) is spread in input order",
        all(order(B3a[idx]) == 1:4))
  check("from-both: both sides reference the adjusted positions of the center",
        all(order(A3a[idx]) == order(B3a[idx])) &&
          all(order(C3a[idx]) == order(B3a[idx])))

  fb2 <- spread(long3, method = "from-both", center = "A")
  A3b <- getY(fb2, "A"); B3b <- getY(fb2, "B"); C3b <- getY(fb2, "C")
  check("from-both with center = 'A' reduces to from-left",
        all(order(A3b[idx]) == 1:4) &&
          all(order(B3b[idx]) == order(A3b[idx])) &&
          all(order(C3b[idx]) == order(B3b[idx])) &&
          isTRUE(all.equal(fb2$pcp_y, spread(long3, method = "from-left")$pcp_y)))
  check("center can be given as an index",
        isTRUE(all.equal(spread(long3, method = "from-both", center = 1)$pcp_y,
                         fb2$pcp_y)))

  #center_reference: the center follows the current positions of one neighbor, which has
  #not been processed yet
  C3u <- c(0.41, 0.44, 0.42, 0.43, 0.2, 0.8)          #no ties on C
  long3u <- make_long(cbind(A = A3, B = B3, C = C3u))
  fb3 <- spread(long3u, method = "from-both", center = "B", center_reference = "C")
  check("center_reference seeds the center from the nominated neighbor",
        all(order(getY(fb3, "B")[idx]) == order(C3u[idx])))
  check("center_reference must be adjacent to the center; center must exist",
        fails_with(spread(make_long(cbind(A = A3, B = B3, C = C3, D = C3)),
                          method = "from-both", center = "A",
                          center_reference = "C")) &&
          fails_with(spread(long3, method = "from-both", center = "Z")) &&
          fails_with(spread(long3, method = "from-both", center = 7)))
})


#The interface and the metadata

section("Test 10: the columns it needs, factor axes, vars, sigma", {
  check("a missing column gives an informative error",
        fails_with(pcp_spread_ties(select(long, pcp_id, pcp_x, pcp_y))) &&
          grepl("pcp_select\\(\\)",
                tryCatch(pcp_spread_ties(select(long, pcp_id, pcp_x, pcp_y)),
                         error = function(e) conditionMessage(e))))
  check("method must be one of the three directions",
        fails_with(pcp_spread_ties(long, method = "sideways")))

  Wm <- cbind(num1 = c(0.5, 0.5, 0.5, 1, 0), fac = c(.2, .4, .4, .8, 1),
              num2 = c(0.25, 0.25, 0.75, 0.75, 0.1))
  lm_ <- make_long(Wm, classes = c("numeric", "factor", "numeric"))
  res3 <- spread(lm_, method = "from-right")
  check("factor axes are left untouched, ties and all",
        identical(getY(res3, "fac"), unname(Wm[, "fac"])) &&
          !("fac" %in% attr(res3, "pcp_axes")$pcp_x))
  res4 <- spread(lm_, method = "from-right", vars = "num1")
  check("vars: only the selected axis is spread",
        !isTRUE(all.equal(getY(res4, "num1"), unname(Wm[, "num1"]))) &&
          identical(getY(res4, "num2"), unname(Wm[, "num2"])) &&
          identical(attr(res4, "pcp_axes")$pcp_x, "num1"))
  check("vars takes a tidyselect specification",
        identical(spread(lm_, vars = tidyselect::starts_with("num"))$pcp_y,
                  res3$pcp_y) &&
          identical(spread(lm_, vars = num2)$pcp_y,
                    spread(lm_, vars = "num2")$pcp_y))
  res5 <- spread(lm_, vars = "fac")
  check("vars that selects no numerical axis changes nothing",
        identical(res5$pcp_y, lm_$pcp_y) && nrow(attr(res5, "pcp_ties")) == 0 &&
          nrow(attr(res5, "pcp_axes")) == 0)

  check("sigma = 1 is rejected: a band never fills its allocation",
        fails_with(pcp_spread_ties(long, sigma = 1)))
  check("sigma outside (0, 1) is rejected",
        fails_with(pcp_spread_ties(long, sigma = 0)) &&
          fails_with(pcp_spread_ties(long, sigma = 1.2)) &&
          fails_with(pcp_spread_ties(long, sigma = c(0.5, 0.9))) &&
          fails_with(pcp_spread_ties(long, sigma = NA_real_)))
  res_s <- spread(long, method = "from-right", sigma = 0.5)
  res_9 <- spread(long, method = "from-right", sigma = 0.9)
  check("band heights scale linearly with sigma",
        isTRUE(all.equal(diff(range(getY(res_s, "B")[B == 0.8])) /
                           diff(range(getY(res_9, "B")[B == 0.8])), 0.5 / 0.9)))
  check("tie_spread() is pcp_spread_ties() under the name of the method",
        identical(tie_spread, pcp_spread_ties))

  #pcp_arrange_unified() passes every argument on; without factor axes it is pcp_spread_ties()
  lv <- make_long(cbind(A = A, B = B, C = B[12:1]), levels = cbind(A, B * 20, B[12:1]))
  same <- function(...) {
    identical(suppressWarnings(suppressMessages(pcp_arrange_unified(lv, ...)))$pcp_y,
              suppressWarnings(spread(lv, ...))$pcp_y)
  }
  check("pcp_arrange_unified() passes sigma, spacing, resolution, vars and tol on",
        same() && same(sigma = 0.5) && same(spacing = 0.01) &&
          same(resolution = c(B = 6)) && same(vars = "C") && same(tol = 0.2) &&
          !identical(spread(lv, tol = 0.2)$pcp_y, spread(lv)$pcp_y))
  check("pcp_arrange_unified() passes method, center and center_reference on",
        same(method = "from-left") && same(method = "from-both", center = "C") &&
          same(method = "from-both", center = "B", center_reference = "A") &&
          identical(suppressMessages(pcp_arrange_unified(lv, method = "from-both-keep"))$pcp_y,
                    spread(lv, method = "from-both")$pcp_y))
  w_u <- collect_warnings(pcp_arrange_unified(lv, sigma = 0.999, min_gap = 0.2))
  check("pcp_arrange_unified() passes the thresholds on",
        length(w_u) == 1 && grepl("min_gap = 0.2", w_u) &&
          length(collect_warnings(pcp_arrange_unified(lv, spacing = 0.0005,
                                                      min_gap = 0, min_spacing = 0))) == 0 &&
          length(collect_warnings(pcp_arrange_unified(lv, spacing = 0.0005,
                                                      min_gap = 0))) == 1)
})

section("Test 11: the attributes pcp_ties and pcp_axes", {
  res <- spread(long, method = "from-right", sigma = 0.9)
  tb  <- attr(res, "pcp_ties")
  ax  <- attr(res, "pcp_axes")
  d   <- 0.9 * 0.15 / 4
  check("pcp_ties has the documented columns; level is NA without pcp_level",
        identical(names(tb), c("value", "level", "n", "ymin", "ymax", "inner_min",
                               "inner_max", "spacing", "capped", "pushed",
                               "band_shift", "congested", "pcp_x", "axis_index")) &&
          all(is.na(tb$level)))
  check("pcp_ties: value, multiplicity, allocation, interior region, spacing",
        isTRUE(all.equal(tb$value, c(0.2, 0.5, 0.8))) && identical(tb$n, c(2L, 3L, 5L)) &&
          isTRUE(all.equal(tb$ymax - tb$ymin, rep(0.15, 3))) &&
          isTRUE(all.equal(tb$inner_max - tb$inner_min, (tb$n - 1) * d)) &&
          isTRUE(all.equal(tb$spacing, rep(d, 3))) && all(tb$axis_index == 2))
  check("a plain call: no band at the ceiling, pushed or congested",
        !any(tb$capped) && !any(tb$pushed) && all(tb$band_shift == 0) &&
          !any(tb$congested))
  check("pcp_axes has one row for each spread axis, in the order of the axes",
        identical(names(ax), c("pcp_x", "axis_index", "resolution", "delta",
                               "values", "ties", "k_max", "spacing", "gap")) &&
          identical(ax$pcp_x, c("A", "B", "C")) && identical(ax$axis_index, 1:3))
  check("pcp_axes: resolution, values, ties, largest tie, common spacing",
        isTRUE(all.equal(ax$delta[2], 0.15)) && identical(ax$values, c(12L, 5L, 12L)) &&
          identical(ax$ties, c(0L, 3L, 0L)) && identical(ax$k_max, c(1L, 5L, 1L)) &&
          isTRUE(all.equal(ax$spacing[2], d)) && all(is.na(ax$spacing[c(1, 3)])) &&
          all(is.na(ax$resolution)))
  lv <- make_long(cbind(A = A, B = B, C = C),
                  levels = cbind(A * 10, B * 20 + 100, C))
  rl <- spread(lv, method = "from-right")
  check("with pcp_level: the tied value and the resolution in the units of the data",
        isTRUE(all.equal(attr(rl, "pcp_ties")$level, c(104, 110, 116))) &&
          isTRUE(all.equal(attr(rl, "pcp_axes")$resolution[2], 3)))
  check("data without pcp_yend are handled",
        identical(spread(select(long, -pcp_yend))$pcp_y, spread(long)$pcp_y))
})


#The three propositions (Chapter 3, "Properties of the Construction")

section("Test 12: the steps and the propositions, every axis, every mode", {
  check("setup: the largest tie on D is at the lower end of the axis",
        as.numeric(names(which.max(table(W2[, "D"])))) == 0)
  for (meth in names(ref_of)) {
    r   <- suppressWarnings(spread(long_big, method = meth, sigma = sig2))
    out <- check_chapter(W2, r, sig2, ref_of[[meth]])
    for (nm in names(out)) {
      check(sprintf("%s: %s", meth, chapter_labels[[nm]]), out[[nm]])
    }
  }
  tt <- attr(suppressWarnings(spread(long_big, sigma = sig2)), "pcp_ties")
  check("under the default spacing only a band at an end of the axis is cut off",
        identical(which(tt$capped), which(tt$pcp_x == "D" & tt$value == 0)))
  check("pcp_ties is in the order of the axes, whatever the direction of the sweep",
        identical(unique(tt$pcp_x), c("A", "B", "C", "D")) &&
          !is.unsorted(tt$axis_index))
})

section("Test 13: the propositions with the common spacing given", {
  #0.0005 is below the default of every axis, and no band reaches the ceiling; 0.004 is
  #above the default of three axes, whose largest bands are held at the ceiling
  for (sp in c(0.0005, 0.004)) {
    for (meth in names(ref_of)) {
      r   <- suppressWarnings(spread(long_big, method = meth, sigma = sig2,
                                     spacing = sp))
      out <- check_chapter(W2, r, sig2, ref_of[[meth]], spacing = sp)
      for (nm in names(out)) {
        check(sprintf("%s, spacing = %s: %s", meth, sp, chapter_labels[[nm]]),
              out[[nm]])
      }
    }
  }
  ties_at <- function(sp) {
    attr(suppressWarnings(spread(long_big, sigma = sig2, spacing = sp)), "pcp_ties")
  }
  small <- ties_at(0.0005); mixed <- ties_at(0.004); large <- ties_at(0.03)
  check("setup: no band at the ceiling at 0.0005",
        !any(small$capped))
  check("setup: at 0.004 bands at the ceiling and bands below it on A, B and D",
        all(tapply(mixed$capped, mixed$pcp_x,
                   function(z) any(z) && !all(z))[c("A", "B", "D")]))
  at_top <- large %>% filter(pcp_x == "C", capped, ymax - ymin > 0.09)
  check("bands at the ceiling are equally tall whatever their counts",
        nrow(at_top) >= 2 && length(unique(at_top$n)) >= 2 &&
          isTRUE(all.equal(at_top$inner_max - at_top$inner_min,
                           rep(sig2 * 0.1, nrow(at_top)))))
})


#The spacing argument (Step 4), and pixels

section("Test 14: spacing sets the common spacing directly", {
  #On B the resolution is 0.15, the default spacing 0.03375 and the ceiling 0.135
  ties_at <- function(sp, ...) {
    attr(spread(long, method = "from-right", sigma = 0.9, spacing = sp,
                min_gap = 0, min_spacing = 0, ...), "pcp_ties")
  }
  t01 <- ties_at(0.01)
  check("spacing = 0.01: bands of 2, 3 and 5 observations are 0.01, 0.02, 0.04 tall",
        isTRUE(all.equal(t01$inner_max - t01$inner_min, c(0.01, 0.02, 0.04))) &&
          isTRUE(all.equal(t01$spacing, rep(0.01, 3))) && !any(t01$capped))
  check("spacing = 0.01: every band is still centered at its value",
        isTRUE(all.equal((t01$inner_min + t01$inner_max) / 2, t01$value)))
  t05 <- ties_at(0.05)
  check("a spacing above the default holds the largest band at the ceiling",
        identical(t05$capped, c(FALSE, FALSE, TRUE)) &&
          isTRUE(all.equal(t05$inner_max - t05$inner_min, c(0.05, 0.10, 0.135))))
  check("a band at the ceiling has its observations closer than the spacing",
        isTRUE(all.equal(t05$spacing, c(0.05, 0.05, 0.135 / 4))))
  tInf <- ties_at(Inf)
  check("spacing = Inf holds every band at the ceiling",
        isTRUE(all.equal(tInf$inner_max - tInf$inner_min, rep(0.135, 3))) &&
          all(tInf$capped))
  check("spacing = NULL is the default of eq-common",
        isTRUE(all.equal(ties_at(NULL), ties_at(0.9 * 0.15 / 4))))
  check("the order within a band does not depend on the spacing",
        all(order(getY(spread(long, spacing = 0.01), "B")[B == 0.8]) ==
              order(C[B == 0.8])))

  check("spacing must be a single positive number or NULL",
        fails_with(pcp_spread_ties(long, spacing = 0)) &&
          fails_with(pcp_spread_ties(long, spacing = -1)) &&
          fails_with(pcp_spread_ties(long, spacing = c(0.1, 0.2))) &&
          fails_with(pcp_spread_ties(long, spacing = "1")))
  w1 <- collect_warnings(r1 <- pcp_spread_ties(long, spacing = 1, min_gap = 0))
  check("spacing = 1 warns: it is a fraction of the axis, not a number of pixels",
        length(w1) == 1 && grepl("fraction of the axis", w1) && grepl("pcp_px", w1))
  check("spacing = 1 is the whole axis: every band at its ceiling, as with Inf",
        isTRUE(all.equal(attr(r1, "pcp_ties")$inner_min, tInf$inner_min)))
  check("spacing = Inf does not warn",
        length(collect_warnings(pcp_spread_ties(long, spacing = Inf, min_gap = 0))) == 0)

  #The default spacing differs from axis to axis, so heights on different axes are not
  #comparable; a given spacing is the same on every axis
  Wx <- cbind(A = c(0.5, 0.5, 0.5, 0, 1, 0.25, 0.75),          #delta = 0.25
              B = c(0.4, 0.4, 0.4, 0, 1, 0.5, 0.6))            #delta = 0.1
  tx  <- attr(spread(make_long(Wx), min_gap = 0), "pcp_ties")
  txs <- attr(spread(make_long(Wx), spacing = 0.01, min_gap = 0), "pcp_ties")
  check("default: equal ties on two axes have bands of different heights",
        identical(tx$pcp_x, c("A", "B")) &&
          isTRUE(all.equal(tx$inner_max - tx$inner_min, 0.9 * c(0.25, 0.1))))
  check("a given spacing: equal ties on two axes have equal bands",
        isTRUE(all.equal(txs$inner_max - txs$inner_min, c(0.02, 0.02))))
})

section("Test 15: pixels, pcp_axis_px() and pcp_px()", {
  check("pcp_axis_px(): 80% of height * dpi without a plot",
        isTRUE(all.equal(pcp_axis_px(4, 96), 307.2)) &&
          isTRUE(all.equal(pcp_axis_px(height = 7, dpi = 300), 1680)))
  check("pcp_px(): n pixels as a fraction of the axis",
        isTRUE(all.equal(pcp_px(1), 1 / 307.2)) &&
          isTRUE(all.equal(pcp_px(2, height = 8, dpi = 96), 2 / 614.4)) &&
          isTRUE(all.equal(pcp_px(3, axis_px = 100), 0.03)) && pcp_px(0) == 0)
  check("pcp_px() and pcp_axis_px() reject what is not a size",
        fails_with(pcp_px(-1)) && fails_with(pcp_px(1, axis_px = 0)) &&
          fails_with(pcp_axis_px(height = 0)) && fails_with(pcp_axis_px(dpi = -96)))

  #An axis 100 px long, so 1 px is 0.01 of the axis
  px1 <- spread(long, method = "from-right", sigma = 0.9,
                spacing = pcp_px(1, axis_px = 100), min_gap = 0, min_spacing = 0)
  t1 <- attr(px1, "pcp_ties")
  check("spacing = pcp_px(1): bands of 2, 3 and 5 observations are 1, 2 and 4 px tall",
        isTRUE(all.equal(t1$inner_max - t1$inner_min, c(1, 2, 4) / 100)) &&
          !any(t1$capped))
  check("spacing = pcp_px(1): the observations of a tie are 1 px apart",
        isTRUE(all.equal(diff(sort(getY(px1, "B")[B == 0.8])), rep(0.01, 4))))
  t_big <- attr(spread(long, spacing = pcp_px(1, height = 8), min_gap = 0,
                       min_spacing = 0), "pcp_ties")
  check("a figure twice as tall: the same pixel is half as long on the axis",
        isTRUE(all.equal(t_big$spacing, rep(1 / 614.4, 3))))

  #The thresholds can be counted in pixels the same way
  Wg <- cbind(A = (1:8) / 8, B = c(0.5, 0.5, 0.5, 0.6, 0.6, 0.6, 0, 1))
  w2 <- collect_warnings(spread(make_long(Wg), sigma = 0.9,
                                min_gap = pcp_px(2, axis_px = 100)))
  w1 <- collect_warnings(spread(make_long(Wg), sigma = 0.9,
                                min_gap = pcp_px(1, axis_px = 100)))
  check("min_gap = pcp_px(2): a gap of 1 px is below it; pcp_px(1): it is not",
        length(w2) == 1 && grepl("B \\(0.01\\)", w2) && length(w1) == 0)

  needs("ggplot2")
  bare <- ggplot2::ggplot(tibble(x = c(0, 1), y = c(0.25, 0.75)),
                          ggplot2::aes(x, y)) +
    ggplot2::geom_hline(yintercept = c(0.25, 0.75), linewidth = 0.3) +
    ggplot2::theme_void() +
    ggplot2::theme(plot.margin = ggplot2::margin(0, 0, 0, 0))
  full <- bare + ggplot2::scale_y_continuous(limits = c(0, 1), expand = c(0, 0))
  check("pcp_axis_px(plot): a plot that is all panel spans height * dpi",
        isTRUE(all.equal(pcp_axis_px(2, 100, plot = full), 200)))
  wide <- bare + ggplot2::scale_y_continuous(limits = c(0, 1))   #5% expansion
  check("pcp_axis_px(plot): the default 5% expansion of the y scale is counted",
        isTRUE(all.equal(pcp_axis_px(2, 100, plot = wide), 200 / 1.1)))
  check("pcp_px(plot) is one pixel of the measured axis",
        isTRUE(all.equal(pcp_px(1, 2, 100, plot = wide), 1.1 / 200)))
  devices_before <- grDevices::dev.list()
  invisible(pcp_axis_px(2, 100, plot = full))
  check("pcp_axis_px(plot) leaves the graphics devices as they were",
        identical(grDevices::dev.list(), devices_before))
  titled <- full + ggplot2::theme_grey() + ggplot2::labs(title = "A title")
  check("pcp_axis_px(plot): titles and axes shorten the axis",
        pcp_axis_px(2, 100, plot = titled) < 200)

})

#Not in the package tests: png is not among the packages ggpcp suggests
section("Test 15b: a rendered PNG agrees with pcp_axis_px()", {
  needs("ggplot2", "png")
  if (!capabilities("png")) needs("a png device")
  wide <- ggplot2::ggplot(tibble(x = c(0, 1), y = c(0.25, 0.75)),
                          ggplot2::aes(x, y)) +
    ggplot2::geom_hline(yintercept = c(0.25, 0.75), linewidth = 0.3) +
    ggplot2::theme_void() +
    ggplot2::theme(plot.margin = ggplot2::margin(0, 0, 0, 0)) +
    ggplot2::scale_y_continuous(limits = c(0, 1))
  f <- tempfile(fileext = ".png")
  grDevices::png(f, width = 300, height = 200, res = 100)
  print(wide)
  grDevices::dev.off()
  img  <- png::readPNG(f)
  dark <- which(apply(img[, , 1], 1, min) < 0.5)        #rows with a line
  rows <- tapply(dark, cumsum(c(1, diff(dark) > 1)), mean)
  check("rendered PNG: lines 0.5 apart on the axis are 0.5 * axis_px pixels apart",
        length(rows) == 2 &&
          abs(diff(rows) - 0.5 * pcp_axis_px(2, 100, plot = wide)) <= 1)
  unlink(f)
})


#The resolution argument (Step 1), and the reports

section("Test 16: resolution rounds to the declared grid and reports it", {
  #B is recorded on a grid of 1 from 10 to 20, with a stray 15.1 and an off-grid 12.7, and
  #scaled as (x - 10) / 10; A is recorded on a grid of 25, with a stray 126
  B_raw <- c(15, 15, 15.1, 10, 20, 12.7, 17)
  A_raw <- c(100, 125, 126, 150, 200, 175, 100)
  Wn <- cbind(A = (A_raw - 100) / 100, B = (B_raw - 10) / 10)
  long_n <- make_long(Wn, levels = cbind(A_raw, B_raw))

  #Without the argument the stray value sets the resolution, delta = 0.01
  w_stray <- collect_warnings(
    r_raw <- pcp_spread_ties(long_n, method = "from-right", min_gap = 0,
                             min_spacing = 0))
  t_raw <- attr(r_raw, "pcp_ties")
  check("no resolution: 15.1 is a value of its own and shrinks the room to 0.01",
        isTRUE(all.equal(t_raw$ymax[t_raw$pcp_x == "B"] -
                           t_raw$ymin[t_raw$pcp_x == "B"], 0.01)) &&
          t_raw$n[t_raw$pcp_x == "B"] == 2)
  check("the resolution diagnostic names the axis, the pair of values and the two gaps",
        length(w_stray) == 1 &&
          grepl("A \\(125 and 126 are 1 apart; the typical step is 25\\)", w_stray) &&
          grepl("B \\(15 and 15.1 are 0.1 apart; the typical step is 2.3\\)", w_stray))
  check("the diagnostic points to the remedy", grepl("`resolution`", w_stray))

  #With the grid declared, 15.1 counts as 15 and is drawn in the band of 15
  m_round <- collect_messages(w_round <- collect_warnings(
    r_rnd <- pcp_spread_ties(long_n, method = "from-right",
                             resolution = c(B = 1), min_gap = 0, min_spacing = 0)))
  t_rnd <- attr(r_rnd, "pcp_ties") %>% filter(pcp_x == "B")
  B_rnd <- getY(r_rnd, "B")
  check("resolution = c(B = 1): the tie at 15 has three observations and a room of 1 unit",
        nrow(t_rnd) == 1 && t_rnd$n == 3 && isTRUE(all.equal(t_rnd$level, 15)) &&
          isTRUE(all.equal(c(t_rnd$ymin, t_rnd$ymax), c(0.45, 0.55))))
  check("the stray observation is drawn in the band of its grid value",
        isTRUE(all.equal(sort(B_rnd[1:3]), c(0.455, 0.5, 0.545))))
  check("every observation is drawn at the nearest grid value (12.7 at 13)",
        isTRUE(all.equal(B_rnd[6], 0.3)) &&
          isTRUE(all.equal(B_rnd[c(4, 5, 7)], c(0, 1, 0.7))))
  check("declaring the grid of B silences its diagnostic, not that of A",
        length(w_round) == 1 && !grepl("B \\(", w_round) &&
          grepl("A \\(125 and 126", w_round))
  check("an axis that is not named keeps its values",
        isTRUE(all.equal(getY(r_rnd, "A"), getY(r_raw, "A"))))
  check("the label of the tie box is the grid value",
        identical(pcp_tie_boxes(r_rnd)$label[pcp_tie_boxes(r_rnd)$pcp_x == "B"], "15"))
  check("pcp_axes records the declared resolution, in data units and on the axis",
        isTRUE(all.equal(attr(r_rnd, "pcp_axes")$resolution, c(1, 1))) &&
          isTRUE(all.equal(attr(r_rnd, "pcp_axes")$delta, c(0.01, 0.1))))

  #A declared grid is not second-guessed: on a sparse axis the smallest step is far below
  #the typical one, and with the grid declared that is the grid
  S_raw <- c(1, 2, 2, 30, 60, 90, 120)
  long_s <- make_long(cbind(R = (1:7) / 7, S = (S_raw - 1) / 119),
                      levels = cbind(1:7, S_raw))
  check("a sparse axis: the diagnostic fires without the grid and not with it",
        length(collect_warnings(pcp_spread_ties(long_s, min_gap = 0, min_spacing = 0))) == 1 &&
          length(collect_warnings(pcp_spread_ties(long_s, resolution = c(S = 1),
                                                  min_gap = 0, min_spacing = 0))) == 0)

  #The report: a message names the values that were rounded
  m_all <- collect_messages(pcp_spread_ties(long_n, method = "from-right",
                                            resolution = c(B = 1), min_gap = 0,
                                            min_spacing = 0))
  check("a message names the axis and the values that were rounded",
        sum(grepl("rounded", m_all)) == 1 &&
          any(grepl("B \\(2 values: 12.7 to 13, 15.1 to 15\\)", m_all)))
  m_none <- collect_messages(pcp_spread_ties(long_n, method = "from-right",
                                             resolution = c(B = 0.1), min_gap = 0,
                                             min_spacing = 0))
  check("no message when every value is on the declared grid",
        !any(grepl("rounded", m_none)))

  #Any step works, and each axis has its own; on a grid of 25, 125 and 126 are one value
  m_25 <- collect_messages(w_25 <- collect_warnings(
    r_25 <- pcp_spread_ties(long_n, method = "from-right",
                            resolution = c(A = 25, B = 1), min_gap = 0,
                            min_spacing = 0)))
  t_25 <- attr(r_25, "pcp_ties") %>% filter(pcp_x == "A")
  check("resolution = c(A = 25, B = 1): 125 and 126 tie at 125; the room is 25 units",
        identical(t_25$n, c(2L, 2L)) && isTRUE(all.equal(t_25$level, c(100, 125))) &&
          isTRUE(all.equal(t_25$ymax[2] - t_25$ymin[2], 0.25)) && length(w_25) == 0)
  m_25 <- collect_messages(pcp_spread_ties(long_n, method = "from-right",
                                           resolution = c(A = 25, B = 1),
                                           min_gap = 0, min_spacing = 0))
  check("the message lists the axes in their order, one on each line",
        any(grepl(paste0("axis/axes:\n  A \\(1 value: 126 to 125\\);\n",
                         "  B \\(2 values"), m_25)))

  #One number applies to every spread axis
  r_all <- spread(long_n, method = "from-right", resolution = 5, min_gap = 0,
                  min_spacing = 0)
  t_all <- attr(r_all, "pcp_ties")
  check("resolution = 5 rounds every axis: B ties at 15 (5 observations)",
        isTRUE(all.equal(t_all$level[t_all$pcp_x == "B"], 15)) &&
          identical(t_all$n[t_all$pcp_x == "B"], 5L) &&
          isTRUE(all.equal(t_all$level[t_all$pcp_x == "A"], c(100, 125))))
  M_raw <- c(1.1, 2.2, 3.3, 4.4, 5.6, 5.6, 0, 7)
  m_many <- collect_messages(pcp_spread_ties(
    make_long(cbind(L = (1:8) / 8, M = M_raw / 7), levels = cbind(1:8, M_raw)),
    resolution = c(M = 1), min_gap = 0, min_spacing = 0))
  check("more than three rounded values are counted, not all listed",
        any(grepl(paste0("M \\(6 observations at 5 values: 1.1 to 1, 2.2 to 2, ",
                         "3.3 to 3, and 2 more\\)"), m_many)))
  m_twice <- collect_messages(pcp_spread_ties(
    make_long(cbind(L = (1:5) / 5, M = c(0, 2.2, 2.2, 3, 4) / 4),
              levels = cbind(1:5, c(0, 2.2, 2.2, 3, 4))),
    resolution = c(M = 1), min_gap = 0, min_spacing = 0))
  check("one rounded value shared by two observations is reported as such",
        any(grepl("M \\(2 observations at 1 value: 2.2 to 2\\)", m_twice)))

  #A rounded value may leave the range of the data; its band stays inside its allocation
  #on the extended axis
  C_raw <- c(10.4, 10.4, 15, 20, 12)
  Wc <- cbind(A = (1:5) / 5, C = (C_raw - 10.4) / 9.6)
  r_out <- spread(make_long(Wc, levels = cbind((1:5) / 5, C_raw)),
                  method = "from-right", resolution = c(C = 1), min_gap = 0,
                  min_spacing = 0)
  t_out <- attr(r_out, "pcp_ties")
  check("10.4 rounds to 10, below the range of the data; the band stays in its allocation",
        isTRUE(all.equal(t_out$level, 10)) && t_out$value < 0 &&
          isTRUE(all.equal(t_out$ymin, t_out$value)) &&
          t_out$inner_min >= t_out$ymin && t_out$inner_max <= t_out$ymax)

  check("resolution needs pcp_level, known axes and positive steps",
        fails_with(pcp_spread_ties(make_long(Wn), resolution = 1)) &&
          fails_with(pcp_spread_ties(long_n, resolution = c(Z = 1))) &&
          fails_with(pcp_spread_ties(long_n, resolution = c(B = -1))) &&
          fails_with(pcp_spread_ties(long_n, resolution = c(1, 2))))
})

section("Test 17: an axis with no ties is reported and left unchanged", {
  m <- collect_messages(r <- pcp_spread_ties(long, method = "from-right"))
  check("a message names the axes that have no ties, in their order",
        length(m) == 1 && grepl("No ties to spread on axis/axes: A, C\\.", m))
  check("those axes are left unchanged",
        identical(getY(r, "A"), A) && identical(getY(r, "C"), C))
  Wall <- cbind(A = c(0, 0, 1), B = c(0.5, 0.5, 1))
  check("no message when every spread axis has ties",
        length(collect_messages(pcp_spread_ties(make_long(Wall), min_gap = 0))) == 0)
  check("an axis left out by vars is not reported",
        length(collect_messages(pcp_spread_ties(long, vars = "B"))) == 0)
  Wnone <- cbind(A = c(0.1, 0.5, 0.9), B = c(0.2, 0.6, 1))
  mn <- collect_messages(rn <- pcp_spread_ties(make_long(Wnone)))
  check("data with no ties at all: one message, nothing moved, empty pcp_ties",
        length(mn) == 1 && grepl("A, B", mn) &&
          identical(rn$pcp_y, make_long(Wnone)$pcp_y) &&
          nrow(attr(rn, "pcp_ties")) == 0 && nrow(attr(rn, "pcp_axes")) == 2)
})


#The two warnings

section("Test 18: the gap warning and the spacing warning", {
  #(a) The smallest gap between the bands of adjacent values: two adjacent values one step
  #apart, both filling their share, leave (1 - sigma) * delta_j between them (delta_j = 0.1)
  Wg <- cbind(A = (1:8) / 8, B = c(0.5, 0.5, 0.5, 0.6, 0.6, 0.6, 0, 1))
  w99 <- collect_warnings(spread(make_long(Wg), sigma = 0.99))
  check("the gap warning fires when the smallest gap is below min_gap = 0.005",
        length(w99) == 1 && grepl("Inter-band gap", w99) &&
          grepl("min_gap = 0.005", w99) && grepl("B \\(0.001\\)", w99))
  check("it is silent when the smallest gap, 0.01, is not below min_gap",
        length(collect_warnings(spread(make_long(Wg), sigma = 0.9))) == 0)
  check("min_gap is a fraction of the axis; min_gap = 0 silences the warning",
        length(collect_warnings(spread(make_long(Wg), sigma = 0.9, min_gap = 0.02))) == 1 &&
          length(collect_warnings(spread(make_long(Wg), sigma = 0.99, min_gap = 0))) == 0)
  #sigma near 1 alone does not trigger it: on `long` no two adjacent values are both
  #crowded, and the layout leaves wide gaps
  check("the warning measures the layout, not the floor (1 - sigma) * delta_j",
        length(collect_warnings(spread(long, sigma = 0.999))) == 0)

  #Two untied values close together are not a gap between bands
  y_un <- c(0, 0.05, 0.5, 0.5, 1)
  r_un <- spread_one_axis(y_un, sigma = 0.9)
  check("the gap is measured between bands: untied neighbors do not count",
        isTRUE(all.equal(r_un$gap, 0.5 - 0.0225 - 0.05)) &&
          length(collect_warnings(spread(make_long(cbind(A = (1:5) / 5, B = y_un)),
                                         min_gap = 0.06))) == 0)

  #(b) The common spacing: one very large tie sets a spacing below min_spacing, and it is
  #the spacing of every tie on the axis
  set.seed(18)
  Wsat <- cbind(A = runif(60), B = c(rep(0.5, 50), rep(0.75, 2), seq(0, 1, length.out = 8)))
  w_sat <- collect_warnings(r_sat <- spread(make_long(Wsat), sigma = 0.9, min_gap = 0))
  t_sat <- attr(r_sat, "pcp_ties")
  check("the spacing warning fires when the common spacing is below min_spacing = 0.001",
        length(w_sat) == 1 && grepl("Common spacing", w_sat) &&
          grepl("min_spacing = 0.001", w_sat) && grepl("saturation", w_sat))
  check("it names the axis, the spacing and the value that sets it",
        grepl("B \\(d_j = 0.00066, set by the 50 observations at scaled value 0.5\\)",
              w_sat))
  check("it says that the values will be hard to distinguish visually",
        grepl("hard to distinguish visually", w_sat))
  check("a whole axis reaches the regime at once: the pair is as close as the fifty",
        isTRUE(all.equal(t_sat$spacing, rep(0.9 * (1 / 28) / 49, 2))) &&
          all(t_sat$congested))
  check("min_spacing = 0 silences the warning and clears the flag",
        length(collect_warnings(
          r0 <- spread(make_long(Wsat), sigma = 0.9, min_gap = 0, min_spacing = 0))) == 0 &&
          !any(attr(r0, "pcp_ties")$congested))

  #(c) With a spacing given, the warning is about what is drawn
  w_low <- collect_warnings(spread(long, spacing = 0.0005, min_gap = 0))
  check("a given spacing below min_spacing: the warning says where it comes from",
        length(w_low) == 1 && grepl("B \\(d_j = 5e-04, as given by `spacing`\\)", w_low))
  w_top <- collect_warnings(r_top <- spread(long, spacing = 0.05, min_gap = 0,
                                            min_spacing = 0.04))
  check("a band at the ceiling closer than min_spacing is named with its count",
        length(w_top) == 1 &&
          grepl("B \\(1 band at the ceiling; the 5 observations at scaled value 0.8 are 0.034 apart\\)",
                w_top))
  check("the congested flag follows min_spacing, band by band",
        identical(attr(r_top, "pcp_ties")$congested, c(FALSE, FALSE, TRUE)))

  #(d) Nothing spurious
  check("no warning in the benign case",
        length(collect_warnings(spread(long, method = "from-right", sigma = 0.9))) == 0 &&
          length(collect_warnings(spread(we_long, sigma = 0.9))) == 0)
  check("the thresholds must be single numbers, 0 or more",
        fails_with(pcp_spread_ties(long, min_gap = -1)) &&
          fails_with(pcp_spread_ties(long, min_spacing = c(0.1, 0.2))) &&
          fails_with(pcp_spread_ties(long, min_gap = NA_real_)))

  #(e) Both warnings name the axes in their order
  Wtwo <- cbind(P = Wg[, "B"], Q = (1:8) / 8, R = Wg[, "B"])
  w_two <- collect_warnings(spread(make_long(Wtwo), sigma = 0.99))
  check("the axes are named from left to right, whatever the direction of the sweep",
        length(w_two) == 1 && grepl("P \\(0.001\\), R \\(0.001\\)", w_two))
})


#The cue: boxes and labels (Chapter 3, "Annotation and Visual Cue Design")

section("Test 19: pcp_tie_boxes()", {
  res <- spread(long, method = "from-right", sigma = 0.9)
  tb  <- attr(res, "pcp_ties")
  d   <- 0.9 * 0.15 / 4
  orig <- tibble(A = round(A * 10),
                 B = c(rep(8, 5), rep(5, 3), rep(2, 2), 9.5, .5),
                 C = C)
  boxes <- pcp_tie_boxes(res, boxwidth = 0.2, original = orig)
  check("one row for each band, with the corners of the box and a label",
        nrow(boxes) == 3 &&
          all(c("xmin", "xmax", "ymin", "ymax", "label", "n") %in% names(boxes)) &&
          isTRUE(all.equal((boxes$xmin + boxes$xmax) / 2, rep(2, 3))) &&
          isTRUE(all.equal(boxes$xmax - boxes$xmin, rep(0.2, 3))))
  check("the labels are the original values, recovered from `original`",
        identical(boxes$label, c("2", "5", "8")))
  check("the default extent is the dot-placement region, of height (n - 1) * d_j",
        isTRUE(all.equal(boxes$ymin, tb$inner_min)) &&
          isTRUE(all.equal(boxes$ymax - boxes$ymin, (boxes$n - 1) * d)))
  check("boxes at neighboring values are separated by the gap between the bands",
        isTRUE(all.equal(boxes$ymin[-1] - boxes$ymax[-3],
                         c(0.3 - 1.5 * d, 0.3 - 3 * d))))
  check("the label is at the center of the box, which is the tied value",
        isTRUE(all.equal((boxes$ymin + boxes$ymax) / 2, c(0.2, 0.5, 0.8))))
  check("a taller box holds more observations",
        all(order(boxes$ymax - boxes$ymin) == order(boxes$n)))
  boxes_a <- pcp_tie_boxes(res, boxwidth = 0.2, original = orig, extent = "allocation")
  check("extent = 'allocation' is the full allocation [L(v), U(v)]",
        isTRUE(all.equal(boxes_a$ymax - boxes_a$ymin, rep(0.15, 3))) &&
          isTRUE(all.equal(boxes_a$ymin, tb$ymin)) &&
          identical(boxes_a$label, boxes$label))
  check("extent = 'band' is rejected, and the error says why: it has meant both",
        grepl("dot-placement region",
              tryCatch(pcp_tie_boxes(res, extent = "band"),
                       error = function(e) conditionMessage(e))) &&
          fails_with(pcp_tie_boxes(res, extent = "outer")))
  boxes_f <- pcp_tie_boxes(res, min_n = 3)
  check("min_n suppresses the boxes of small ties",
        nrow(boxes_f) == 2 && all(boxes_f$n >= 3) &&
          nrow(pcp_tie_boxes(res, min_n = 6)) == 0)
  check("without pcp_level and `original` the label is the scaled value",
        identical(pcp_tie_boxes(res)$label, c("0.2", "0.5", "0.8")))
  lv <- make_long(cbind(A = A, B = B, C = C), levels = cbind(A, B * 20 + 100.25, C))
  check("with pcp_level the label is the value in the units of the data, to `digits`",
        identical(pcp_tie_boxes(spread(lv))$label, c("104.25", "110.25", "116.25")) &&
          identical(pcp_tie_boxes(spread(lv), digits = 0)$label, c("104", "110", "116")))
  check("the columns of pcp_ties are kept",
        all(c("value", "inner_min", "inner_max", "spacing", "capped", "congested",
              "pcp_x", "axis_index") %in% names(boxes)))
  Wnone <- cbind(A = c(0.1, 0.5, 0.9), B = c(0.2, 0.6, 1))
  check("no ties, or data that were never spread: an empty frame with the columns",
        nrow(pcp_tie_boxes(spread(make_long(Wnone)))) == 0 &&
          nrow(pcp_tie_boxes(long)) == 0 &&
          all(c("xmin", "ymax", "label", "n", "congested") %in%
                names(pcp_tie_boxes(long))))
})

section("Test 20: geom_pcp_tieboxes(), three elements that can each be left out", {
  needs("ggplot2")
  res   <- spread(long, method = "from-right", sigma = 0.9)
  boxes <- pcp_tie_boxes(res, boxwidth = 0.2)
  n_layers <- function(...) length(geom_pcp_tieboxes(boxes, ...))
  geoms <- function(ls) vapply(ls, function(l) class(l$geom)[1], character(1))
  check("the default draws the boxes only", n_layers() == 1 &&
          identical(geoms(geom_pcp_tieboxes(boxes)), "GeomRect"))
  check("labels = TRUE adds value labels and, by default, count labels",
        n_layers(labels = TRUE) == 3)
  check("counts = FALSE leaves the count label out",
        n_layers(labels = TRUE, counts = FALSE) == 2)
  check("counts = TRUE works without value labels",
        n_layers(counts = TRUE) == 2)
  check("box = FALSE returns the labels alone",
        n_layers(box = FALSE, labels = TRUE) == 2 && n_layers(box = FALSE) == 0)
  lab <- geom_pcp_tieboxes(boxes, box = FALSE, labels = TRUE, counts = FALSE)[[1]]$data
  check("the value label is drawn for every box", nrow(lab) == 3)
  cnt <- geom_pcp_tieboxes(boxes, box = FALSE, counts = TRUE)[[1]]$data
  check("the count label is drawn for bands of at least count_min_n = 3",
        nrow(cnt) == 2 && all(cnt$n >= 3))
  cnt2 <- geom_pcp_tieboxes(boxes, box = FALSE, counts = TRUE, count_min_n = 2)[[1]]$data
  check("count_min_n = 2 labels every band", nrow(cnt2) == 3)
  check("no count layer when no band reaches count_min_n",
        n_layers(counts = TRUE, count_min_n = 99) == 1)
  l1 <- geom_pcp_tieboxes(boxes)[[1]]
  check("the box is light gray and has no outline",
        identical(l1$aes_params$fill, "grey85") && is.na(l1$aes_params$colour))
  p <- ggplot2::ggplot() + geom_pcp_tieboxes(boxes, labels = TRUE)
  check("the layers draw", inherits(ggplot2::ggplotGrob(p), "gtable"))
  check("an empty frame of boxes draws nothing and does not fail",
        inherits(ggplot2::ggplotGrob(
          ggplot2::ggplot() + geom_pcp_tieboxes(pcp_tie_boxes(long), labels = TRUE)),
          "gtable"))
})


#Beyond Chapter 3: crowding = "push", and marked boxes

section("Test 21: crowding = 'push', by hand", {
  #A common spacing of 0.02. On P the step is 0.1, and at least (1 - 0.9) * 0.1 = 0.01
  #stays empty between two values
  #  value   count   alone            pushed to
  #  0       1       0                .
  #  0.1     3       [0.08, 0.12]     .
  #  0.2     1       0.2              .
  #  0.3     13      [0.18, 0.42]     [0.21, 0.45]   starts 0.01 above 0.2
  #  0.4     2       [0.39, 0.41]     [0.46, 0.48]   starts 0.01 above 0.45
  #  0.5     1       0.5              .              0.48 + 0.01 is below 0.5
  #  1       1       1                .
  P  <- c(0, 0.1, 0.1, 0.1, 0.2, rep(0.3, 13), 0.4, 0.4, 0.5, 1)
  set.seed(19)
  Wp <- cbind(O = runif(length(P)), P = P, Q = runif(length(P)))
  rp <- spread(make_long(Wp), method = "from-right", sigma = 0.9, spacing = 0.02,
               min_gap = 0, min_spacing = 0, crowding = "push")
  tp <- attr(rp, "pcp_ties") %>% filter(pcp_x == "P")
  Pp <- getY(rp, "P")
  check("push: every band keeps the height (n - 1) * d_j; none is cut off",
        isTRUE(all.equal(tp$inner_max - tp$inner_min, c(2, 12, 1) * 0.02)) &&
          isTRUE(all.equal(tp$spacing, rep(0.02, 3))) && !any(tp$capped))
  check("push: the band of 3 has room and is where Step 4 puts it",
        isTRUE(all.equal(c(tp$inner_min[1], tp$inner_max[1]), c(0.08, 0.12))) &&
          !tp$pushed[1] && tp$band_shift[1] == 0)
  check("push: the band of 13 starts (1 - sigma) * delta_j above the value below",
        isTRUE(all.equal(c(tp$inner_min[2], tp$inner_max[2]), c(0.21, 0.45))) &&
          tp$pushed[2] && isTRUE(all.equal(tp$band_shift[2], 0.03)))
  check("push: the shift is cumulative, the next band is pushed further",
        isTRUE(all.equal(c(tp$inner_min[3], tp$inner_max[3]), c(0.46, 0.48))) &&
          tp$pushed[3] && isTRUE(all.equal(tp$band_shift[3], 0.07)))
  check("push: the shift ends where there is room; other values stay exactly",
        identical(Pp[P %in% c(0, 0.2, 0.5, 1)], P[P %in% c(0, 0.2, 0.5, 1)]))
  check("push: the observations of the pushed band are 0.02 apart, ordered by Q",
        isTRUE(all.equal(diff(sort(Pp[P == 0.3])), rep(0.02, 12))) &&
          all(order(Pp[P == 0.3]) == order(Wp[P == 0.3, "Q"])))
  check("push: pcp_yend mirrors pcp_y", isTRUE(all.equal(rp$pcp_y, rp$pcp_yend)))

  #The same axis in a plain call: no band moves, the band of 13 stops at the ceiling 0.09,
  #and its observations are closer
  rc <- spread(make_long(Wp), method = "from-right", sigma = 0.9, spacing = 0.02,
               min_gap = 0, min_spacing = 0)
  tc <- attr(rc, "pcp_ties") %>% filter(pcp_x == "P")
  check("the default on the same axis: the band of 13 is cut off and stays centered",
        isTRUE(all.equal(c(tc$inner_min[2], tc$inner_max[2]), c(0.255, 0.345))) &&
          identical(tc$capped, c(FALSE, TRUE, FALSE)) && !any(tc$pushed))
  check("crowding must be 'cap' or 'push'; 'cap' is the default",
        fails_with(pcp_spread_ties(make_long(Wp), crowding = "squeeze")) &&
          identical(spread(make_long(Wp), spacing = 0.02, min_gap = 0,
                           crowding = "cap")$pcp_y, rc$pcp_y))
  check("pcp_arrange_unified() passes crowding on, and stops at the ceiling by default",
        identical(suppressMessages(pcp_arrange_unified(
          make_long(Wp), method = "from-right", spacing = 0.02, min_gap = 0,
          min_spacing = 0, crowding = "push"))$pcp_y, rp$pcp_y) &&
          identical(suppressMessages(pcp_arrange_unified(
            make_long(Wp), method = "from-right", spacing = 0.02, min_gap = 0,
            min_spacing = 0))$pcp_y, rc$pcp_y))
})

section("Test 22: crowding = 'push', at the edges of the rule", {
  #(a) An untied value is a band of one observation and is pushed like any other
  ya <- c(rep(0.3, 13), 0.4, 0, 1)                   #delta = 0.1, gap = 0.01
  ra <- spread_one_axis(ya, sigma = 0.9, spacing = 0.02, crowding = "push")
  check("push: an untied value above a crowded band is moved above it",
        isTRUE(all.equal(range(ra$y[ya == 0.3]), c(0.18, 0.42))) &&
          isTRUE(all.equal(ra$y[ya == 0.4], 0.43)) && nrow(ra$ties) == 1)
  check("push: the gap that is reported is the gap to the value where it is drawn",
        isTRUE(all.equal(ra$gap, 0.01)))

  #(b) A run of crowded bands, each pushed further than the one before: five values 0.1
  #apart from 0 (and one at 1), 5 observations each at a spacing of 0.03, so a band is
  #0.12 tall; the gap of Step 4 is 0.0075 beside the band at the end and 0.01 elsewhere
  yb <- c(rep(c(0, 0.1, 0.2, 0.3, 0.4), each = 5), 1)
  rb <- spread_one_axis(yb, sigma = 0.9, spacing = 0.03, crowding = "push")
  check("push: the bands of a crowded run are stacked, each above the last",
        isTRUE(all.equal(rb$ties$inner_min, c(0, 0.1275, 0.2575, 0.3875, 0.5175))) &&
          isTRUE(all.equal(rb$ties$band_shift, c(0, 0.0875, 0.1175, 0.1475, 0.1775))) &&
          all(diff(rb$ties$band_shift) > 0) && !rb$full)

  #(c) The top of the axis: a band pushed past it is held there and pushes the values
  #below it back down
  yt <- c(0, 0.8, rep(0.9, 11), 1, 1, 1)             #delta = 0.1
  rt <- spread_one_axis(yt, sigma = 0.9, spacing = 0.02, crowding = "push")
  check("push: the band at the top ends at the top of the axis",
        isTRUE(all.equal(range(rt$y[yt == 1]), c(0.96, 1))))
  check("push: the band below it is pushed down, and the untied value below that",
        isTRUE(all.equal(range(rt$y[yt == 0.9]), c(0.7525, 0.9525))) &&
          isTRUE(all.equal(rt$y[yt == 0.8], 0.7425)) && rt$y[yt == 0] == 0 &&
          isTRUE(all.equal(rt$ties$band_shift, c(-0.0475, 0.005))) &&
          all(rt$ties$pushed) && all(rt$y >= 0 & rt$y <= 1))

  #(d) A full axis: bands and gaps need more than the axis, so the bands are stacked from
  #end to end at one smaller spacing; spacing = Inf fills any axis
  yf <- c(0, rep(0.2, 4), rep(0.5, 9), rep(0.6, 3), 1)   #gaps .0075 .01 .01 .0075
  rf <- spread_one_axis(yf, sigma = 0.9, spacing = Inf, crowding = "push")
  d_fit <- (1 - 0.035) / (3 + 8 + 2)
  check("push, full axis: one spacing, what is left after the gaps",
        rf$full && all(rf$ties$capped) &&
          isTRUE(all.equal(rf$ties$spacing, rep(d_fit, 3))) &&
          isTRUE(all.equal(rf$spacing, d_fit)))
  check("push, full axis: every value starts where the one below ends",
        isTRUE(all.equal(rf$ties$inner_min,
                         0.0075 + c(0, 3 * d_fit + 0.01, 11 * d_fit + 0.02))) &&
          isTRUE(all.equal(sort(rf$y)[c(1, length(yf))], c(0, 1))) &&
          isTRUE(all.equal(rf$gap, 0.0075)))
  check("push, full axis: a taller band still holds more observations",
        all(order(rf$ties$inner_max - rf$ties$inner_min) == order(rf$ties$n)))
  rf2 <- spread_one_axis(yf, sigma = 0.9, spacing = 0.08, crowding = "push")
  check("push: an axis is full exactly when bands and gaps exceed its length",
        rf2$full && isTRUE(all.equal(rf2$y, rf$y)) &&
          !spread_one_axis(yf, sigma = 0.9, spacing = 0.07, crowding = "push")$full)

  #(e) Push leaves a layout alone in which no band is taller than its ceiling: with a small
  #spacing, and next to a band at an end of the axis
  check("push = the default where no band is at the ceiling (spacing = 0.01)",
        identical(spread(long, spacing = 0.01, min_gap = 0, crowding = "push")$pcp_y,
                  spread(long, spacing = 0.01, min_gap = 0)$pcp_y))
  ye <- c(0, 0, 0, 0.1, 0.1, 0.1, 0.1, 0.1, 0.5, 1)          #delta = 0.1
  re_cap  <- spread_one_axis(ye, sigma = 0.9, spacing = 0.0225)
  re_push <- spread_one_axis(ye, sigma = 0.9, spacing = 0.0225, crowding = "push")
  check("push = the default beside a band at the end, both exactly at their ceilings",
        !any(re_cap$ties$capped) && identical(re_push$y, re_cap$y) &&
          !any(re_push$ties$pushed) &&
          isTRUE(all.equal(re_cap$gap, 0.75 * (1 - 0.9) * 0.1)))
  w_full <- collect_warnings(pcp_spread_ties(
    make_long(cbind(E = (1:112) / 112, F = c(rep(0.2, 60), rep(0.6, 50), 0, 1))),
    spacing = 0.01, min_spacing = 0.01, min_gap = 0, crowding = "push"))
  check("push, full axis: the spacing warning says that the axis is full",
        length(w_full) == 1 && grepl("F \\(d_j = 0.0088, the axis is full\\)", w_full))
})

section("Test 23: crowding = 'push', every axis, every mode", {
  #0.004: bands are pushed on some axes and no axis is full; 0.02: every axis is full;
  #the default spacing: only the band at the end of D is taller than its ceiling
  for (sp in list(0.004, 0.02, NULL)) {
    for (meth in names(ref_of)) {
      r   <- suppressWarnings(spread(long_big, method = meth, sigma = sig2,
                                     spacing = sp, crowding = "push"))
      out <- check_push(W2, r, sig2, ref_of[[meth]], spacing = sp)
      for (nm in names(out)) {
        check(sprintf("%s, push, spacing = %s: %s", meth,
                      if (is.null(sp)) "default" else sp, push_labels[[nm]]),
              out[[nm]])
      }
    }
  }
  ties_of <- function(sp) {
    attr(suppressWarnings(spread(long_big, sigma = sig2, spacing = sp,
                                 crowding = "push")), "pcp_ties")
  }
  check("setup: at 0.004 bands are pushed and no axis is full",
        any(ties_of(0.004)$pushed) && any(!ties_of(0.004)$pushed) &&
          !any(ties_of(0.004)$capped))
  check("setup: at 0.02 every axis is full", all(ties_of(0.02)$capped))
  t_def <- ties_of(NULL)
  r_cap <- suppressWarnings(spread(long_big, sigma = sig2))
  r_psh <- suppressWarnings(spread(long_big, sigma = sig2, crowding = "push"))
  check("default spacing: push changes only the axis with a band above its ceiling",
        identical(unique(t_def$pcp_x[t_def$pushed]), "D") &&
          identical(getY(r_psh, "A"), getY(r_cap, "A")) &&
          identical(getY(r_psh, "B"), getY(r_cap, "B")) &&
          identical(getY(r_psh, "C"), getY(r_cap, "C")))
})

section("Test 24: marked boxes for congested bands (mark_congested)", {
  #The flag: a band whose observations are closer than min_spacing
  r_c <- suppressWarnings(spread(long, spacing = 0.01, min_gap = 0, min_spacing = 0.02))
  check("congested: every band with observations closer than min_spacing is flagged",
        all(attr(r_c, "pcp_ties")$congested))
  check("congested: no band is flagged at the threshold itself",
        !any(attr(spread(long, spacing = 0.01, min_gap = 0, min_spacing = 0.01),
                  "pcp_ties")$congested))
  bx <- pcp_tie_boxes(r_c)
  check("pcp_tie_boxes() passes the flag on",
        identical(bx$congested, attr(r_c, "pcp_ties")$congested))

  needs("ggplot2")
  layer_n <- function(l) nrow(l$data)
  geoms <- function(ls) vapply(ls, function(l) class(l$geom)[1], character(1))
  bx_mix <- pcp_tie_boxes(spread(long)) %>%
    mutate(congested = c(FALSE, TRUE, FALSE))

  check("a plain call does not mark: one box layer, whatever the flag",
        identical(geoms(geom_pcp_tieboxes(bx_mix)), "GeomRect") &&
          layer_n(geom_pcp_tieboxes(bx_mix)[[1]]) == 3 &&
          identical(geoms(geom_pcp_tieboxes(bx)), "GeomRect"))
  l_mix <- geom_pcp_tieboxes(bx_mix, mark_congested = TRUE)
  check("mark_congested = TRUE: the congested box is a layer of its own, with its count",
        identical(geoms(l_mix), c("GeomRect", "GeomRect", "GeomLabel")) &&
          layer_n(l_mix[[1]]) == 2 && layer_n(l_mix[[2]]) == 1 &&
          layer_n(l_mix[[3]]) == 1 && identical(l_mix[[3]]$data$n, bx_mix$n[2]))
  check("the marked box is darker and outlined",
        identical(l_mix[[2]]$aes_params$fill, "grey55") &&
          identical(l_mix[[2]]$aes_params$colour, "grey10") &&
          identical(l_mix[[1]]$aes_params$fill, "grey85") &&
          is.na(l_mix[[1]]$aes_params$colour))
  check("the count of a marked box is drawn below count_min_n too",
        layer_n(geom_pcp_tieboxes(mutate(bx_mix, congested = n == 2),
                                  mark_congested = TRUE, count_min_n = 10)[[3]]) == 1)
  l_cnt <- geom_pcp_tieboxes(bx_mix, mark_congested = TRUE, counts = TRUE,
                             count_min_n = 5)
  check("counts = TRUE: the marked box and the boxes of count_min_n or more",
        layer_n(l_cnt[[3]]) == sum(bx_mix$n >= 5 | bx_mix$congested))
  check("labels in front (box = FALSE): the count of a marked box only with counts",
        length(geom_pcp_tieboxes(bx_mix, mark_congested = TRUE, box = FALSE)) == 0 &&
          identical(geoms(geom_pcp_tieboxes(bx_mix, mark_congested = TRUE, box = FALSE,
                                            counts = TRUE, count_min_n = 99)),
                    "GeomLabel"))

  #Thinning: five marked boxes on one axis, 0.03 apart; with count_sep = 0.04 the largest
  #keeps its label, then the largest of those far enough from it
  bx_thin <- tibble(xmin = 0.9, xmax = 1.1,
                    ymin = c(0.10, 0.13, 0.16, 0.19, 0.22) - 0.01,
                    ymax = c(0.10, 0.13, 0.16, 0.19, 0.22) + 0.01,
                    label = "v", n = c(4L, 9L, 5L, 7L, 6L), congested = TRUE,
                    pcp_x = "A")
  marked <- function(...) geom_pcp_tieboxes(..., mark_congested = TRUE)
  check("counts of marked boxes are thinned: the larger tie keeps its label",
        identical(sort(marked(bx_thin)[[2]]$data$n), c(7L, 9L)) &&
          identical(sort(marked(bx_thin, count_sep = 0.07)[[2]]$data$n), c(6L, 9L)))
  check("count_sep = 0 draws every count; another axis is not thinned against",
        layer_n(marked(bx_thin, count_sep = 0)[[2]]) == 5 &&
          layer_n(marked(bind_rows(bx_thin, mutate(bx_thin, xmin = 1.9,
                                                   xmax = 2.1)))[[2]]) == 4)
  check("counts that were asked for are never thinned",
        layer_n(marked(bx_thin, counts = TRUE, count_min_n = 2)[[2]]) == 5 &&
          identical(sort(marked(bx_thin, counts = TRUE, count_min_n = 6)[[2]]$data$n),
                    c(6L, 7L, 9L)))
  l_all <- marked(bx)
  check("every box congested: no empty layer, every count drawn",
        identical(geoms(l_all), c("GeomRect", "GeomLabel")) &&
          layer_n(l_all[[1]]) == 3 && layer_n(l_all[[2]]) == 3)
  check("the marked layers draw",
        inherits(ggplot2::ggplotGrob(ggplot2::ggplot() + l_mix), "gtable") &&
          inherits(ggplot2::ggplotGrob(ggplot2::ggplot() + l_all), "gtable"))
})


#The numbers quoted in the dissertation

section("Test 25: the numbers quoted in Chapters 3 and 4", {
  needs("ggpcp")
  library(ggpcp)

  #iris (Chapter 4, "Implementation Notes"; the summary of work); the earlier steps of
  #the pipeline run under suppressWarnings(), since their deprecation warnings are not tested
  iris_pcp <- suppressWarnings(iris %>%
                                 pcp_select(Sepal.Length:Species) %>%
                                 pcp_scale("uniminmax") %>%
                                 pcp_arrange("from-right"))
  w  <- collect_warnings(r <- pcp_spread_ties(iris_pcp, "from-right", sigma = 0.9))
  tt <- attr(r, "pcp_ties")
  ax <- attr(r, "pcp_axes")
  check("iris at sigma = 0.9: the gap warning fires on sepal length and petal length only",
        length(w) == 1 &&
          grepl("axes: Sepal.Length \\(0.0042\\), Petal.Length \\(0.0017\\)\\.", w))
  check("petal length: 1.4 cm and 1.5 cm are each shared by 13 flowers",
        identical(tt$n[tt$pcp_x == "Petal.Length" & tt$level %in% c(1.4, 1.5)],
                  c(13L, 13L)))
  check("sepal length: 5.0 cm and 5.1 cm are shared by 10 and 9",
        identical(tt$n[tt$pcp_x == "Sepal.Length" & tt$level %in% c(5, 5.1)],
                  c(10L, 9L)))
  pw <- tt %>% filter(pcp_x == "Petal.Width")
  check("petal width: 148 of the 150 flowers are tied, at 20 values; 29 share one",
        sum(pw$n) == 148 && nrow(pw) == 20 && max(pw$n) == 29)
  check("petal width: delta_j = 0.042; the least gap is 0.021, 0.012, 0.004 at sigma = 0.5, 0.7, 0.9",
        round(ax$delta[ax$pcp_x == "Petal.Width"], 3) == 0.042 &&
          isTRUE(all.equal((1 - c(0.5, 0.7, 0.9)) * ax$delta[ax$pcp_x == "Petal.Width"],
                           c(0.021, 0.012, 0.004), tolerance = 0.05)))
  check("the resolution of every iris axis is 0.1 cm",
        isTRUE(all.equal(ax$resolution, rep(0.1, 4))))
  check("min_gap = 0 acknowledges the warning; the species axis is left as pcp_arrange() drew it",
        length(collect_warnings(r0 <- pcp_spread_ties(iris_pcp, min_gap = 0))) == 0 &&
          identical(r0$pcp_y[r0$pcp_x == "Species"],
                    iris_pcp$pcp_y[iris_pcp$pcp_x == "Species"]))
  check("the floor (1 - sigma) * delta_j is below min_gap whenever delta_j < 0.05",
        isTRUE(all.equal((1 - 0.9) * 0.05, 0.005)))

  #The Palmer penguins (Chapter 4, "Application: Palmer Penguins")
  needs("palmerpenguins")
  utils::data("penguins", package = "palmerpenguins", envir = environment())
  axes <- c("bill_length_mm", "bill_depth_mm", "flipper_length_mm", "body_mass_g")
  complete <- penguins %>%
    tidyr::drop_na(all_of(axes))
  peng <- complete %>%
    group_by(species) %>%
    slice_head(n = 14) %>%
    ungroup()
  #The four measurement axes, in order
  peng_scaled <- suppressWarnings(peng %>%
                                    pcp_select(bill_length_mm:body_mass_g) %>%
                                    pcp_scale("uniminmax"))
  w_p <- collect_warnings(
    peng_pcp <- pcp_spread_ties(peng_scaled, "from-left", sigma = 0.9))
  bands <- attr(peng_pcp, "pcp_ties")
  pax   <- attr(peng_pcp, "pcp_axes")
  fl    <- bands %>% filter(pcp_x == "flipper_length_mm")
  check("the subset has 14 complete cases per species, n = 42",
        nrow(peng) == 42 && all(table(peng$species) == 14))
  check("in the subset ties occur at multiplicities of two to four",
        identical(range(bands$n), c(2L, 4L)))
  check("flipper length carries the most, eleven tied values; 193 mm is shared by four",
        nrow(fl) == 11 && all(table(bands$pcp_x) <= 11) &&
          fl$level[which.max(fl$n)] == 193 && max(fl$n) == 4)
  check("the scaled resolutions are about 0.005, 0.013, 0.019 and 0.009",
        isTRUE(all.equal(pax$delta, c(0.005, 0.013, 0.019, 0.009), tolerance = 0.08)))
  check("the band at 193 mm: four observations, ordered by bill depth, the left neighbor",
        {
          id  <- which(peng$flipper_length_mm == 193)
          yf  <- peng_pcp$pcp_y[peng_pcp$pcp_x == "flipper_length_mm"]
          yb  <- peng_pcp$pcp_y[peng_pcp$pcp_x == "bill_depth_mm"]
          pid <- peng_pcp$pcp_id[peng_pcp$pcp_x == "flipper_length_mm"]
          length(id) == 4 && all(order(yf[match(id, pid)]) == order(yb[match(id, pid)]))
        })
  #Chapter 4 says the gap diagnostic fires on all four axes. That was the earlier
  #construction, in which every band had the height sigma * S(v); with the common spacing
  #the pairs are shorter and the gaps wider
  check("the subset: the gap warning fires on bill length, where delta_j is 0.005",
        length(w_p) == 1 && grepl("axes: bill_length_mm \\(0.0042\\)\\.", w_p))
  check("the height of a band is (k - 1) * d_j and never exceeds sigma * delta_j",
        isTRUE(all.equal(fl$inner_max - fl$inner_min,
                         (fl$n - 1) * pax$spacing[3])) &&
          all(bands$inner_max - bands$inner_min <=
                0.9 * pax$delta[match(bands$pcp_x, pax$pcp_x)] + 1e-12))

  full <- complete %>%
    tidyr::drop_na()
  full_scaled <- suppressWarnings(full %>%
                                    pcp_select(bill_length_mm:body_mass_g) %>%
                                    pcp_scale("uniminmax"))
  w_f <- collect_warnings(
    full_pcp <- pcp_spread_ties(full_scaled, "from-left", sigma = 0.9, min_gap = 0))
  fax <- attr(full_pcp, "pcp_axes")
  fb  <- attr(full_pcp, "pcp_ties")
  bm  <- fb %>% filter(pcp_x == "body_mass_g")
  check("the full data have 333 complete cases", nrow(full) == 333)
  check("on the full data the four axes enter the saturation regime: d_j < 0.001",
        all(fax$spacing < 0.001) && length(w_f) == 1 &&
          all(vapply(axes, grepl, logical(1), x = w_f, fixed = TRUE)))
  check("body mass: a 25 g grid over a range of 3600 g, delta_j = 25 / 3600",
        isTRUE(all.equal(fax$resolution[4], 25)) &&
          isTRUE(all.equal(fax$delta[4], 25 / 3600)))
  check("body mass: nine values are shared by eight or more birds",
        sum(bm$n >= 8) == 9)
  check("body mass: the spacing is below 0.001 once the largest tie holds eight birds",
        0.9 * (25 / 3600) / (8 - 1) < 0.001 && 0.9 * (25 / 3600) / (7 - 1) >= 0.001 &&
          grepl("body_mass_g \\(d_j = 0.00057, set by the 12 observations at 3800\\)",
                w_f))
  check("the warning applies to the whole axis: every band of body mass is flagged",
        all(bm$congested))
  check("body mass is an integer column; ggplot2::resolution() returns 1, the method 25",
        is.integer(full$body_mass_g) &&
          (!requireNamespace("ggplot2", quietly = TRUE) ||
             ggplot2::resolution(full$body_mass_g, zero = FALSE) == 1))

  #The flea beetles (Chapter 4, "Comparison with Existing Treatments")
  needs("GGally")
  utils::data("flea", package = "GGally", envir = environment())
  four <- c("tars1", "tars2", "aede1", "aede3")
  tab  <- lapply(flea[, four], table)
  check("flea: 74 beetles of three species", nrow(flea) == 74 &&
          length(unique(flea$species)) == 3)
  check("tars1, tars2, aede1 and aede3 take 46, 33, 34 and 33 distinct values",
        identical(unname(vapply(tab, length, integer(1))), c(46L, 33L, 34L, 33L)))
  check("on each, between 48 and 62 beetles share their value, in groups of up to seven",
        identical(unname(vapply(tab, function(t) sum(t[t > 1]), integer(1))),
                  c(48L, 57L, 61L, 62L)) &&
          max(vapply(tab, max, integer(1))) == 7)
  check("the two largest gaps in the data are 19 units on tars1 and 11 on aede3",
        max(diff(sort(unique(flea$tars1)))) == 19 &&
          max(diff(sort(unique(flea$aede3)))) == 11)
  check("head takes 13 values and aede2 takes 9",
        length(unique(flea$head)) == 13 && length(unique(flea$aede2)) == 9)

  #aede2 has few levels, so it becomes a factor
  flea2 <- flea %>%
    mutate(aede2 = factor(aede2))
  before <- suppressWarnings(flea2 %>%
                               pcp_select(species, 2:7, species) %>%
                               pcp_scale())
  w_fl <- collect_warnings(
    flea_two <- pcp_arrange_unified(before, "from-right", min_gap = 0))
  arranged <- suppressWarnings(pcp_arrange(before, "from-right"))
  is_fac <- flea_two$pcp_class == "factor"
  check("two regimes in one call: the factor axes are as pcp_arrange() draws them",
        length(w_fl) == 0 &&
          isTRUE(all.equal(flea_two$pcp_y[is_fac], arranged$pcp_y[is_fac])))
  check("the other five measurements stay numeric and their ties are spread",
        identical(attr(flea_two, "pcp_axes")$pcp_x,
                  c("tars1", "tars2", "head", "aede1", "aede3")) &&
          all(attr(flea_two, "pcp_axes")$ties > 0))
  fbx <- pcp_tie_boxes(flea_two, boxwidth = 0.15, min_n = 4)
  check("boxes for values shared by four or more beetles; none taller than the resolution",
        nrow(fbx) > 0 && all(fbx$n >= 4) &&
          all(fbx$ymax - fbx$ymin <
                attr(flea_two, "pcp_axes")$delta[match(fbx$pcp_x,
                                                       attr(flea_two, "pcp_axes")$pcp_x)]))
  check("without min_gap = 0 the gap warning fires on tars1 and aede3",
        grepl("tars1 \\(0.0027\\), aede3 \\(0.0015\\)",
              collect_warnings(pcp_arrange_unified(before, "from-right"))))
})


#The helper for zoomed figures, facet_zoom_side.R; not in the package tests, since the
#helper is not part of the package

section("Test 26: facet_zoom_side() puts the magnified panel on the chosen side", {
  needs("ggplot2", "ggforce")
  helper <- file.path(src_dir, "facet_zoom_side.R")
  if (!file.exists(helper)) needs("the file facet_zoom_side.R")
  source(helper, local = TRUE)

  #In the plot table, panel-1 is the full plot and panel-2 the magnified panel
  zp <- ggplot2::ggplot(tibble(x = c(1, 2, 3), y = c(1, 5, 9)),
                        ggplot2::aes(x, y)) + ggplot2::geom_point()
  col_of_panel <- function(facet) {
    grDevices::pdf(NULL); on.exit(grDevices::dev.off())
    g <- ggplot2::ggplotGrob(zp + facet)
    c(full = g$layout$l[g$layout$name == "panel-1"],
      zoom = g$layout$l[g$layout$name == "panel-2"],
      full_width = as.numeric(g$widths[g$layout$l[g$layout$name == "panel-1"]]),
      zoom_width = as.numeric(g$widths[g$layout$l[g$layout$name == "panel-2"]]))
  }
  z_gg    <- col_of_panel(ggforce::facet_zoom(ylim = c(4, 6), zoom.size = 2))
  z_left  <- col_of_panel(facet_zoom_side(ylim = c(4, 6), zoom.size = 2, side = "left"))
  z_right <- col_of_panel(facet_zoom_side(ylim = c(4, 6), zoom.size = 2))
  check("ggforce draws the magnified panel on the left",
        z_gg[["zoom"]] < z_gg[["full"]])
  check("side = 'left' is the layout of ggforce", identical(z_left, z_gg))
  check("the default: full plot on the left, magnified panel on the right",
        z_right[["full"]] < z_right[["zoom"]] &&
          z_right[["full"]] == z_gg[["zoom"]] && z_right[["zoom"]] == z_gg[["full"]])
  check("the panels keep their widths (zoom.size = 2)",
        z_right[["zoom_width"]] == 2 && z_right[["full_width"]] == 1)
  #The connector: a polygon from the edge of one panel to the edge of the other
  connector_x <- function(facet) {
    grDevices::pdf(NULL); on.exit(grDevices::dev.off())
    g <- ggplot2::ggplotGrob(zp + facet)
    poly <- g$grobs[[which(g$layout$name == "zoom-indicator")]]$children[[1]]
    grid::convertX(poly$x, "npc", valueOnly = TRUE)
  }
  check("the connector between the panels is mirrored",
        isTRUE(all.equal(connector_x(facet_zoom_side(ylim = c(4, 6))),
                         1 - connector_x(ggforce::facet_zoom(ylim = c(4, 6))))))
  w_z <- collect_warnings({
    grDevices::pdf(NULL)
    ggplot2::ggplotGrob(zp + facet_zoom_side(xlim = c(1.5, 2.5)))
    grDevices::dev.off()
  })
  check("a zoom on x alone is left as ggforce draws it, with a warning",
        any(grepl("not drawn side by side", w_z)))
  check("side must be 'right' or 'left'",
        fails_with(facet_zoom_side(ylim = c(4, 6), side = "top")))
})

#Report the totals
cat(sprintf("\n%d checks, %d failed\n", n_checks, fails))
cat(sprintf("%s\n", if (fails == 0) "ALL TESTS PASSED" else "SOME TESTS FAILED"))
if (fails > 0) quit(status = 1)
