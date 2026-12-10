# =============================================================================
# facet_zoom_side.R
# ggforce::facet_zoom() with a choice of side, for the zoomed figures.
#
# facet_zoom() has no argument for the side. A zoom on the y axis is drawn
# with the magnified panel on the left and the full plot on the right.
# facet_zoom_side() takes the arguments of facet_zoom() and one more:
#
#   side  where the magnified panel is drawn. "right" (default) puts the full
#         plot on the left and the magnified panel on the right; "left" is
#         the layout of ggforce.
#
# The two panels change places and the connector between them is mirrored.
# Nothing else is redrawn. It applies to the side-by-side layout: a zoom on
# y, or on x and y with horizontal = TRUE and split = FALSE. Any other layout
# is left as ggforce draws it, with a warning.
#
# The function is a helper for figures and is kept out of pcp_spread_ties.R:
# it needs ggforce, which ggpcp does not import.
# =============================================================================
facet_zoom_side <- function(..., side = c("right", "left")) {
  side <- match.arg(side)
  if (!requireNamespace("ggforce", quietly = TRUE)) {
    stop("facet_zoom_side() needs the ggforce package.", call. = FALSE)
  }
  facet <- ggforce::facet_zoom(...)
  if (side == "left") return(facet)

  # mirror a grob left to right within its cell
  mirror <- function(g) {
    if (inherits(g, "gTree")) {
      for (nm in names(g$children)) g$children[[nm]] <- mirror(g$children[[nm]])
    } else {
      for (nm in intersect(c("x", "x0", "x1"), names(g))) {
        g[[nm]] <- grid::unit(1, "npc") - g[[nm]]
      }
    }
    g
  }

  ggplot2::ggproto(
    "FacetZoomSide", facet,
    draw_panels = function(self, ...) {
      final <- ggplot2::ggproto_parent(ggforce::FacetZoom, self)$draw_panels(...)
      is_ind <- final$layout$name == "zoom-indicator"
      # ggforce: magnified panel (columns 1-3), space (4), full plot (5-7)
      if (ncol(final) != 7L || nrow(final) != 3L || sum(is_ind) != 1L) {
        warning("facet_zoom_side(): this zoom is not drawn side by side; ",
                "the layout of ggforce is kept.", call. = FALSE)
        return(final)
      }
      to <- c(5L, 6L, 7L, 4L, 1L, 2L, 3L)        # new column of each old one
      final$layout$l[!is_ind] <- to[final$layout$l[!is_ind]]
      final$layout$r[!is_ind] <- to[final$layout$r[!is_ind]]
      final$widths <- final$widths[c(5L, 6L, 7L, 4L, 1L, 2L, 3L)]
      i <- which(is_ind)
      final$grobs[[i]] <- mirror(final$grobs[[i]])
      final
    }
  )
}
