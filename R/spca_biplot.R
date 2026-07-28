#' Biplot of a spatial PCA
#'
#' @description
#' Builds a biplot from the spatial principal component analysis computed by
#' [kmspc()]. Sites are drawn as points using their coordinates on the
#' retained spatial components, and variables as arrows from the origin using
#' their loadings.
#'
#' The biplot complements the clustering output: the angles between arrows
#' approximate the correlations among the original variables, the length of an
#' arrow indicates how well the plotted plane represents that variable, and the
#' position of a site relative to an arrow indicates its relative value for
#' that variable. When management zones are mapped onto the points, it also
#' shows which variables drive the separation between zones.
#'
#' @param x a list returned by [kmspc()].
#'
#' @param axes \code{numeric} vector of length two with the spatial components
#'   to be plotted.
#'
#' @param cluster optional. Either a \code{character} with the name of one of
#'   the columns of \code{x$cluster} (for example \code{"Cluster_3"}), or a
#'   vector with one value per site. Points are coloured according to it.
#'
#' @param arrow_scale \code{numeric}. Factor applied to the loadings so that the
#'   arrows are legible next to the cloud of sites. If \code{NULL} (default) it
#'   is computed so that the longest arrow spans about 85\% of the point cloud.
#'   Because the same factor is applied to every arrow, it does not alter their
#'   interpretation.
#'
#' @param point_size,point_alpha \code{numeric}. Size and opacity of the points.
#'
#' @param label_size \code{numeric}. Size of the variable labels.
#'
#' @details
#' Note that the sign of a component is arbitrary: the eigendecomposition fixes
#' the direction of each axis but not its orientation, so two runs may produce
#' mirrored biplots without any change in the conclusions. Interpretations
#' should therefore be phrased in terms of relative positions, that is, which
#' variables oppose each other and which go together, rather than in terms of
#' absolute signs.
#'
#' The correlations suggested by the angles between arrows are computed treating
#' the sites as independent observations. With spatially autocorrelated layers
#' that assumption does not hold, so the magnitudes remain a valid description
#' of the observed association but their statistical significance is
#' misleading. See [spatial_t_test()] for a test that corrects the degrees of
#' freedom by the effective sample size.
#'
#' @return A \code{ggplot} object, which can be further modified with the usual
#'   \code{ggplot2} functions.
#'
#' @seealso [kmspc()], [spatial_t_test()]
#'
#' @export
#' @example inst/examples/spca_biplot.R
#'
spca_biplot <- function(
  x,
  axes = c(1, 2),
  cluster = NULL,
  arrow_scale = NULL,
  point_size = 1,
  point_alpha = 0.6,
  label_size = 3.2
) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop(
      "Package 'ggplot2' is needed for spca_biplot(). ",
      "Please install it with install.packages('ggplot2').",
      call. = FALSE
    )
  }

  spca <- x[["pca_results"]]

  if (is.null(spca) || is.null(spca[["scores"]])) {
    stop(
      "'x' does not contain spatial PCA results. ",
      "It must be the output of kmspc().",
      call. = FALSE
    )
  }

  if (length(axes) != 2 || !is.numeric(axes)) {
    stop("'axes' must be a numeric vector of length two", call. = FALSE)
  }

  scores <- spca[["scores"]]
  loadings <- spca[["eigenvectors_used"]]

  if (max(axes) > ncol(scores)) {
    stop(
      "Only ",
      ncol(scores),
      " spatial component(s) were retained, so 'axes' cannot exceed that ",
      "number. Increase 'explainedVariance' in kmspc() to retain more ",
      "components.",
      call. = FALSE
    )
  }

  sites <- data.frame(
    axis_x = scores[[axes[1]]],
    axis_y = scores[[axes[2]]]
  )

  arrows <- data.frame(
    arrow_x = loadings[[axes[1]]],
    arrow_y = loadings[[axes[2]]],
    variable = rownames(loadings)
  )

  # The arrows are rescaled so that they are legible next to the cloud of
  # sites; a single common factor preserves their relative lengths and angles.
  if (is.null(arrow_scale)) {
    max_site <- max(abs(c(sites$axis_x, sites$axis_y)), na.rm = TRUE)
    max_arrow <- max(abs(c(arrows$arrow_x, arrows$arrow_y)), na.rm = TRUE)
    arrow_scale <- if (max_arrow > 0) 0.85 * max_site / max_arrow else 1
  }

  arrows$arrow_x <- arrows$arrow_x * arrow_scale
  arrows$arrow_y <- arrows$arrow_y * arrow_scale

  # Optional grouping of the sites
  zone <- NULL
  if (!is.null(cluster)) {
    if (is.character(cluster) && length(cluster) == 1) {
      available <- x[["cluster"]]
      if (is.null(available)) {
        stop("'x' does not contain cluster assignments", call. = FALSE)
      }
      available <- as.data.frame(available)
      if (!cluster %in% names(available)) {
        stop(
          "'",
          cluster,
          "' is not one of the available clusterings: ",
          paste(names(available), collapse = ", "),
          call. = FALSE
        )
      }
      zone <- available[[cluster]]
    } else {
      zone <- cluster
    }

    # kmspc() keeps the rows dropped for having missing values, so the cluster
    # vector may be longer than the matrix of scores.
    if (length(zone) != nrow(sites)) {
      zone <- stats::na.omit(zone)
    }
    if (length(zone) != nrow(sites)) {
      stop(
        "'cluster' has ",
        length(zone),
        " values but there are ",
        nrow(sites),
        " sites",
        call. = FALSE
      )
    }
    sites$zone <- as.factor(zone)
  }

  explained <- spca[["spca_summary_results"]]
  axis_label <- function(i) {
    if (!is.null(explained) && "Prop" %in% names(explained)) {
      sprintf("%s (%.1f%%)", names(scores)[i], explained[["Prop"]][i])
    } else {
      names(scores)[i]
    }
  }

  out <- ggplot2::ggplot() +
    ggplot2::geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.3)

  if (is.null(zone)) {
    out <- out +
      ggplot2::geom_point(
        data = sites,
        ggplot2::aes(x = axis_x, y = axis_y),
        colour = "grey60",
        size = point_size,
        alpha = point_alpha
      )
  } else {
    out <- out +
      ggplot2::geom_point(
        data = sites,
        ggplot2::aes(x = axis_x, y = axis_y, colour = zone),
        size = point_size,
        alpha = point_alpha
      ) +
      ggplot2::labs(colour = "Zone")
  }

  out +
    ggplot2::geom_segment(
      data = arrows,
      ggplot2::aes(x = 0, y = 0, xend = arrow_x, yend = arrow_y),
      arrow = ggplot2::arrow(length = ggplot2::unit(0.18, "cm")),
      colour = "grey15",
      linewidth = 0.5
    ) +
    ggplot2::geom_text(
      data = arrows,
      ggplot2::aes(x = arrow_x * 1.12, y = arrow_y * 1.12, label = variable),
      size = label_size,
      fontface = "bold"
    ) +
    ggplot2::coord_equal() +
    ggplot2::labs(x = axis_label(axes[1]), y = axis_label(axes[2])) +
    ggplot2::theme_bw()
}


# Columns built inside spca_biplot() and referenced within ggplot2::aes().
# Declared here so that R CMD check does not report them as undefined globals.
utils::globalVariables(
  c("axis_x", "axis_y", "arrow_x", "arrow_y", "variable", "zone")
)
