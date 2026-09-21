# Internal boundary-corrected kernel-density estimator on [0, 1].
.boundary_density_01 <- function(values, adjust = 1, n = 512L) {

  bandwidth <- stats::bw.nrd0(values)

  # bw.nrd0() is zero when all observations are identical.
  if (!is.finite(bandwidth) || bandwidth <= 0) {
    bandwidth <- 0.05
  }

  bandwidth <- bandwidth * adjust

  # Reflection around both boundaries.
  reflected_values <- c(
    values,
    -values,
    2 - values
  )

  estimate <- stats::density(
    reflected_values,
    bw = bandwidth,
    n = n,
    from = 0,
    to = 1,
    cut = 0
  )

  data.frame(
    theta = estimate$x,
    density = 3 * estimate$y
  )
}


#' Plot smooth bivariate angular densities
#'
#' Produces boundary-corrected kernel-density estimates of the first angular
#' component for selected entities in a bivariate angular-data object.
#' Because the angular components sum to one, the first component completely
#' determines the position on the bivariate simplex.
#'
#' @param x An object returned by [angular_data()] containing exactly two
#'   variables.
#' @param entities A character vector containing the entities to plot.
#'   The vector may contain one or more entities. If `NULL`, all entities
#'   are plotted.
#' @param variable_labels Optional character vector of length two giving
#'   user-facing labels for the variables. By default, the variable names
#'   stored in `x` are used.
#' @param adjust Positive numeric bandwidth multiplier. Values larger than one
#'   produce smoother density estimates, while values below one produce less
#'   smoothing.
#' @param n Number of equally spaced evaluation points on the interval
#'   \eqn{[0,1]}.
#' @param linewidth Width of the density curves.
#' @param alpha Opacity of the shaded density areas.
#'
#' @return A `ggplot` object.
#'
#' @details
#' The horizontal coordinate is the first angular component. A value near one
#' indicates dominance of the first variable, a value near zero indicates
#' dominance of the second variable, and a value near one half indicates
#' comparable contributions from both variables.
#'
#' Boundary correction is performed by reflecting the angular observations
#' around zero and one before applying a Gaussian kernel-density estimator.
#'
#' @examples
#' data(finance_data)
#'
#' finance_angular <- angular_data(
#'   data = finance_data,
#'   id = "name",
#'   vars = c("X1", "X2"),
#'   extreme_fraction = 0.05,
#'   margins = "empirical"
#' )
#'
#' plot_angular_density(
#'   finance_angular,
#'   entities = c("Canada", "Japan")
#' )
#'
#' @export
#' @importFrom rlang .data
plot_angular_density <- function(
    x,
    entities = NULL,
    variable_labels = NULL,
    adjust = 1,
    n = 512L,
    linewidth = 1,
    alpha = 0.18) {

  if (!inherits(x, "angular_data")) {
    stop(
      "`x` must be an object returned by `angular_data()`.",
      call. = FALSE
    )
  }

  if (length(x) == 0L) {
    stop(
      "`x` does not contain any entities.",
      call. = FALSE
    )
  }

  settings <- attr(x, "settings")
  variables <- settings$variables

  if (
    length(variables) != 2L ||
    any(vapply(
      x,
      function(entity) {
        !is.matrix(entity$theta_extreme) ||
          ncol(entity$theta_extreme) != 2L
      },
      logical(1)
    ))
  ) {
    stop(
      "`plot_angular_density()` requires exactly two variables.",
      call. = FALSE
    )
  }

  available_entities <- names(x)

  if (
    is.null(available_entities) ||
    anyNA(available_entities) ||
    any(!nzchar(available_entities))
  ) {
    stop(
      "`x` must contain named entities.",
      call. = FALSE
    )
  }

  if (is.null(entities)) {
    entities <- available_entities
  } else {
    if (
      !is.character(entities) ||
      length(entities) == 0L ||
      anyNA(entities) ||
      any(!nzchar(entities))
    ) {
      stop(
        "`entities` must be a non-empty character vector or `NULL`.",
        call. = FALSE
      )
    }

    entities <- unique(entities)

    missing_entities <- setdiff(
      entities,
      available_entities
    )

    if (length(missing_entities) > 0L) {
      stop(
        "Unknown ",
        if (length(missing_entities) == 1L) {
          "entity: "
        } else {
          "entities: "
        },
        paste(missing_entities, collapse = ", "),
        ".",
        call. = FALSE
      )
    }
  }

  if (is.null(variable_labels)) {
    variable_labels <- variables
  }

  if (
    !is.character(variable_labels) ||
    length(variable_labels) != 2L ||
    anyNA(variable_labels) ||
    any(!nzchar(variable_labels))
  ) {
    stop(
      "`variable_labels` must be a character vector of length two.",
      call. = FALSE
    )
  }

  if (
    !is.numeric(adjust) ||
    length(adjust) != 1L ||
    !is.finite(adjust) ||
    adjust <= 0
  ) {
    stop(
      "`adjust` must be one positive finite number.",
      call. = FALSE
    )
  }

  if (
    !is.numeric(n) ||
    length(n) != 1L ||
    !is.finite(n) ||
    n < 64 ||
    n != as.integer(n)
  ) {
    stop(
      "`n` must be one integer greater than or equal to 64.",
      call. = FALSE
    )
  }

  if (
    !is.numeric(linewidth) ||
    length(linewidth) != 1L ||
    !is.finite(linewidth) ||
    linewidth <= 0
  ) {
    stop(
      "`linewidth` must be one positive finite number.",
      call. = FALSE
    )
  }

  if (
    !is.numeric(alpha) ||
    length(alpha) != 1L ||
    !is.finite(alpha) ||
    alpha < 0 ||
    alpha > 1
  ) {
    stop(
      "`alpha` must be between zero and one.",
      call. = FALSE
    )
  }

  density_rows <- lapply(
    entities,
    function(entity_name) {

      theta <- x[[entity_name]]$theta_extreme[, 1]

      theta <- theta[
        is.finite(theta) &
          theta >= 0 &
          theta <= 1
      ]

      if (length(theta) < 2L) {
        stop(
          "Entity `",
          entity_name,
          "` has fewer than two valid extreme angular observations.",
          call. = FALSE
        )
      }

      estimate <- .boundary_density_01(
        values = theta,
        adjust = adjust,
        n = as.integer(n)
      )

      estimate$entity <- entity_name
      estimate
    }
  )

  density_data <- do.call(
    rbind,
    density_rows
  )

  row.names(density_data) <- NULL

  density_data$entity <- factor(
    density_data$entity,
    levels = entities
  )

  ggplot2::ggplot(
    density_data,
    ggplot2::aes(
      x = .data$theta,
      y = .data$density,
      colour = .data$entity,
      fill = .data$entity,
      group = .data$entity
    )
  ) +
    ggplot2::geom_area(
      position = "identity",
      alpha = alpha,
      colour = NA
    ) +
    ggplot2::geom_line(
      linewidth = linewidth
    ) +
    ggplot2::scale_x_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, by = 0.25),
      expand = ggplot2::expansion(
        mult = c(0.01, 0.01)
      )
    ) +
    ggplot2::labs(
      title = "Bivariate angular densities",
      subtitle = paste0(
        "0 = ",
        variable_labels[2],
        " dominance; 1 = ",
        variable_labels[1],
        " dominance"
      ),
      x = paste0(
        "Angular weight of ",
        variable_labels[1]
      ),
      y = "Density",
      colour = "Entity",
      fill = "Entity"
    ) +
    ggplot2::theme_bw(
      base_size = 12
    ) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        face = "bold"
      ),
      legend.position = "right"
    )
}
