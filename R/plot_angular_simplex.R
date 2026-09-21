# Convert three-component compositions to Cartesian coordinates.
.simplex_coordinates <- function(theta) {

  theta <- as.matrix(theta)

  totals <- rowSums(theta)

  if (
    any(!is.finite(theta)) ||
    any(theta < 0) ||
    any(!is.finite(totals)) ||
    any(totals <= 0)
  ) {
    stop(
      "Angular coordinates must be finite, non-negative, and have positive row sums.",
      call. = FALSE
    )
  }

  # Normalize defensively in case of small numerical deviations.
  theta <- theta / totals

  data.frame(
    simplex_x = theta[, 3L] + 0.5 * theta[, 2L],
    simplex_y = sqrt(3) / 2 * theta[, 2L]
  )
}


# Construct the internal simplex grid.
.simplex_grid <- function(
    levels = c(0.25, 0.50, 0.75)) {

  segments <- lapply(
    levels,
    function(level) {

      endpoints <- rbind(
        # Constant second component
        c(1 - level, level, 0),
        c(0, level, 1 - level),

        # Constant first component
        c(level, 1 - level, 0),
        c(level, 0, 1 - level),

        # Constant third component
        c(1 - level, 0, level),
        c(0, 1 - level, level)
      )

      coordinates <- .simplex_coordinates(
        endpoints
      )

      data.frame(
        x = coordinates$simplex_x[c(1L, 3L, 5L)],
        y = coordinates$simplex_y[c(1L, 3L, 5L)],
        xend = coordinates$simplex_x[c(2L, 4L, 6L)],
        yend = coordinates$simplex_y[c(2L, 4L, 6L)]
      )
    }
  )

  grid <- do.call(
    rbind,
    segments
  )

  row.names(grid) <- NULL
  grid
}


#' Plot trivariate angular observations on the simplex
#'
#' Projects three-component angular observations onto an equilateral triangle.
#' Observations from one or more selected entities are distinguished using
#' colour and may either be overlaid in the same triangle or displayed in
#' separate panels.
#'
#' @param x An object returned by [angular_data()] containing exactly three
#'   variables.
#' @param entities A character vector containing the entities to plot.
#'   The vector may contain one or more entities. If `NULL`, all entities
#'   are plotted.
#' @param variable_labels Optional character vector of length three containing
#'   the labels displayed at the triangle vertices. By default, the variable
#'   names stored in `x` are used.
#' @param point_size Positive numeric size of the angular observations.
#' @param alpha Point opacity between zero and one.
#' @param facet Logical value. If `FALSE`, observations from all selected
#'   entities are overlaid in one triangle. If `TRUE`, one triangle is shown
#'   for each entity.
#' @param grid Logical value indicating whether simplex grid lines should be
#'   displayed.
#'
#' @return A `ggplot` object.
#'
#' @details
#' For an angular composition
#' \eqn{(\theta_1,\theta_2,\theta_3)}, the Cartesian projection is
#'
#' \deqn{
#' x = \theta_3 + \theta_2/2,\qquad
#' y = \sqrt{3}\theta_2/2.
#' }
#'
#' Consequently, the first variable is represented by the bottom-left vertex,
#' the second variable by the top vertex, and the third variable by the
#' bottom-right vertex.
#'
#' @examples
#' example_data <- data.frame(
#'   entity = rep(c("A", "B"), each = 30),
#'   X1 = c(seq_len(30), rev(seq_len(30))),
#'   X2 = c(seq_len(30)^1.2, seq_len(30)^0.8),
#'   X3 = c(rev(seq_len(30))^0.9, seq_len(30)^1.1)
#' )
#'
#' example_angular <- angular_data(
#'   data = example_data,
#'   id = "entity",
#'   vars = c("X1", "X2", "X3"),
#'   extreme_fraction = 0.20,
#'   margins = "empirical"
#' )
#'
#' plot_angular_simplex(
#'   example_angular,
#'   entities = c("A", "B")
#' )
#'
#' @export
#' @importFrom rlang .data
plot_angular_simplex <- function(
    x,
    entities = NULL,
    variable_labels = NULL,
    point_size = 1.5,
    alpha = 0.55,
    facet = FALSE,
    grid = TRUE) {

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
    length(variables) != 3L ||
    any(vapply(
      x,
      function(entity) {
        !is.matrix(entity$theta_extreme) ||
          ncol(entity$theta_extreme) != 3L
      },
      logical(1)
    ))
  ) {
    stop(
      "`plot_angular_simplex()` requires exactly three variables.",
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
    length(variable_labels) != 3L ||
    anyNA(variable_labels) ||
    any(!nzchar(variable_labels))
  ) {
    stop(
      "`variable_labels` must be a character vector of length three.",
      call. = FALSE
    )
  }

  if (
    !is.numeric(point_size) ||
    length(point_size) != 1L ||
    !is.finite(point_size) ||
    point_size <= 0
  ) {
    stop(
      "`point_size` must be one positive finite number.",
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

  if (
    !is.logical(facet) ||
    length(facet) != 1L ||
    is.na(facet)
  ) {
    stop(
      "`facet` must be `TRUE` or `FALSE`.",
      call. = FALSE
    )
  }

  if (
    !is.logical(grid) ||
    length(grid) != 1L ||
    is.na(grid)
  ) {
    stop(
      "`grid` must be `TRUE` or `FALSE`.",
      call. = FALSE
    )
  }

  point_rows <- lapply(
    entities,
    function(entity_name) {

      theta <- x[[entity_name]]$theta_extreme

      if (nrow(theta) == 0L) {
        stop(
          "Entity `",
          entity_name,
          "` does not contain any extreme angular observations.",
          call. = FALSE
        )
      }

      coordinates <- .simplex_coordinates(
        theta
      )

      data.frame(
        entity = entity_name,
        as.data.frame(
          theta,
          check.names = FALSE
        ),
        coordinates,
        check.names = FALSE,
        stringsAsFactors = FALSE
      )
    }
  )

  point_data <- do.call(
    rbind,
    point_rows
  )

  row.names(point_data) <- NULL

  point_data$entity <- factor(
    point_data$entity,
    levels = entities
  )

  triangle <- data.frame(
    x = c(0, 1, 0.5, 0),
    y = c(0, 0, sqrt(3) / 2, 0)
  )

  vertex_labels <- data.frame(
    x = c(
      -0.025,
      0.5,
      1.025
    ),
    y = c(
      -0.025,
      sqrt(3) / 2 + 0.035,
      -0.025
    ),
    label = c(
      variable_labels[1L],
      variable_labels[2L],
      variable_labels[3L]
    ),
    hjust = c(
      1,
      0.5,
      0
    ),
    vjust = c(
      1,
      0,
      1
    ),
    stringsAsFactors = FALSE
  )

  plot <- ggplot2::ggplot(
    point_data,
    ggplot2::aes(
      x = .data$simplex_x,
      y = .data$simplex_y,
      colour = .data$entity
    )
  )

  if (grid) {
    grid_segments <- .simplex_grid()

    plot <- plot +
      ggplot2::geom_segment(
        data = grid_segments,
        ggplot2::aes(
          x = .data$x,
          y = .data$y,
          xend = .data$xend,
          yend = .data$yend
        ),
        linewidth = 0.3,
        colour = "grey85",
        inherit.aes = FALSE
      )
  }

  plot <- plot +
    ggplot2::geom_path(
      data = triangle,
      ggplot2::aes(
        x = .data$x,
        y = .data$y
      ),
      linewidth = 0.9,
      colour = "grey20",
      inherit.aes = FALSE
    ) +
    ggplot2::geom_point(
      size = point_size,
      alpha = alpha,
      show.legend = length(entities) > 1L
    ) +
    ggplot2::geom_text(
      data = vertex_labels,
      ggplot2::aes(
        x = .data$x,
        y = .data$y,
        label = .data$label,
        hjust = .data$hjust,
        vjust = .data$vjust
      ),
      size = 4.3,
      fontface = "bold",
      inherit.aes = FALSE
    ) +
    ggplot2::coord_equal(
      xlim = c(-0.15, 1.15),
      ylim = c(
        -0.11,
        sqrt(3) / 2 + 0.11
      ),
      expand = FALSE,
      clip = "off"
    ) +
    ggplot2::labs(
      title = "Trivariate angular observations",
      subtitle = if (facet) {
        "One simplex per entity"
      } else {
        "Selected entities are distinguished by colour"
      },
      colour = "Entity"
    ) +
    ggplot2::theme_void(
      base_size = 13
    ) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        face = "bold"
      ),
      legend.position = "right",
      plot.margin = ggplot2::margin(
        12,
        25,
        12,
        25
      )
    )

  if (facet) {
    plot <- plot +
      ggplot2::facet_wrap(
        ggplot2::vars(
          .data$entity
        )
      ) +
      ggplot2::theme(
        strip.text = ggplot2::element_text(
          face = "bold",
          size = 11
        ),
        panel.spacing = grid::unit(
          2,
          "lines"
        )
      )
  }

  plot
}
