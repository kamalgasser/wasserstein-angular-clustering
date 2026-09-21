#' Prepare Angular Observations
#'
#' Computes radial and angular coordinates for each entity and selects
#' observations at or above an entity-specific radial threshold.
#'
#' @param data A data frame containing entity identifiers and measurements.
#' @param id A single string naming the entity identifier column.
#' @param vars A character vector naming at least two numeric measurement
#'   columns. Large values must represent the extremes of interest.
#' @param extreme_fraction Fraction used to determine the radial threshold.
#'   Must be greater than zero and at most one. Threshold ties are included,
#'   so the retained fraction can exceed the requested fraction.
#' @param margins Either `"empirical"` (default), which transforms each
#'   margin separately within each entity using average ranks divided by
#'   n + 1, followed by the standard Pareto transformation, or `"pareto"`,
#'   which leaves supplied values unchanged. With `"pareto"`, values must
#'   be at least one and users must ensure the margins are standard Pareto.
#'
#' @return An object of class `angular_data`: a named list with one element
#'   per entity. Each element contains `radial`, `theta`, `threshold`,
#'   `extreme`, `theta_extreme`, and `row_indices`. Row indices refer to
#'   the original input data frame. Preparation settings are stored in
#'   the `"settings"` attribute.
#'
#' @examples
#' example_data <- data.frame(
#'   station = rep(c("A", "B"), each = 4),
#'   x = c(1, 2, 3, 4, 2, 3, 4, 5),
#'   y = c(2, 3, 4, 5, 1, 4, 2, 6),
#'   z = c(3, 4, 5, 6, 3, 2, 5, 4)
#' )
#'
#' angular <- angular_data(
#'   example_data,
#'   id = "station",
#'   vars = c("x", "y", "z"),
#'   margins = "pareto",
#'   extreme_fraction = 0.5
#' )
#'
#' print(angular)
#' angular$A$theta_extreme
#'
#' @export
angular_data <- function(data,
                         id,
                         vars,
                         margins = c("empirical", "pareto"),
                         extreme_fraction = 0.10) {
  margins <- match.arg(margins)


  if (!is.data.frame(data)) {
    stop("data must be a data frame.", call. = FALSE)
  }

  if (!is.character(id) || length(id) != 1L || is.na(id)) {
    stop("id must be one column name, supplied as a string.", call. = FALSE)
  }

  if (!id %in% names(data)) {
    stop("The id column was not found in data.", call. = FALSE)
  }

  if (!is.character(vars) || length(vars) < 2L ||
      anyNA(vars) || anyDuplicated(vars)) {
    stop(
      "vars must contain at least two distinct column names.",
      call. = FALSE
    )
  }

  if (!all(vars %in% names(data))) {
    stop("Some measurement columns were not found in data.", call. = FALSE)
  }

  if (id %in% vars) {
    stop("The id column cannot also be a measurement column.", call. = FALSE)
  }

  if (!all(vapply(data[vars], is.numeric, logical(1)))) {
    stop("All measurement columns must be numeric.", call. = FALSE)
  }

  if (!is.numeric(extreme_fraction) ||
      length(extreme_fraction) != 1L ||
      !is.finite(extreme_fraction) ||
      extreme_fraction <= 0 || extreme_fraction > 1) {
    stop("extreme_fraction must be greater than 0 and at most 1.",
         call. = FALSE)
  }
  if (nrow(data) == 0L) {
    stop("data must contain at least one observation.", call. = FALSE)
  }

  entity_ids <- data[[id]]

  if (!is.character(entity_ids) &&
      !is.factor(entity_ids) &&
      !is.numeric(entity_ids)) {
    stop(
      "The id column must contain character, factor, or numeric identifiers.",
      call. = FALSE
    )
  }

  if (anyNA(entity_ids)) {
    stop("Entity identifiers cannot be missing.", call. = FALSE)
  }

  if (is.numeric(entity_ids) && any(!is.finite(entity_ids))) {
    stop("Numeric entity identifiers must be finite.", call. = FALSE)
  }

  entity_ids <- as.character(entity_ids)

  if (any(!nzchar(trimws(entity_ids)))) {
    stop("Entity identifiers cannot be empty or blank.", call. = FALSE)
  }

  measurements <- as.matrix(data[vars])

  if (any(!is.finite(measurements))) {
    stop(
      "Measurement columns cannot contain missing or infinite values.",
      call. = FALSE
    )
  }

  entities <- unique(entity_ids)

  grouped_data <- lapply(entities, function(entity) {
    measurements[entity_ids == entity, , drop = FALSE]
  })

  names(grouped_data) <- entities

  grouped_rows <- lapply(entities, function(entity) {
    which(entity_ids == entity)
  })

  names(grouped_rows) <- entities

  for (entity in entities) {
    x <- grouped_data[[entity]]

    if (nrow(x) < 2L) {
      stop(
        "Entity '", entity, "' must have at least two observations.",
        call. = FALSE
      )
    }

    constant_columns <- vapply(
      seq_len(ncol(x)),
      function(j) length(unique(x[, j])) < 2L,
      logical(1)
    )

    if (any(constant_columns)) {
      stop(
        "Entity '", entity, "' has constant measurement columns: ",
        paste(colnames(x)[constant_columns], collapse = ", "),
        ".",
        call. = FALSE
      )
    }
  }

  if (margins == "empirical") {

    pareto_data <- lapply(grouped_data, function(x) {
      n <- nrow(x)

      u <- vapply(
        seq_len(ncol(x)),
        function(j) {
          rank(x[, j], ties.method = "average") / (n + 1)
        },
        numeric(n)
      )

      colnames(u) <- colnames(x)

      1 / (1 - u)
    })

  } else {

    if (any(measurements < 1)) {
      stop(
        "With margins = 'pareto', all measurement values must be at least 1.",
        call. = FALSE
      )
    }

    pareto_data <- grouped_data
  }
  angular_results <- lapply(entities, function(entity) {
    z <- pareto_data[[entity]]
    radial <- rowSums(z)
    theta <- sweep(z, 1L, radial, "/")

    threshold <- unname(
      stats::quantile(
        radial,
        probs = 1 - extreme_fraction,
        type = 7
      )
    )

    extreme <- radial >= threshold

    list(
      radial = radial,
      theta = theta,
      threshold = threshold,
      extreme = extreme,
      theta_extreme = theta[extreme, , drop = FALSE],
      row_indices = grouped_rows[[entity]][extreme]
    )
  })
  names(angular_results) <- entities

  attr(angular_results, "settings") <- list(
    variables = vars,
    id = id,
    margins = margins,
    extreme_fraction = extreme_fraction
  )

  class(angular_results) <- c("angular_data", "list")
  return(angular_results)




  invisible(NULL)

}

#' Print Angular Data
#'
#' @param x An angular_data object.
#' @param ... Additional arguments.
#' @return The input object, invisibly.
#' @export
print.angular_data <- function(x, ...) {
  settings <- attr(x, "settings")

  cat(
    "Angular data:", length(x), "entities;",
    length(settings$variables), "variables\n"
  )
  cat(
    "Margins:", settings$margins,
    "| Requested extreme fraction:", settings$extreme_fraction, "\n"
  )

  overview <- data.frame(
    entity = names(x),
    observations = vapply(x, function(z) length(z$radial), integer(1)),
    extremes = vapply(x, function(z) sum(z$extreme), integer(1)),
    threshold = vapply(x, function(z) z$threshold, numeric(1)),
    row.names = NULL
  )

  print(overview, row.names = FALSE)
  invisible(x)
}
