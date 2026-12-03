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
#'   margin separately within each entity using ranks divided by
#'   n + 1, followed by the standard Pareto transformation, or `"pareto"`,
#'   which leaves supplied values unchanged. With `"pareto"`, values must
#'   be at least one and users must ensure the margins are standard Pareto.
#' @param ties How tied values are ranked when `margins = "empirical"`:
#'   `"average"` (default) assigns average ranks, whereas `"random"` breaks
#'   ties at random, so that tied observations receive distinct ranks within
#'   their tie block. Random tie-breaking is useful for margins with point
#'   masses, for example many zero values. Ignored when `margins = "pareto"`.
#' @param seed Optional integer seed used when `ties = "random"`. When
#'   supplied, the ties of each entity are broken with an entity-specific
#'   seed derived from `seed` and the entity identifier, so the result for an
#'   entity does not depend on which other entities are analysed or on their
#'   order. The random-number state of the session is restored afterwards.
#'   When `NULL` (default), the current random-number stream is used.
#' @param quantile_type Integer between 1 and 9 passed as `type` to
#'   [stats::quantile()] when computing the radial threshold. The default,
#'   `7`, is the R default. The Swiss catchment application of the
#'   accompanying paper uses `8`.
#'
#' @details
#' Within each entity, observations are used in the order in which they
#' appear in `data`. When `ties = "random"`, this order matters for the
#' random draws, so time-series data should be sorted chronologically
#' within each entity.
#'
#' Serially dependent exceedances can be reduced to one observation per
#' extreme event with [decluster_runs()].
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
                         extreme_fraction = 0.10,
                         ties = c("average", "random"),
                         seed = NULL,
                         quantile_type = 7L) {
  margins <- match.arg(margins)
  ties <- match.arg(ties)

  if (!is.null(seed) &&
      (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed))) {
    stop("seed must be NULL or one finite number.", call. = FALSE)
  }

  if (!is.numeric(quantile_type) || length(quantile_type) != 1L ||
      !quantile_type %in% 1:9) {
    stop("quantile_type must be an integer between 1 and 9.", call. = FALSE)
  }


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

    if (ties == "random" && !is.null(seed)) {
      # Restore the caller's random-number state on exit.
      had_seed <- exists(".Random.seed", envir = globalenv(),
                         inherits = FALSE)
      if (had_seed) {
        old_seed <- get(".Random.seed", envir = globalenv(),
                        inherits = FALSE)
      }
      on.exit({
        if (had_seed) {
          assign(".Random.seed", old_seed, envir = globalenv())
        } else if (exists(".Random.seed", envir = globalenv(),
                          inherits = FALSE)) {
          rm(".Random.seed", envir = globalenv())
        }
      }, add = TRUE)
    }

    pareto_data <- lapply(entities, function(entity) {
      x <- grouped_data[[entity]]
      n <- nrow(x)

      if (ties == "random" && !is.null(seed)) {
        set.seed(entity_seed(seed, entity))
      }

      u <- vapply(
        seq_len(ncol(x)),
        function(j) {
          rank(x[, j], ties.method = ties) / (n + 1)
        },
        numeric(n)
      )

      colnames(u) <- colnames(x)

      1 / (1 - u)
    })

    names(pareto_data) <- entities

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
        type = quantile_type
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
    extreme_fraction = extreme_fraction,
    ties = if (margins == "empirical") ties else NULL,
    seed = if (margins == "empirical" && ties == "random") seed else NULL,
    quantile_type = as.integer(quantile_type)
  )

  class(angular_results) <- c("angular_data", "list")
  angular_results
}

# Entity-specific seed derived from a master seed and an entity identifier.
# It makes the random tie-breaking of one entity independent of the other
# entities (identical to the construction used for the paper's Swiss
# catchment application).
entity_seed <- function(master_seed, entity) {
  chars <- utf8ToInt(enc2utf8(as.character(entity)))
  id_hash <- sum(chars * seq_along(chars))

  as.integer(
    (as.double(master_seed) + as.double(id_hash) * 1009) %% 2147483000
  )
}

#' Subset Angular Data
#'
#' Selects entities of an `angular_data` object while keeping its class and
#' preparation settings.
#'
#' @param x An angular_data object.
#' @param i Entity names, positions, or a logical vector.
#' @return An `angular_data` object containing the selected entities.
#' @examples
#' example_data <- data.frame(
#'   station = rep(c("A", "B", "C"), each = 4),
#'   x = c(1, 2, 3, 4, 2, 3, 4, 5, 1, 3, 2, 4),
#'   y = c(2, 3, 4, 5, 1, 4, 2, 6, 2, 1, 4, 3)
#' )
#'
#' angular <- angular_data(example_data, "station", c("x", "y"))
#' angular[c("A", "C")]
#' @export
`[.angular_data` <- function(x, i) {
  settings <- attr(x, "settings")
  result <- unclass(x)[i]

  if (anyNA(names(result))) {
    stop("Unknown entities selected.", call. = FALSE)
  }

  attr(result, "settings") <- settings
  class(result) <- class(x)
  result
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

  if (identical(settings$ties, "random")) {
    cat("Ties broken at random",
        if (!is.null(settings$seed)) paste0("(seed ", settings$seed, ")"),
        "\n")
  }

  if (!is.null(settings$declustering)) {
    cat("Runs declustering: run length", settings$declustering$run_length,
        "| extremes are event maxima\n")
  }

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
