#' Runs Declustering of Radial Exceedances
#'
#' Reduces serially dependent radial exceedances to one angular observation
#' per extreme event. Within each entity, exceedances whose times are
#' separated by at most `run_length` time units are assigned to the same
#' event, and only the exceedance with the largest radial component of each
#' event is retained.
#'
#' @param x An object created by [angular_data()].
#' @param time A vector of observation times aligned with the rows of the
#'   data frame supplied to [angular_data()], for example its date column.
#'   `Date`, `POSIXct`, and numeric vectors are accepted. Times are converted
#'   with [as.numeric()], so `Date` differences are measured in days and
#'   `POSIXct` differences in seconds.
#' @param run_length Positive number. Two successive exceedances belong to
#'   the same event when their times differ by at most `run_length`.
#'
#' @details
#' Declustering is applied after the radial threshold has been selected by
#' [angular_data()]; the threshold itself is unchanged. If several
#' exceedances of one event share the largest radial value, the earliest is
#' retained. Times must be unique within each entity.
#'
#' @return An object of class `angular_data` in which, for every entity,
#'   `extreme`, `theta_extreme`, and `row_indices` refer to the retained
#'   event maxima only. Each entity also gains `n_exceedances`, the number of
#'   radial exceedances before declustering. The run length is recorded in
#'   the `"settings"` attribute.
#'
#' @examples
#' example_data <- data.frame(
#'   site = "A",
#'   day = 1:12,
#'   x = c(1, 9, 8, 3, 2, 1.5, 7, 1.2, 1.1, 2.5, 10, 9.5),
#'   y = c(2, 8, 9, 1, 2.2, 1.3, 6, 2.1, 1.4, 1.6, 9.5, 10)
#' )
#'
#' # Five exceedances (days 2, 3, 7, 11 and 12) ...
#' angular <- angular_data(
#'   example_data,
#'   id = "site",
#'   vars = c("x", "y"),
#'   extreme_fraction = 0.4
#' )
#'
#' # ... form three events when exceedances at most one day apart are merged.
#'
#' events <- decluster_runs(angular, time = example_data$day, run_length = 1)
#'
#' angular$A$row_indices
#' events$A$row_indices
#'
#' @export
decluster_runs <- function(x, time, run_length = 3) {

  if (!inherits(x, "angular_data")) {
    stop("x must be an angular_data object.", call. = FALSE)
  }

  settings <- attr(x, "settings")

  if (!is.null(settings$declustering)) {
    stop("x has already been declustered.", call. = FALSE)
  }

  if (!is.numeric(run_length) || length(run_length) != 1L ||
      !is.finite(run_length) || run_length <= 0) {
    stop("run_length must be one positive number.", call. = FALSE)
  }

  time_numeric <- suppressWarnings(as.numeric(time))

  if (length(time_numeric) != length(time) || length(time_numeric) == 0L) {
    stop("time must be a Date, POSIXct, or numeric vector.", call. = FALSE)
  }

  max_row <- max(unlist(lapply(x, function(entity) entity$row_indices)),
                 0L)

  if (length(time_numeric) < max_row) {
    stop(
      "time must be aligned with the rows of the data supplied to ",
      "angular_data().",
      call. = FALSE
    )
  }

  result <- lapply(names(x), function(entity_name) {
    entity <- x[[entity_name]]
    positions <- which(entity$extreme)
    times <- time_numeric[entity$row_indices]

    if (anyNA(times) || any(!is.finite(times))) {
      stop("Missing or infinite times for entity '", entity_name, "'.",
           call. = FALSE)
    }

    if (anyDuplicated(times)) {
      stop("Duplicated times for entity '", entity_name, "'.",
           call. = FALSE)
    }

    keep <- integer(0)

    if (length(positions) > 0L) {
      chronological <- order(times)
      positions <- positions[chronological]
      times <- times[chronological]

      event <- cumsum(c(TRUE, diff(times) > run_length))

      keep <- vapply(
        split(positions, event),
        function(members) {
          members[which.max(entity$radial[members])]
        },
        integer(1)
      )
    }

    keep <- sort(keep)
    selected <- seq_along(entity$extreme) %in% keep
    row_map <- which(entity$extreme)

    entity$n_exceedances <- sum(entity$extreme)
    entity$row_indices <- entity$row_indices[match(keep, row_map)]
    entity$extreme <- selected
    entity$theta_extreme <- entity$theta[selected, , drop = FALSE]
    entity
  })

  names(result) <- names(x)

  settings$declustering <- list(run_length = run_length)
  attr(result, "settings") <- settings
  class(result) <- class(x)

  result
}
