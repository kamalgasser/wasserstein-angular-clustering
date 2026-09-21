wasserstein_1d <- function(x, y) {
  if (!is.numeric(x) || !is.numeric(y) ||
      length(x) == 0L || length(y) == 0L ||
      any(!is.finite(x)) || any(!is.finite(y))) {
    stop(
      "x and y must be nonempty, finite numeric vectors.",
      call. = FALSE
    )
  }

  probability_breaks <- sort(unique(c(
    seq(0, 1, length.out = length(x) + 1L),
    seq(0, 1, length.out = length(y) + 1L)
  )))

  interval_weights <- diff(probability_breaks)
  midpoints <- (
    utils::head(probability_breaks, -1L) +
      utils::tail(probability_breaks, -1L)
  ) / 2

  qx <- stats::quantile(
    x, probs = midpoints, type = 1, names = FALSE
  )

  qy <- stats::quantile(
    y, probs = midpoints, type = 1, names = FALSE
  )

  sum(interval_weights * abs(qx - qy))
}


wasserstein_points <- function(x, y) {
  if (!is.matrix(x) || !is.matrix(y) ||
      !is.numeric(x) || !is.numeric(y)) {
    stop("x and y must be numeric matrices.", call. = FALSE)
  }

  if (nrow(x) == 0L || nrow(y) == 0L ||
      ncol(x) == 0L || ncol(y) == 0L) {
    stop("Point matrices must have at least one row and column.",
         call. = FALSE)
  }

  if (ncol(x) != ncol(y)) {
    stop("Point matrices must have the same number of columns.",
         call. = FALSE)
  }

  if (any(!is.finite(x)) || any(!is.finite(y))) {
    stop("Point matrices must contain only finite values.",
         call. = FALSE)
  }

  if (ncol(x) == 1L) {
    return(wasserstein_1d(x[, 1L], y[, 1L]))
  }

  a <- transport::wpp(
    x,
    mass = rep(1 / nrow(x), nrow(x))
  )

  b <- transport::wpp(
    y,
    mass = rep(1 / nrow(y), nrow(y))
  )

  transport::wasserstein(
    a, b,
    p = 1,
    method = "networkflow"
  )
}

angular_coordinates <- function(theta,
                                geometry = c("aitchison", "simplex")) {
  geometry <- match.arg(geometry)

  if (geometry == "aitchison") {
    log_theta <- log(theta)
    coordinates <- sweep(
      log_theta, 1L, rowMeans(log_theta), "-"
    )
  } else {
    coordinates <- theta
  }

  if (ncol(coordinates) == 2L) {
    coordinates <- matrix(
      (coordinates[, 1L] - coordinates[, 2L]) / sqrt(2),
      ncol = 1L
    )
  }

  coordinates
}

#' Compute Distances Between Angular Distributions
#'
#' Computes empirical Wasserstein distances of order one between
#' the selected angular distributions of different entities.
#'
#' @param angular An object created by [angular_data()].
#' @param geometry Either `"aitchison"` (default), using Aitchison
#'   ground distances, or `"simplex"`, using Euclidean ground distances
#'   between the original angular coordinates.
#'
#' @details
#' Bivariate angular observations are represented in one dimension,
#' preserving the chosen ground distance. Their Wasserstein distances
#' are calculated by exact integration of empirical quantile functions.
#' For three or more variables, distances are computed using
#' the transport package. Each selected observation receives equal
#' probability mass within its entity. Unequal sample sizes are supported.
#'
#' @return A standard `dist` object labelled with entity names,
#'   compatible with [stats::hclust()] and [cluster::pam()].
#'
#' @export
angular_distance <- function(
    angular,
    geometry = c("aitchison", "simplex")
) {
  geometry <- match.arg(geometry)

  if (!inherits(angular, "angular_data")) {
    stop("angular must be an angular_data object.", call. = FALSE)
  }

  if (length(angular) < 2L) {
    stop("At least two entities are needed to compute distances.",
         call. = FALSE)
  }

  coordinates <- lapply(angular, function(entity) {
    angular_coordinates(entity$theta_extreme, geometry = geometry)
  })

  n <- length(coordinates)
  entities <- names(angular)

  distance_matrix <- matrix(
    0,
    nrow = n,
    ncol = n,
    dimnames = list(entities, entities)
  )

  for (i in seq_len(n - 1L)) {
    for (j in seq.int(i + 1L, n)) {
      value <- wasserstein_points(
        coordinates[[i]],
        coordinates[[j]]
      )

      distance_matrix[i, j] <- value
      distance_matrix[j, i] <- value
    }
  }

  result <- stats::as.dist(distance_matrix)

  attr(result, "angular_settings") <- list(
    geometry = geometry,
    wasserstein_p = 1,
    preparation = attr(angular, "settings")
  )

  return(result)
}
