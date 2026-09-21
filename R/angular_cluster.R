#' Cluster Entities from a Distance Object
#'
#' Clusters entities using partitioning around medoids (PAM)
#' or hierarchical clustering.
#'
#' @param d A standard `dist` object containing finite, nonnegative
#'   distances, such as the output of [angular_distance()].
#' @param k Number of clusters. Must be an integer between two and
#'   the number of entities minus one.
#' @param method Either `"pam"` (default) or `"hierarchical"`.
#' @param linkage Hierarchical linkage: `"average"` (default),
#'   `"complete"`, or `"single"`. Used only for hierarchical clustering.
#'
#' @return An object of class `angular_cluster` containing:
#' \describe{
#'   \item{cluster}{Cluster assignments, named when input labels are present.}
#'   \item{model}{The original model returned by [cluster::pam()]
#'     or [stats::hclust()].}
#'   \item{distance}{The input distance object.}
#'   \item{settings}{The number of clusters, clustering method,
#'     and hierarchical linkage when applicable.}
#' }
#'
#' @export
angular_cluster <- function(d,
                            k,
                            method = c("pam", "hierarchical"),
                            linkage = c("average", "complete", "single")) {
  method <- match.arg(method)
  linkage <- match.arg(linkage)
  if (!inherits(d, "dist")) {
    stop("d must be a standard dist object.", call. = FALSE)
  }

  n <- attr(d, "Size")

  if (any(!is.finite(d)) || any(d < 0)) {
    stop("Distances must be finite and nonnegative.", call. = FALSE)
  }

  if (!is.numeric(k) || length(k) != 1L ||
      !is.finite(k) || k != floor(k) ||
      k < 2L || k >= n) {
    stop(
      "k must be an integer between 2 and the number of entities minus 1.",
      call. = FALSE
    )
  }
  if (method == "pam") {
    model <- cluster::pam(d, k = k, diss = TRUE)
    groups <- model$clustering
  } else {
    model <- stats::hclust(d, method = linkage)
    groups <- stats::cutree(model, k = k)
  }

  result <- list(
    cluster = groups,
    model = model,
    distance = d,
    settings = list(
      k = k,
      method = method,
      linkage = if (method == "hierarchical") linkage else NULL
    )
  )

  class(result) <- c("angular_cluster", "list")

  return(result)

}

#' Silhouette Diagnostics for Angular Clustering
#'
#' @param x An object created by angular_cluster().
#' @param ... Additional arguments passed to cluster::silhouette().
#' @return A standard silhouette object from the cluster package.
#' @importFrom cluster silhouette
#' @export
silhouette.angular_cluster <- function(x, ...) {
  cluster::silhouette(x$cluster, x$distance, ...)
}

#' Print Angular Clustering Results
#'
#' @param x An angular_cluster object.
#' @param ... Additional arguments.
#' @return The input object, invisibly.
#' @export
print.angular_cluster <- function(x, ...) {
  cat(
    "Angular clustering:", length(x$cluster), "entities;",
    x$settings$k, "clusters\n"
  )
  cat("Method:", x$settings$method, "\n")

  sizes <- table(x$cluster)

  overview <- data.frame(
    cluster = names(sizes),
    entities = as.integer(sizes)
  )

  print(overview, row.names = FALSE)
  invisible(x)
}
