###############################################################################
# simulate_bootstrap_k_selection_study.R
#
# Parallel, resumable simulation study for data-driven selection of K in WAC.
#
# Main factors:
#   p = 2 or 3; T = 100 or 1000 original observations;
#   K0 = 1, 3 or 6; hard or easy separation when K0 > 1.
#
# Designs:
#   1. concentration: symmetric Beta/Dirichlet angular measures;
#   2. shape: central/diffuse/bimodal measures for p = 2 and
#      positive/balanced/negative fixed-pairwise-chi measures for p = 3.
#
# Selectors:
#   1. cluster-specific bootstrap homogeneity test;
#   2. average silhouette width;
#   3. optional original global-maximum bootstrap test.
#
# The largest EXTREME_FRACTION of each sample is retained. For the bootstrap
# validation test, p = 3 uses a fast sliced-Wasserstein approximation while
# clustering continues to use the exact numerical Wasserstein distance.
#
# Every parallel worker saves one Monte Carlo replication. Re-running this
# script automatically skips completed replications, combines all results,
# and recreates the summaries and figures.
###############################################################################

# =============================================================================
# User settings
# =============================================================================

BASE_SEED <- 20261027L
N_REPLICATIONS <- 500L
N_BOOTSTRAP <- 199L
BATCH_SIZE <- 1L
ALPHA_TEST <- 0.05

P_VALUES <- c(2L, 3L)
SAMPLE_SIZES <- c(100L, 1000L)
TRUE_K_VALUES <- c(1L, 3L, 6L)
K_CANDIDATES <- 1:8

N_ENTITIES <- 30L
TRAIN_FRACTION <- 0.50
EXTREME_FRACTION <- 0.10
DELTA_HARD <- 0.30
DELTA_EASY <- 0.80

# Number of deterministic projections used by the p = 3 bootstrap statistic.
N_SLICES <- 32L

# This ablation is useful scientifically but roughly doubles bootstrap work.
RUN_GLOBAL_MAX_COMPARISON <- FALSE

TRANSPORT_METHOD <- "networkflow"

# Additional trivariate shape experiment.
CHI_TARGET <- c(chi12 = 0.45, chi13 = 0.45, chi23 = 0.45)
BERNSTEIN_ORDER <- 18L

# Windows-compatible parallel execution.
N_WORKERS <- max(
  1L,
  min(8L, as.integer(parallel::detectCores()) - 1L)
)

OUTPUT_DIR <- "analysis/results/bootstrap_k_selection_study_v2"

# =============================================================================
# Dependencies and output folders
# =============================================================================

required_packages <- c(
  "cluster",
  "future",
  "future.apply",
  "ggplot2",
  "lpSolve",
  "progressr",
  "transport"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0L) {
  stop(
    "Install the missing packages first: install.packages(c(",
    paste(sprintf("\"%s\"", missing_packages), collapse = ", "),
    "))"
  )
}

batch_dir <- file.path(OUTPUT_DIR, "raw", "batches")
combined_dir <- file.path(OUTPUT_DIR, "raw", "combined")
summary_dir <- file.path(OUTPUT_DIR, "summaries")
figure_dir <- file.path(OUTPUT_DIR, "figures")

for (directory in c(batch_dir, combined_dir, summary_dir, figure_dir)) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
}

# =============================================================================
# Scenario grid
# =============================================================================

make_scenario_grid <- function() {
  null_scenarios <- expand.grid(
    generator = "concentration",
    p = P_VALUES,
    sample_size = SAMPLE_SIZES,
    k_true = 1L,
    separation = "none",
    stringsAsFactors = FALSE
  )

  clustered_scenarios <- expand.grid(
    generator = "concentration",
    p = P_VALUES,
    sample_size = SAMPLE_SIZES,
    k_true = c(3L, 6L),
    separation = c("hard", "easy"),
    stringsAsFactors = FALSE
  )

  # Supplementary shape experiment proposed in the design.
  shape_scenarios <- expand.grid(
    generator = "shape",
    p = P_VALUES,
    sample_size = SAMPLE_SIZES,
    k_true = 3L,
    separation = c("hard", "easy"),
    stringsAsFactors = FALSE
  )

  scenarios <- rbind(
    null_scenarios,
    clustered_scenarios,
    shape_scenarios
  )

  scenarios$delta <- ifelse(
    scenarios$separation == "hard",
    DELTA_HARD,
    ifelse(scenarios$separation == "easy", DELTA_EASY, NA_real_)
  )

  scenarios$scenario_number <- seq_len(nrow(scenarios))
  scenarios$scenario_id <- sprintf(
    "%s_p%d_k%d_m%04d_%s",
    scenarios$generator,
    scenarios$p,
    scenarios$k_true,
    scenarios$sample_size,
    scenarios$separation
  )

  scenarios
}

SCENARIOS <- make_scenario_grid()

utils::write.csv(
  SCENARIOS,
  file.path(OUTPUT_DIR, "scenario_manifest.csv"),
  row.names = FALSE
)

simulation_settings <- data.frame(
  setting = c(
    "base_seed",
    "n_replications",
    "n_bootstrap",
    "batch_size",
    "alpha_test",
    "n_entities",
    "train_fraction",
    "extreme_fraction",
    "n_slices",
    "delta_hard",
    "delta_easy",
    "run_global_max_comparison",
    "transport_method",
    "bernstein_order",
    "n_workers"
  ),
  value = c(
    BASE_SEED,
    N_REPLICATIONS,
    N_BOOTSTRAP,
    BATCH_SIZE,
    ALPHA_TEST,
    N_ENTITIES,
    TRAIN_FRACTION,
    EXTREME_FRACTION,
    N_SLICES,
    DELTA_HARD,
    DELTA_EASY,
    RUN_GLOBAL_MAX_COMPARISON,
    TRANSPORT_METHOD,
    BERNSTEIN_ORDER,
    N_WORKERS
  ),
  stringsAsFactors = FALSE
)

utils::write.csv(
  simulation_settings,
  file.path(OUTPUT_DIR, "simulation_settings.csv"),
  row.names = FALSE
)

# =============================================================================
# Concentration-based angular measures
# =============================================================================

rdirichlet_base <- function(n, alpha) {
  alpha <- as.numeric(alpha)
  draws <- matrix(
    stats::rgamma(
      n * length(alpha),
      shape = rep(alpha, each = n),
      rate = 1
    ),
    nrow = n,
    ncol = length(alpha)
  )

  draws / rowSums(draws)
}

concentration_parameters <- function(k_true) {
  if (k_true == 1L) {
    return(2)
  }
  if (k_true == 3L) {
    return(c(0.5, 2, 16))
  }
  if (k_true == 6L) {
    return(c(0.5, 1, 2, 4, 8, 16))
  }
  stop("No concentration parameters are defined for K0 = ", k_true, ".")
}

sample_concentration_component <- function(n, p, concentration) {
  if (p == 2L) {
    theta1 <- stats::rbeta(n, concentration, concentration)
    return(cbind(theta1, 1 - theta1))
  }

  if (p == 3L) {
    return(rdirichlet_base(n, rep(concentration, 3L)))
  }

  stop("Only p = 2 and p = 3 are implemented.")
}

sample_concentration_group <- function(n, p, k_true, group, delta) {
  parameters <- concentration_parameters(k_true)

  if (k_true == 1L) {
    return(sample_concentration_component(n, p, parameters[1L]))
  }

  # H_g(delta) = (1-delta) H_0 + delta H_g*, with H_0 equal to the
  # uniformly weighted mixture of the K0 reference measures.
  component <- sample.int(k_true, n, replace = TRUE)
  use_group_component <- stats::runif(n) < delta
  component[use_group_component] <- group

  theta <- matrix(NA_real_, nrow = n, ncol = p)

  for (component_index in seq_len(k_true)) {
    rows <- which(component == component_index)
    if (length(rows) > 0L) {
      theta[rows, ] <- sample_concentration_component(
        length(rows),
        p,
        parameters[component_index]
      )
    }
  }

  theta
}

# =============================================================================
# Additional shape-based measures
# =============================================================================

sample_bivariate_shape_component <- function(n, component) {
  if (component == 1L) {
    theta1 <- stats::rbeta(n, 25, 25)
  } else if (component == 2L) {
    theta1 <- stats::rbeta(n, 4, 4)
  } else if (component == 3L) {
    left <- stats::runif(n) < 0.5
    theta1 <- numeric(n)
    theta1[left] <- stats::rbeta(sum(left), 2, 20)
    theta1[!left] <- stats::rbeta(sum(!left), 20, 2)
  } else {
    stop("The bivariate shape generator has three components.")
  }

  cbind(theta1, 1 - theta1)
}

sample_bivariate_shape_group <- function(n, group, delta) {
  component <- sample.int(3L, n, replace = TRUE)
  use_group_component <- stats::runif(n) < delta
  component[use_group_component] <- group

  theta <- matrix(NA_real_, nrow = n, ncol = 2L)

  for (component_index in 1:3) {
    rows <- which(component == component_index)
    if (length(rows) > 0L) {
      theta[rows, ] <- sample_bivariate_shape_component(
        length(rows),
        component_index
      )
    }
  }

  theta
}

make_alpha_grid <- function(order) {
  rows <- vector("list", choose(order - 1L, 2L))
  index <- 1L

  for (a1 in seq_len(order - 2L)) {
    for (a2 in seq_len(order - a1 - 1L)) {
      a3 <- order - a1 - a2
      rows[[index]] <- c(a1, a2, a3)
      index <- index + 1L
    }
  }

  alpha <- do.call(rbind, rows[seq_len(index - 1L)])
  colnames(alpha) <- c("alpha1", "alpha2", "alpha3")
  alpha
}

dirichlet_expected_min <- function(alpha_i, alpha_j, alpha_sum) {
  first_part <- alpha_i * stats::pbeta(
    0.5,
    shape1 = alpha_i + 1,
    shape2 = alpha_j
  )

  second_part <- alpha_j * (
    1 - stats::pbeta(
      0.5,
      shape1 = alpha_i,
      shape2 = alpha_j + 1
    )
  )

  (first_part + second_part) / alpha_sum
}

dirichlet_raw_moment <- function(alpha, powers) {
  exp(
    sum(lgamma(alpha + powers) - lgamma(alpha)) +
      lgamma(sum(alpha)) - lgamma(sum(alpha) + sum(powers))
  )
}

dirichlet_chirality <- function(alpha) {
  moment <- function(powers) dirichlet_raw_moment(alpha, powers)

  moment(c(2, 0, 1)) +
    moment(c(1, 2, 0)) +
    moment(c(0, 1, 2)) -
    moment(c(2, 1, 0)) -
    moment(c(1, 0, 2)) -
    moment(c(0, 2, 1))
}

build_trivariate_shape_model <- function(order, chi_target) {
  alpha_grid <- make_alpha_grid(order)
  total_alpha <- rowSums(alpha_grid)

  basis <- data.frame(
    mean1 = alpha_grid[, 1] / total_alpha,
    mean2 = alpha_grid[, 2] / total_alpha,
    chi12 = 3 * dirichlet_expected_min(
      alpha_grid[, 1], alpha_grid[, 2], total_alpha
    ),
    chi13 = 3 * dirichlet_expected_min(
      alpha_grid[, 1], alpha_grid[, 3], total_alpha
    ),
    chi23 = 3 * dirichlet_expected_min(
      alpha_grid[, 2], alpha_grid[, 3], total_alpha
    ),
    chirality = apply(alpha_grid, 1, dirichlet_chirality)
  )

  constraint_matrix <- rbind(
    total_mass = rep(1, nrow(basis)),
    angular_mean_1 = basis$mean1,
    angular_mean_2 = basis$mean2,
    chi12 = basis$chi12,
    chi13 = basis$chi13,
    chi23 = basis$chi23
  )

  constraint_rhs <- c(
    1,
    1 / 3,
    1 / 3,
    chi_target["chi12"],
    chi_target["chi13"],
    chi_target["chi23"]
  )

  solve_weights <- function(direction) {
    fit <- lpSolve::lp(
      direction = direction,
      objective.in = basis$chirality,
      const.mat = constraint_matrix,
      const.dir = rep("=", nrow(constraint_matrix)),
      const.rhs = constraint_rhs
    )

    if (fit$status != 0L) {
      stop(
        "The trivariate fixed-chi linear program is infeasible. ",
        "lpSolve status: ", fit$status
      )
    }

    weights <- fit$solution
    weights[weights < 1e-10] <- 0
    weights / sum(weights)
  }

  positive <- solve_weights("max")
  negative <- solve_weights("min")

  positive_chirality <- sum(positive * basis$chirality)
  negative_chirality <- sum(negative * basis$chirality)

  if (positive_chirality > 0 && negative_chirality < 0) {
    positive_fraction <- -negative_chirality /
      (positive_chirality - negative_chirality)
  } else {
    positive_fraction <- 0.5
  }

  balanced <-
    positive_fraction * positive +
    (1 - positive_fraction) * negative

  list(
    alpha_grid = alpha_grid,
    positive = positive,
    balanced = balanced,
    negative = negative
  )
}

sample_weighted_dirichlet <- function(n, alpha_grid, weights) {
  component <- sample.int(
    nrow(alpha_grid),
    n,
    replace = TRUE,
    prob = weights
  )

  theta <- matrix(NA_real_, nrow = n, ncol = ncol(alpha_grid))

  for (component_index in unique(component)) {
    rows <- which(component == component_index)
    theta[rows, ] <- rdirichlet_base(
      length(rows),
      alpha_grid[component_index, ]
    )
  }

  theta
}

TRIVARIATE_SHAPE_MODEL <- build_trivariate_shape_model(
  BERNSTEIN_ORDER,
  CHI_TARGET
)

saveRDS(
  TRIVARIATE_SHAPE_MODEL,
  file.path(OUTPUT_DIR, "trivariate_shape_model.rds")
)

sample_trivariate_shape_group <- function(n, group, delta) {
  model <- TRIVARIATE_SHAPE_MODEL

  if (group == 1L) {
    weights <-
      (1 - delta) * model$balanced +
      delta * model$positive
  } else if (group == 2L) {
    weights <- model$balanced
  } else if (group == 3L) {
    weights <-
      (1 - delta) * model$balanced +
      delta * model$negative
  } else {
    stop("The trivariate shape generator has three groups.")
  }

  sample_weighted_dirichlet(n, model$alpha_grid, weights)
}

# =============================================================================
# Dataset generation and splitting
# =============================================================================

make_true_labels <- function(k_true) {
  if (N_ENTITIES %% k_true != 0L) {
    stop("N_ENTITIES must be divisible by every value of K0.")
  }
  rep(seq_len(k_true), each = N_ENTITIES / k_true)
}

generate_angular_dataset <- function(scenario) {
  p <- as.integer(scenario$p)
  raw_sample_size <- as.integer(scenario$sample_size)
  tail_sample_size <- max(
    4L,
    as.integer(ceiling(EXTREME_FRACTION * raw_sample_size))
  )
  k_true <- as.integer(scenario$k_true)
  generator <- as.character(scenario$generator)
  delta <- as.numeric(scenario$delta)

  true_labels <- make_true_labels(k_true)
  entity_names <- sprintf("entity_%02d", seq_len(N_ENTITIES))

  theta <- lapply(seq_len(N_ENTITIES), function(entity) {
    group <- true_labels[entity]

    if (generator == "concentration") {
      sample_concentration_group(
        tail_sample_size, p, k_true, group, delta
      )
    } else if (generator == "shape" && p == 2L) {
      sample_bivariate_shape_group(tail_sample_size, group, delta)
    } else if (generator == "shape" && p == 3L) {
      sample_trivariate_shape_group(tail_sample_size, group, delta)
    } else {
      stop("Unknown generator: ", generator)
    }
  })

  names(theta) <- entity_names
  list(
    theta = theta,
    true_labels = true_labels,
    raw_sample_size = raw_sample_size,
    tail_sample_size = tail_sample_size
  )
}

split_angular_dataset <- function(theta) {
  train <- validation <- vector("list", length(theta))
  names(train) <- names(validation) <- names(theta)

  for (entity in seq_along(theta)) {
    n <- nrow(theta[[entity]])
    n_train <- floor(TRAIN_FRACTION * n)
    train_index <- sample.int(n, n_train, replace = FALSE)

    train[[entity]] <- theta[[entity]][train_index, , drop = FALSE]
    validation[[entity]] <- theta[[entity]][-train_index, , drop = FALSE]
  }

  list(train = train, validation = validation)
}

# =============================================================================
# Aitchison coordinates and Wasserstein distances
# =============================================================================

ilr_basis <- function(p) {
  basis <- stats::contr.helmert(p)
  sweep(basis, 2, sqrt(colSums(basis^2)), FUN = "/")
}

aitchison_coordinates <- function(theta) {
  theta <- as.matrix(theta)
  if (any(!is.finite(theta)) || any(theta <= 0)) {
    stop("Aitchison coordinates require strictly positive simplex values.")
  }
  theta <- theta / rowSums(theta)
  log(theta) %*% ilr_basis(ncol(theta))
}

wasserstein_coordinates <- function(x, y) {
  x <- as.matrix(x)
  y <- as.matrix(y)

  if (ncol(x) != ncol(y)) {
    stop("Coordinate samples must have the same dimension.")
  }

  if (ncol(x) == 1L) {
    return(as.numeric(transport::wasserstein1d(
      as.numeric(x), as.numeric(y), p = 1
    )))
  }

  as.numeric(transport::wasserstein(
    transport::pp(x),
    transport::pp(y),
    p = 1,
    method = TRANSPORT_METHOD
  ))
}

sliced_wasserstein_coordinates <- function(x, y) {
  x <- as.matrix(x)
  y <- as.matrix(y)

  if (ncol(x) != ncol(y)) {
    stop("Coordinate samples must have the same dimension.")
  }

  if (ncol(x) == 1L) {
    return(as.numeric(transport::wasserstein1d(
      as.numeric(x), as.numeric(y), p = 1
    )))
  }

  if (ncol(x) != 2L) {
    stop("The sliced bootstrap distance is implemented for p = 2 or p = 3.")
  }

  angles <- seq(0, pi, length.out = N_SLICES + 1L)[seq_len(N_SLICES)]
  directions <- cbind(cos(angles), sin(angles))

  projected_distances <- vapply(seq_len(N_SLICES), function(slice) {
    direction <- directions[slice, ]
    projected_x <- as.numeric(x %*% direction)
    projected_y <- as.numeric(y %*% direction)

    as.numeric(transport::wasserstein1d(
      projected_x, projected_y, p = 1
    ))
  }, numeric(1))

  mean(projected_distances)
}

pairwise_distance_matrix <- function(coordinate_samples) {
  n <- length(coordinate_samples)
  entity_names <- names(coordinate_samples)
  distances <- matrix(
    0,
    nrow = n,
    ncol = n,
    dimnames = list(entity_names, entity_names)
  )

  if (n >= 2L) {
    for (i in seq_len(n - 1L)) {
      for (j in seq.int(i + 1L, n)) {
        value <- wasserstein_coordinates(
          coordinate_samples[[i]], coordinate_samples[[j]]
        )
        distances[i, j] <- distances[j, i] <- value
      }
    }
  }
  distances
}

pairwise_statistic <- function(coordinate_samples, statistic = c("mean", "max")) {
  statistic <- match.arg(statistic)
  n <- length(coordinate_samples)
  if (n < 2L) {
    return(0)
  }

  values <- numeric(choose(n, 2L))
  index <- 1L
  for (i in seq_len(n - 1L)) {
    for (j in seq.int(i + 1L, n)) {
      values[index] <- sliced_wasserstein_coordinates(
        coordinate_samples[[i]], coordinate_samples[[j]]
      )
      index <- index + 1L
    }
  }

  if (statistic == "mean") mean(values) else max(values)
}

# =============================================================================
# Bootstrap homogeneity tests
# =============================================================================

bootstrap_single_cluster <- function(coordinate_samples, n_bootstrap) {
  observed <- pairwise_statistic(coordinate_samples, "mean")
  pooled <- do.call(rbind, coordinate_samples)
  sample_sizes <- vapply(coordinate_samples, nrow, integer(1))
  bootstrap_statistics <- numeric(n_bootstrap)

  for (b in seq_len(n_bootstrap)) {
    bootstrap_samples <- lapply(sample_sizes, function(size) {
      pooled[sample.int(nrow(pooled), size, replace = TRUE), , drop = FALSE]
    })
    bootstrap_statistics[b] <- pairwise_statistic(
      bootstrap_samples, "mean"
    )
  }

  list(
    statistic = observed,
    p_value = (1 + sum(bootstrap_statistics >= observed)) /
      (n_bootstrap + 1)
  )
}

bootstrap_cluster_specific_test <- function(
    validation_coordinates,
    cluster_labels,
    n_bootstrap) {

  members <- split(seq_along(validation_coordinates), cluster_labels)
  members <- members[lengths(members) >= 2L]

  if (length(members) == 0L) {
    return(list(p_value = 1, cluster_p_values = numeric(0)))
  }

  cluster_p_values <- vapply(members, function(indices) {
    bootstrap_single_cluster(
      validation_coordinates[indices], n_bootstrap
    )$p_value
  }, numeric(1))

  list(
    p_value = min(1, length(cluster_p_values) * min(cluster_p_values)),
    cluster_p_values = cluster_p_values
  )
}

bootstrap_global_max_test <- function(
    validation_coordinates,
    cluster_labels,
    n_bootstrap) {

  members <- split(seq_along(validation_coordinates), cluster_labels)
  members <- members[lengths(members) >= 2L]

  if (length(members) == 0L) {
    return(list(p_value = 1, statistic = 0))
  }

  observed <- max(vapply(members, function(indices) {
    pairwise_statistic(validation_coordinates[indices], "max")
  }, numeric(1)))

  pooled_by_cluster <- lapply(members, function(indices) {
    do.call(rbind, validation_coordinates[indices])
  })
  sizes_by_cluster <- lapply(members, function(indices) {
    vapply(validation_coordinates[indices], nrow, integer(1))
  })

  bootstrap_statistics <- numeric(n_bootstrap)
  for (b in seq_len(n_bootstrap)) {
    cluster_maxima <- numeric(length(members))
    for (cluster_index in seq_along(members)) {
      pooled <- pooled_by_cluster[[cluster_index]]
      sizes <- sizes_by_cluster[[cluster_index]]
      bootstrap_samples <- lapply(sizes, function(size) {
        pooled[sample.int(nrow(pooled), size, replace = TRUE), , drop = FALSE]
      })
      cluster_maxima[cluster_index] <- pairwise_statistic(
        bootstrap_samples, "max"
      )
    }
    bootstrap_statistics[b] <- max(cluster_maxima)
  }

  list(
    statistic = observed,
    p_value = (1 + sum(bootstrap_statistics >= observed)) /
      (n_bootstrap + 1)
  )
}

# =============================================================================
# Clustering and performance measures
# =============================================================================

fit_pam <- function(distance_matrix, k) {
  if (k == 1L) {
    return(list(
      clustering = rep(1L, nrow(distance_matrix)),
      average_silhouette = NA_real_
    ))
  }

  fit <- cluster::pam(
    stats::as.dist(distance_matrix),
    k = k,
    diss = TRUE
  )

  list(
    clustering = as.integer(fit$clustering),
    average_silhouette = as.numeric(fit$silinfo$avg.width)
  )
}

adjusted_rand_index <- function(true_labels, estimated_labels) {
  contingency <- table(true_labels, estimated_labels)
  n <- sum(contingency)
  choose2 <- function(x) x * (x - 1) / 2

  index <- sum(choose2(contingency))
  row_index <- sum(choose2(rowSums(contingency)))
  column_index <- sum(choose2(colSums(contingency)))
  total_pairs <- choose2(n)
  expected <- row_index * column_index / total_pairs
  maximum <- 0.5 * (row_index + column_index)
  denominator <- maximum - expected

  if (abs(denominator) < 1e-14) {
    return(as.numeric(length(unique(true_labels)) == 1L &&
      length(unique(estimated_labels)) == 1L))
  }
  (index - expected) / denominator
}

select_k_by_bootstrap <- function(
    validation_coordinates,
    training_fits,
    test_function) {

  p_values <- rep(NA_real_, max(K_CANDIDATES))
  selected_k <- NA_integer_

  for (k in K_CANDIDATES) {
    result <- test_function(
      validation_coordinates,
      training_fits[[as.character(k)]]$clustering,
      N_BOOTSTRAP
    )
    p_values[k] <- result$p_value

    if (result$p_value > ALPHA_TEST) {
      selected_k <- k
      break
    }
  }

  all_rejected <- is.na(selected_k)
  if (all_rejected) {
    selected_k <- max(K_CANDIDATES)
  }

  list(
    selected_k = selected_k,
    p_values = p_values,
    all_candidates_rejected = all_rejected
  )
}

make_result_row <- function(
    scenario,
    replication,
    method,
    selected_k,
    true_labels,
    estimated_labels,
    p_values = NULL,
    all_candidates_rejected = FALSE,
    criterion_value = NA_real_,
    runtime_seconds = NA_real_,
    total_replication_seconds = NA_real_) {

  if (is.null(p_values)) {
    p_values <- rep(NA_real_, max(K_CANDIDATES))
  }

  row <- data.frame(
    scenario_id = as.character(scenario$scenario_id),
    generator = as.character(scenario$generator),
    p = as.integer(scenario$p),
    sample_size = as.integer(scenario$sample_size),
    tail_sample_size = max(
      4L,
      as.integer(ceiling(EXTREME_FRACTION * scenario$sample_size))
    ),
    k_true = as.integer(scenario$k_true),
    separation = as.character(scenario$separation),
    delta = as.numeric(scenario$delta),
    replication = as.integer(replication),
    method = method,
    selected_k = as.integer(selected_k),
    correct_k = as.integer(selected_k == scenario$k_true),
    underestimated_k = as.integer(selected_k < scenario$k_true),
    overestimated_k = as.integer(selected_k > scenario$k_true),
    ari = adjusted_rand_index(true_labels, estimated_labels),
    all_candidates_rejected = all_candidates_rejected,
    criterion_value = criterion_value,
    runtime_seconds = runtime_seconds,
    total_replication_seconds = total_replication_seconds,
    success = TRUE,
    error_message = NA_character_,
    stringsAsFactors = FALSE
  )

  for (k in K_CANDIDATES) {
    row[[paste0("p_value_k", k)]] <- p_values[k]
  }
  row
}

failure_rows <- function(scenario, replication, message) {
  methods <- c("Cluster-specific bootstrap", "Silhouette")
  if (RUN_GLOBAL_MAX_COMPARISON) {
    methods <- c(methods, "Global-maximum bootstrap")
  }

  do.call(rbind, lapply(methods, function(method) {
    row <- data.frame(
      scenario_id = as.character(scenario$scenario_id),
      generator = as.character(scenario$generator),
      p = as.integer(scenario$p),
      sample_size = as.integer(scenario$sample_size),
      tail_sample_size = max(
        4L,
        as.integer(ceiling(EXTREME_FRACTION * scenario$sample_size))
      ),
      k_true = as.integer(scenario$k_true),
      separation = as.character(scenario$separation),
      delta = as.numeric(scenario$delta),
      replication = as.integer(replication),
      method = method,
      selected_k = NA_integer_,
      correct_k = NA_integer_,
      underestimated_k = NA_integer_,
      overestimated_k = NA_integer_,
      ari = NA_real_,
      all_candidates_rejected = NA,
      criterion_value = NA_real_,
      runtime_seconds = NA_real_,
      total_replication_seconds = NA_real_,
      success = FALSE,
      error_message = as.character(message),
      stringsAsFactors = FALSE
    )
    for (k in K_CANDIDATES) {
      row[[paste0("p_value_k", k)]] <- NA_real_
    }
    row
  }))
}

# =============================================================================
# One Monte Carlo replication
# =============================================================================

run_replication <- function(scenario, replication) {
  replication_start <- proc.time()[[3L]]
  scenario_number <- as.integer(scenario$scenario_number)
  set.seed(BASE_SEED + 100000L * scenario_number + replication)

  generated <- generate_angular_dataset(scenario)
  split_data <- split_angular_dataset(generated$theta)

  training_coordinates <- lapply(split_data$train, aitchison_coordinates)
  validation_coordinates <- lapply(
    split_data$validation, aitchison_coordinates
  )
  complete_coordinates <- lapply(generated$theta, aitchison_coordinates)

  training_distance <- pairwise_distance_matrix(training_coordinates)
  training_fits <- stats::setNames(
    lapply(K_CANDIDATES, function(k) fit_pam(training_distance, k)),
    K_CANDIDATES
  )

  bootstrap_start <- proc.time()[[3L]]
  cluster_specific_selection <- select_k_by_bootstrap(
    validation_coordinates,
    training_fits,
    bootstrap_cluster_specific_test
  )
  cluster_specific_runtime <- proc.time()[[3L]] - bootstrap_start

  if (RUN_GLOBAL_MAX_COMPARISON) {
    global_start <- proc.time()[[3L]]
    global_selection <- select_k_by_bootstrap(
      validation_coordinates,
      training_fits,
      bootstrap_global_max_test
    )
    global_runtime <- proc.time()[[3L]] - global_start
  }

  # Standard silhouette selection uses the complete sample. It therefore has
  # more information than the split-sample bootstrap procedure.
  silhouette_start <- proc.time()[[3L]]
  complete_distance <- pairwise_distance_matrix(complete_coordinates)
  complete_fits <- stats::setNames(
    lapply(K_CANDIDATES, function(k) fit_pam(complete_distance, k)),
    K_CANDIDATES
  )

  silhouette_candidates <- K_CANDIDATES[K_CANDIDATES >= 2L]
  silhouette_values <- vapply(
    complete_fits[as.character(silhouette_candidates)],
    function(fit) fit$average_silhouette,
    numeric(1)
  )
  silhouette_k <- silhouette_candidates[which.max(silhouette_values)]
  silhouette_runtime <- proc.time()[[3L]] - silhouette_start

  total_runtime <- proc.time()[[3L]] - replication_start
  true_labels <- generated$true_labels

  bootstrap_k <- cluster_specific_selection$selected_k
  results <- list(
    make_result_row(
      scenario,
      replication,
      "Cluster-specific bootstrap",
      bootstrap_k,
      true_labels,
      complete_fits[[as.character(bootstrap_k)]]$clustering,
      p_values = cluster_specific_selection$p_values,
      all_candidates_rejected =
        cluster_specific_selection$all_candidates_rejected,
      criterion_value = cluster_specific_selection$p_values[bootstrap_k],
      runtime_seconds = cluster_specific_runtime,
      total_replication_seconds = total_runtime
    ),
    make_result_row(
      scenario,
      replication,
      "Silhouette",
      silhouette_k,
      true_labels,
      complete_fits[[as.character(silhouette_k)]]$clustering,
      criterion_value = max(silhouette_values),
      runtime_seconds = silhouette_runtime,
      total_replication_seconds = total_runtime
    )
  )

  if (RUN_GLOBAL_MAX_COMPARISON) {
    global_k <- global_selection$selected_k
    results[[length(results) + 1L]] <- make_result_row(
      scenario,
      replication,
      "Global-maximum bootstrap",
      global_k,
      true_labels,
      complete_fits[[as.character(global_k)]]$clustering,
      p_values = global_selection$p_values,
      all_candidates_rejected = global_selection$all_candidates_rejected,
      criterion_value = global_selection$p_values[global_k],
      runtime_seconds = global_runtime,
      total_replication_seconds = total_runtime
    )
  }

  do.call(rbind, results)
}

# =============================================================================
# Resumable parallel batches
# =============================================================================

make_task_grid <- function() {
  n_batches <- ceiling(N_REPLICATIONS / BATCH_SIZE)
  tasks <- expand.grid(
    scenario_number = seq_len(nrow(SCENARIOS)),
    batch_number = seq_len(n_batches),
    stringsAsFactors = FALSE
  )

  tasks$output_file <- mapply(
    function(scenario_number, batch_number) {
      file.path(
        batch_dir,
        sprintf(
          "%s_rep_%04d.rds",
          SCENARIOS$scenario_id[scenario_number],
          batch_number
        )
      )
    },
    tasks$scenario_number,
    tasks$batch_number,
    USE.NAMES = FALSE
  )
  tasks
}

run_batch <- function(task) {
  output_file <- as.character(task$output_file)
  if (file.exists(output_file)) {
    return(output_file)
  }

  scenario_number <- as.integer(task$scenario_number)
  batch_number <- as.integer(task$batch_number)
  scenario <- SCENARIOS[scenario_number, , drop = FALSE]

  first_replication <- (batch_number - 1L) * BATCH_SIZE + 1L
  last_replication <- min(batch_number * BATCH_SIZE, N_REPLICATIONS)

  batch_results <- lapply(first_replication:last_replication, function(replication) {
    tryCatch(
      run_replication(scenario, replication),
      error = function(error) {
        failure_rows(scenario, replication, conditionMessage(error))
      }
    )
  })
  batch_results <- do.call(rbind, batch_results)

  temporary_file <- paste0(output_file, ".", Sys.getpid(), ".tmp")
  saveRDS(batch_results, temporary_file)
  if (!file.rename(temporary_file, output_file)) {
    stop("Could not finalize batch file: ", output_file)
  }
  output_file
}

TASKS <- make_task_grid()
pending_tasks <- TASKS[!file.exists(TASKS$output_file), , drop = FALSE]

message("Total scenarios: ", nrow(SCENARIOS))
message("Total replication tasks: ", nrow(TASKS))
message("Completed replication tasks: ", nrow(TASKS) - nrow(pending_tasks))
message("Replication tasks remaining: ", nrow(pending_tasks))
message("Parallel workers: ", N_WORKERS)

if (nrow(pending_tasks) > 0L) {
  if (N_WORKERS > 1L) {
    future::plan(future::multisession, workers = N_WORKERS)
  } else {
    future::plan(future::sequential)
  }

  options(progressr.enable = TRUE)
  progressr::handlers("txtprogressbar")

  progressr::with_progress({
    progress <- progressr::progressor(steps = nrow(pending_tasks))

    invisible(future.apply::future_lapply(
      seq_len(nrow(pending_tasks)),
      function(task_index) {
        task <- pending_tasks[task_index, , drop = FALSE]
        output_file <- run_batch(task)

        progress(sprintf(
          "%s, replication %d/%d",
          SCENARIOS$scenario_id[as.integer(task$scenario_number)],
          as.integer(task$batch_number),
          N_REPLICATIONS
        ))

        output_file
      },
      future.seed = TRUE,
      future.scheduling = 2
    ))
  })
  future::plan(future::sequential)
}

# =============================================================================
# Combine results and create summaries
# =============================================================================

missing_batch_files <- TASKS$output_file[!file.exists(TASKS$output_file)]
if (length(missing_batch_files) > 0L) {
  stop(
    "The run ended with ", length(missing_batch_files),
    " missing batch files. Re-run the script to resume."
  )
}

all_results <- do.call(rbind, lapply(TASKS$output_file, readRDS))
all_results <- all_results[
  order(all_results$scenario_id, all_results$replication, all_results$method),
]

saveRDS(all_results, file.path(combined_dir, "all_results.rds"))
utils::write.csv(
  all_results,
  file.path(combined_dir, "all_results.csv"),
  row.names = FALSE
)

successful_results <- all_results[all_results$success, , drop = FALSE]
failed_results <- all_results[!all_results$success, , drop = FALSE]
utils::write.csv(
  failed_results,
  file.path(summary_dir, "failed_replications.csv"),
  row.names = FALSE
)

summary_groups <- split(
  successful_results,
  interaction(
    successful_results$scenario_id,
    successful_results$method,
    drop = TRUE,
    lex.order = TRUE
  )
)

selection_summary <- do.call(rbind, lapply(summary_groups, function(data) {
  correct_probability <- mean(data$correct_k)
  data.frame(
    scenario_id = data$scenario_id[1L],
    generator = data$generator[1L],
    p = data$p[1L],
    sample_size = data$sample_size[1L],
    tail_sample_size = data$tail_sample_size[1L],
    k_true = data$k_true[1L],
    separation = data$separation[1L],
    delta = data$delta[1L],
    method = data$method[1L],
    n_successful = nrow(data),
    correct_k_probability = correct_probability,
    correct_k_mcse = sqrt(
      correct_probability * (1 - correct_probability) / nrow(data)
    ),
    underestimation_probability = mean(data$underestimated_k),
    overestimation_probability = mean(data$overestimated_k),
    mean_ari = mean(data$ari),
    median_ari = stats::median(data$ari),
    mean_runtime_seconds = mean(data$runtime_seconds),
    stringsAsFactors = FALSE
  )
}))
rownames(selection_summary) <- NULL

utils::write.csv(
  selection_summary,
  file.path(summary_dir, "selection_summary.csv"),
  row.names = FALSE
)

selected_k_distribution <- do.call(rbind, lapply(summary_groups, function(data) {
  counts <- table(factor(data$selected_k, levels = K_CANDIDATES))
  data.frame(
    scenario_id = data$scenario_id[1L],
    generator = data$generator[1L],
    p = data$p[1L],
    sample_size = data$sample_size[1L],
    tail_sample_size = data$tail_sample_size[1L],
    k_true = data$k_true[1L],
    separation = data$separation[1L],
    delta = data$delta[1L],
    method = data$method[1L],
    selected_k = K_CANDIDATES,
    count = as.integer(counts),
    probability = as.numeric(counts) / sum(counts),
    stringsAsFactors = FALSE
  )
}))
rownames(selected_k_distribution) <- NULL

utils::write.csv(
  selected_k_distribution,
  file.path(summary_dir, "selected_k_distribution.csv"),
  row.names = FALSE
)

p_value_columns <- paste0("p_value_k", K_CANDIDATES)
p_value_results <- successful_results[
  successful_results$method != "Silhouette",
  c(
    "scenario_id", "replication", "method", "k_true", "selected_k",
    p_value_columns
  ),
  drop = FALSE
]
utils::write.csv(
  p_value_results,
  file.path(summary_dir, "bootstrap_p_values.csv"),
  row.names = FALSE
)

# =============================================================================
# Figures
# =============================================================================

method_colours <- c(
  `Cluster-specific bootstrap` = "#0072B2",
  `Global-maximum bootstrap` = "#009E73",
  Silhouette = "#D55E00"
)

save_figure <- function(plot, filename, width, height) {
  ggplot2::ggsave(
    file.path(figure_dir, paste0(filename, ".pdf")),
    plot = plot,
    width = width,
    height = height,
    units = "in"
  )
  ggplot2::ggsave(
    file.path(figure_dir, paste0(filename, ".png")),
    plot = plot,
    width = width,
    height = height,
    units = "in",
    dpi = 300
  )
}

plot_summary <- selection_summary
plot_summary$p_label <- factor(
  paste0("p = ", plot_summary$p),
  levels = paste0("p = ", P_VALUES)
)
plot_summary$k_label <- factor(
  paste0("K[0] == ", plot_summary$k_true),
  levels = paste0("K[0] == ", TRUE_K_VALUES)
)
plot_summary$sample_label <- factor(
  paste0("m = ", plot_summary$sample_size),
  levels = paste0("m = ", SAMPLE_SIZES)
)
plot_summary$separation_label <- factor(
  plot_summary$separation,
  levels = c("none", "hard", "easy"),
  labels = c("No clusters", "Hard", "Easy")
)

for (generator_name in unique(plot_summary$generator)) {
  figure_data <- plot_summary[
    plot_summary$generator == generator_name, , drop = FALSE
  ]

  accuracy_plot <- ggplot2::ggplot(
    figure_data,
    ggplot2::aes(
      x = sample_label,
      y = correct_k_probability,
      colour = method,
      group = interaction(method, separation_label),
      linetype = separation_label
    )
  ) +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::geom_point(size = 2.3) +
    ggplot2::geom_errorbar(
      ggplot2::aes(
        ymin = pmax(0, correct_k_probability - 1.96 * correct_k_mcse),
        ymax = pmin(1, correct_k_probability + 1.96 * correct_k_mcse)
      ),
      width = 0.08,
      linewidth = 0.5
    ) +
    ggplot2::facet_grid(
      rows = ggplot2::vars(k_label),
      cols = ggplot2::vars(p_label),
      labeller = ggplot2::labeller(k_label = ggplot2::label_parsed)
    ) +
    ggplot2::scale_colour_manual(values = method_colours) +
    ggplot2::scale_y_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, by = 0.2)
    ) +
    ggplot2::labs(
      x = "Original sample size per random vector",
      y = expression(Pr(hat(K) == K[0])),
      colour = "Selection method",
      linetype = "Separation",
      title = paste(
        "Correct selection of the number of clusters:",
        generator_name,
        "design"
      )
    ) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(
      strip.text = ggplot2::element_text(face = "bold"),
      legend.position = "bottom"
    )

  save_figure(
    accuracy_plot,
    paste0("selection_accuracy_", generator_name),
    width = 10,
    height = if (generator_name == "concentration") 9 else 5.5
  )
}

distribution_plot_data <- selected_k_distribution
distribution_plot_data$panel_label <- paste0(
  "p = ", distribution_plot_data$p,
  ", ", distribution_plot_data$separation
)

for (generator_name in unique(distribution_plot_data$generator)) {
  for (sample_size_value in SAMPLE_SIZES) {
    figure_data <- distribution_plot_data[
      distribution_plot_data$generator == generator_name &
        distribution_plot_data$sample_size == sample_size_value,
      ,
      drop = FALSE
    ]

    distribution_plot <- ggplot2::ggplot(
      figure_data,
      ggplot2::aes(
        x = factor(selected_k),
        y = probability,
        fill = method
      )
    ) +
      ggplot2::geom_col(
        position = ggplot2::position_dodge(width = 0.85),
        width = 0.8
      ) +
      ggplot2::facet_grid(
        rows = ggplot2::vars(k_true),
        cols = ggplot2::vars(panel_label),
        scales = "free_x"
      ) +
      ggplot2::scale_fill_manual(values = method_colours) +
      ggplot2::scale_y_continuous(
        limits = c(0, 1),
        breaks = seq(0, 1, by = 0.2)
      ) +
      ggplot2::labs(
        x = "Selected number of clusters",
        y = "Selection probability",
        fill = "Selection method",
        title = paste0(
          "Distribution of selected K: ", generator_name,
          " design, m = ", sample_size_value
        )
      ) +
      ggplot2::theme_bw(base_size = 11) +
      ggplot2::theme(
        strip.text = ggplot2::element_text(face = "bold"),
        legend.position = "bottom"
      )

    save_figure(
      distribution_plot,
      paste0(
        "selected_k_distribution_", generator_name,
        "_m", sample_size_value
      ),
      width = 13,
      height = if (generator_name == "concentration") 9 else 5.5
    )
  }
}

# =============================================================================
# Run report
# =============================================================================

report_lines <- c(
  "BOOTSTRAP K-SELECTION SIMULATION",
  "================================",
  paste("Completed:", format(Sys.time(), tz = "UTC")),
  paste("Scenarios:", nrow(SCENARIOS)),
  paste("Replications per scenario:", N_REPLICATIONS),
  paste("Bootstrap samples per test:", N_BOOTSTRAP),
  paste("Extreme fraction:", EXTREME_FRACTION),
  paste("Sliced-Wasserstein directions for p = 3:", N_SLICES),
  paste("Parallel workers:", N_WORKERS),
  paste("Successful result rows:", nrow(successful_results)),
  paste("Failed result rows:", nrow(failed_results)),
  "",
  "Main output files:",
  "  raw/combined/all_results.rds",
  "  raw/combined/all_results.csv",
  "  summaries/selection_summary.csv",
  "  summaries/selected_k_distribution.csv",
  "  summaries/bootstrap_p_values.csv",
  "  summaries/failed_replications.csv",
  "  figures/*.pdf",
  "  figures/*.png",
  "",
  paste(
    "Silhouette searches K =",
    paste(K_CANDIDATES[K_CANDIDATES >= 2L], collapse = ", "),
    "and therefore cannot return K = 1."
  ),
  paste(
    "The bootstrap selectors search K =",
    paste(K_CANDIDATES, collapse = ", "),
    "and select the first non-rejected value."
  ),
  paste(
    "Exact Wasserstein distances are used for clustering;",
    "the p = 3 bootstrap test uses sliced Wasserstein distance."
  )
)

writeLines(report_lines, file.path(OUTPUT_DIR, "run_report.txt"))
writeLines(
  capture.output(utils::sessionInfo()),
  file.path(OUTPUT_DIR, "session_info.txt")
)
message("Simulation complete. Results saved in: ", OUTPUT_DIR)

