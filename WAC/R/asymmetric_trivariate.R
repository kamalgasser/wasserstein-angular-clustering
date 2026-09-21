# =============================================================================
# Internal mathematical helpers
# =============================================================================

.asym_validate_chi <- function(chi, tolerance = 1e-10) {

  required_names <- c("chi12", "chi13", "chi23")

  if (
    !is.numeric(chi) ||
    length(chi) != 3L ||
    anyNA(chi) ||
    any(!is.finite(chi))
  ) {
    stop(
      "`chi` must contain three finite numeric values.",
      call. = FALSE
    )
  }

  if (
    is.null(names(chi)) ||
    !all(required_names %in% names(chi))
  ) {
    stop(
      "`chi` must be named `chi12`, `chi13`, and `chi23`.",
      call. = FALSE
    )
  }

  chi <- chi[required_names]

  if (any(chi <= 0) || any(chi >= 1)) {
    stop(
      "Each pairwise chi coefficient must lie strictly between zero and one.",
      call. = FALSE
    )
  }

  necessary_bounds <- c(
    chi["chi12"] + chi["chi13"] - chi["chi23"],
    chi["chi12"] + chi["chi23"] - chi["chi13"],
    chi["chi13"] + chi["chi23"] - chi["chi12"]
  )

  if (any(necessary_bounds > 1 + tolerance)) {
    stop(
      "The requested chi coefficients violate the necessary trivariate ",
      "constraint chi_ij + chi_ik - chi_jk <= 1.",
      call. = FALSE
    )
  }

  chi
}


.asym_alpha_grid <- function(order) {

  rows <- vector(
    "list",
    choose(order - 1L, 2L)
  )

  index <- 1L

  for (alpha1 in seq_len(order - 2L)) {
    for (alpha2 in seq_len(order - alpha1 - 1L)) {

      alpha3 <- order - alpha1 - alpha2

      rows[[index]] <- c(
        alpha1,
        alpha2,
        alpha3
      )

      index <- index + 1L
    }
  }

  alpha_grid <- do.call(
    rbind,
    rows[seq_len(index - 1L)]
  )

  colnames(alpha_grid) <- c(
    "alpha1",
    "alpha2",
    "alpha3"
  )

  alpha_grid
}


.asym_dirichlet_expected_min <- function(
    alpha_i,
    alpha_j,
    alpha_sum) {

  first_part <- alpha_i * stats::pbeta(
    0.5,
    shape1 = alpha_i + 1,
    shape2 = alpha_j
  )

  second_part <- alpha_j * (
    1 -
      stats::pbeta(
        0.5,
        shape1 = alpha_i,
        shape2 = alpha_j + 1
      )
  )

  (first_part + second_part) / alpha_sum
}


.asym_dirichlet_raw_moment <- function(
    alpha,
    powers) {

  exp(
    sum(
      lgamma(alpha + powers) -
        lgamma(alpha)
    ) +
      lgamma(sum(alpha)) -
      lgamma(sum(alpha) + sum(powers))
  )
}


.asym_dirichlet_chirality <- function(alpha) {

  moment <- function(powers) {
    .asym_dirichlet_raw_moment(
      alpha,
      powers
    )
  }

  moment(c(2, 0, 1)) +
    moment(c(1, 2, 0)) +
    moment(c(0, 1, 2)) -
    moment(c(2, 1, 0)) -
    moment(c(1, 0, 2)) -
    moment(c(0, 2, 1))
}


.asym_basis_summaries <- function(alpha_grid) {

  orders <- unique(
    rowSums(alpha_grid)
  )

  if (length(orders) != 1L) {
    stop(
      "All Dirichlet components must have the same order.",
      call. = FALSE
    )
  }

  order <- orders[1L]

  data.frame(
    alpha_grid,
    mean1 = alpha_grid[, 1L] / order,
    mean2 = alpha_grid[, 2L] / order,
    mean3 = alpha_grid[, 3L] / order,

    chi12 = 3 * .asym_dirichlet_expected_min(
      alpha_grid[, 1L],
      alpha_grid[, 2L],
      order
    ),

    chi13 = 3 * .asym_dirichlet_expected_min(
      alpha_grid[, 1L],
      alpha_grid[, 3L],
      order
    ),

    chi23 = 3 * .asym_dirichlet_expected_min(
      alpha_grid[, 2L],
      alpha_grid[, 3L],
      order
    ),

    chirality = apply(
      alpha_grid,
      1L,
      .asym_dirichlet_chirality
    ),

    check.names = FALSE
  )
}


.asym_solve_weights <- function(
    basis,
    chi,
    direction,
    order) {

  if (!direction %in% c("max", "min")) {
    stop(
      "`direction` must be either \"max\" or \"min\".",
      call. = FALSE
    )
  }

  # The third mean constraint follows from theta1 + theta2 + theta3 = 1.
  constraint_matrix <- rbind(
    total_mass = rep(1, nrow(basis)),
    angular_mean_1 = basis$mean1,
    angular_mean_2 = basis$mean2,
    chi12 = basis$chi12,
    chi13 = basis$chi13,
    chi23 = basis$chi23
  )

  constraint_rhs <- c(
    total_mass = 1,
    angular_mean_1 = 1 / 3,
    angular_mean_2 = 1 / 3,
    chi12 = chi["chi12"],
    chi13 = chi["chi13"],
    chi23 = chi["chi23"]
  )

  fit <- lpSolve::lp(
    direction = direction,
    objective.in = basis$chirality,
    const.mat = constraint_matrix,
    const.dir = rep(
      "=",
      nrow(constraint_matrix)
    ),
    const.rhs = constraint_rhs
  )

  if (fit$status != 0L) {
    stop(
      "No feasible Bernstein-Dirichlet mixture was found for the requested ",
      "chi coefficients at order = ",
      order,
      ". Try increasing `order` or choosing chi values farther from the ",
      "boundary of the feasible region. lpSolve status: ",
      fit$status,
      ".",
      call. = FALSE
    )
  }

  weights <- fit$solution

  weights[
    abs(weights) < 1e-10
  ] <- 0

  weights <- weights / sum(weights)

  achieved <- as.vector(
    constraint_matrix %*% weights
  )

  names(achieved) <- rownames(
    constraint_matrix
  )

  list(
    weights = weights,
    chirality = sum(
      weights * basis$chirality
    ),
    achieved = achieved,
    constraint_error = max(
      abs(
        achieved -
          constraint_rhs
      )
    )
  )
}


.asym_population_diagnostics <- function(
    weights,
    basis) {

  diagnostics <- lapply(
    names(weights),
    function(group_name) {

      group_weights <- weights[[group_name]]

      data.frame(
        group = group_name,
        mean1 = sum(
          group_weights * basis$mean1
        ),
        mean2 = sum(
          group_weights * basis$mean2
        ),
        mean3 = sum(
          group_weights * basis$mean3
        ),
        chi12 = sum(
          group_weights * basis$chi12
        ),
        chi13 = sum(
          group_weights * basis$chi13
        ),
        chi23 = sum(
          group_weights * basis$chi23
        ),
        chirality = sum(
          group_weights * basis$chirality
        ),
        active_components = sum(
          group_weights > 1e-8
        ),
        stringsAsFactors = FALSE
      )
    }
  )

  output <- do.call(
    rbind,
    diagnostics
  )

  row.names(output) <- NULL
  output
}


# =============================================================================
# Public model constructor
# =============================================================================

#' Construct asymmetric trivariate angular measures
#'
#' Constructs three Bernstein-Dirichlet mixtures on the trivariate simplex
#' having identical angular first moments and identical pairwise tail-
#' dependence coefficients, but different higher-order orientations.
#'
#' @param chi Named numeric vector containing `chi12`, `chi13`, and `chi23`.
#'   All three values must lie strictly between zero and one.
#' @param order Integer Bernstein order. Larger values provide a more flexible
#'   Dirichlet basis but require a larger linear program.
#' @param delta Separation parameter between zero and one. At `delta = 0`,
#'   all three angular measures coincide. At `delta = 1`, the positive and
#'   negative measures attain the extreme feasible chirality values.
#'
#' @return An object of class `"asymmetric_trivariate_model"` containing the
#'   Dirichlet basis, mixture weights, population diagnostics, and constraint
#'   information.
#'
#' @details
#' The chirality functional is
#'
#' \deqn{
#' (\theta_1-\theta_2)(\theta_2-\theta_3)(\theta_3-\theta_1).
#' }
#'
#' Linear programming is used to maximize and minimize its population
#' expectation subject to
#'
#' \deqn{
#' E(\Theta_j)=1/3
#' }
#'
#' and the requested values of
#'
#' \deqn{
#' \chi_{ij}=3E\{\min(\Theta_i,\Theta_j)\}.
#' }
#'
#' @examples
#' model <- asymmetric_trivariate_model(
#'   chi = c(
#'     chi12 = 0.45,
#'     chi13 = 0.45,
#'     chi23 = 0.45
#'   ),
#'   order = 18,
#'   delta = 0.60
#' )
#'
#' model$diagnostics
#'
#' @seealso [simulate_asymmetric_trivariate()]
#'
#' @export
asymmetric_trivariate_model <- function(
    chi = c(
      chi12 = 0.45,
      chi13 = 0.45,
      chi23 = 0.45
    ),
    order = 18L,
    delta = 1) {

  chi <- .asym_validate_chi(chi)

  if (
    !is.numeric(order) ||
    length(order) != 1L ||
    !is.finite(order) ||
    order != as.integer(order) ||
    order < 6L
  ) {
    stop(
      "`order` must be one integer greater than or equal to 6.",
      call. = FALSE
    )
  }

  order <- as.integer(order)

  if (
    !is.numeric(delta) ||
    length(delta) != 1L ||
    !is.finite(delta) ||
    delta < 0 ||
    delta > 1
  ) {
    stop(
      "`delta` must be one finite number between zero and one.",
      call. = FALSE
    )
  }

  alpha_grid <- .asym_alpha_grid(
    order
  )

  basis <- .asym_basis_summaries(
    alpha_grid
  )

  positive_fit <- .asym_solve_weights(
    basis = basis,
    chi = chi,
    direction = "max",
    order = order
  )

  negative_fit <- .asym_solve_weights(
    basis = basis,
    chi = chi,
    direction = "min",
    order = order
  )

  if (
    positive_fit$chirality > 0 &&
    negative_fit$chirality < 0
  ) {

    positive_fraction <-
      -negative_fit$chirality /
      (
        positive_fit$chirality -
          negative_fit$chirality
      )

  } else {

    warning(
      "The feasible chirality interval does not contain zero. ",
      "The central measure will use an equal mixture of the two endpoint ",
      "solutions.",
      call. = FALSE
    )

    positive_fraction <- 0.5
  }

  balanced_weights <-
    positive_fraction *
    positive_fit$weights +
    (1 - positive_fraction) *
    negative_fit$weights

  balanced_weights <-
    balanced_weights /
    sum(balanced_weights)

  endpoint_weights <- list(
    positive = positive_fit$weights,
    balanced = balanced_weights,
    negative = negative_fit$weights
  )

  measure_weights <- list(
    `Positive direction` =
      (1 - delta) * balanced_weights +
      delta * positive_fit$weights,

    `Balanced group` =
      balanced_weights,

    `Negative direction` =
      (1 - delta) * balanced_weights +
      delta * negative_fit$weights
  )

  measure_weights <- lapply(
    measure_weights,
    function(weights) {
      weights / sum(weights)
    }
  )

  diagnostics <- .asym_population_diagnostics(
    weights = measure_weights,
    basis = basis
  )

  population_error <- max(
    abs(diagnostics$mean1 - 1 / 3),
    abs(diagnostics$mean2 - 1 / 3),
    abs(diagnostics$mean3 - 1 / 3),
    abs(diagnostics$chi12 - chi["chi12"]),
    abs(diagnostics$chi13 - chi["chi13"]),
    abs(diagnostics$chi23 - chi["chi23"])
  )

  if (population_error > 1e-7) {
    stop(
      "The constructed mixtures do not satisfy the requested population ",
      "constraints within numerical tolerance.",
      call. = FALSE
    )
  }

  structure(
    list(
      chi = chi,
      order = order,
      delta = delta,
      alpha_grid = alpha_grid,
      basis = basis,
      endpoint_weights = endpoint_weights,
      weights = measure_weights,
      diagnostics = diagnostics,
      positive_fraction = positive_fraction,
      positive_chirality = positive_fit$chirality,
      negative_chirality = negative_fit$chirality,
      maximum_constraint_error = max(
        positive_fit$constraint_error,
        negative_fit$constraint_error,
        population_error
      )
    ),
    class = c(
      "asymmetric_trivariate_model",
      "list"
    )
  )
}


# =============================================================================
# Internal simulation helpers
# =============================================================================

.asym_rdirichlet <- function(n, alpha) {

  draws <- matrix(
    stats::rgamma(
      n * length(alpha),
      shape = rep(
        alpha,
        each = n
      ),
      rate = 1
    ),
    nrow = n,
    ncol = length(alpha)
  )

  draws / rowSums(draws)
}


.asym_sample_measure <- function(
    n,
    weights,
    alpha_grid) {

  components <- sample.int(
    n = nrow(alpha_grid),
    size = n,
    replace = TRUE,
    prob = weights
  )

  angular <- matrix(
    NA_real_,
    nrow = n,
    ncol = 3L
  )

  for (component in unique(components)) {

    selected <- which(
      components == component
    )

    angular[selected, ] <- .asym_rdirichlet(
      n = length(selected),
      alpha = alpha_grid[component, ]
    )
  }

  colnames(angular) <- c(
    "Theta1",
    "Theta2",
    "Theta3"
  )

  angular
}


# =============================================================================
# Public simulator
# =============================================================================

#' Simulate asymmetric trivariate extremal data
#'
#' Simulates independent entities from the three angular measures constructed
#' by [asymmetric_trivariate_model()].
#'
#' @param model An object returned by [asymmetric_trivariate_model()].
#' @param n Number of observations generated for each entity.
#' @param entities_per_group Number of entities generated from each of the
#'   positive, balanced, and negative angular measures.
#'
#' @return A list containing:
#' \describe{
#'   \item{data}{A data frame containing entity identifiers, latent groups,
#'     radial observations, angular observations, and trivariate observations
#'     with asymptotically unit-Pareto marginal tails.}
#'   \item{entity_key}{A data frame linking entity identifiers to latent
#'     groups and integer labels.}
#'   \item{true_labels}{A named integer vector of true group labels.}
#'   \item{model}{The angular model used for simulation.}
#' }
#'
#' @details
#' A standard Pareto radial variable `R` is generated independently of the
#' angular vector. The observed vector is
#'
#' \deqn{
#' Z = 3R\Theta.
#' }
#'
#' Because each angular component has expectation one third, the components
#' of `Z` have asymptotically unit-Pareto marginal tails.
#'
#' Randomness is controlled through R's standard random-number generator.
#' Use [set.seed()] before calling this function for reproducibility.
#'
#' @examples
#' model <- asymmetric_trivariate_model(
#'   delta = 0.60
#' )
#'
#' set.seed(123)
#'
#' simulation <- simulate_asymmetric_trivariate(
#'   model,
#'   n = 200,
#'   entities_per_group = 2
#' )
#'
#' head(simulation$data)
#' simulation$true_labels
#'
#' angular <- angular_data(
#'   data = simulation$data,
#'   id = "name",
#'   vars = c("Z1", "Z2", "Z3"),
#'   extreme_fraction = 0.10,
#'   margins = "empirical"
#' )
#'
#' @export
simulate_asymmetric_trivariate <- function(
    model,
    n = 1000L,
    entities_per_group = 1L) {

  if (!inherits(
    model,
    "asymmetric_trivariate_model"
  )) {
    stop(
      "`model` must be created by `asymmetric_trivariate_model()`.",
      call. = FALSE
    )
  }

  if (
    !is.numeric(n) ||
    length(n) != 1L ||
    !is.finite(n) ||
    n != as.integer(n) ||
    n < 1L
  ) {
    stop(
      "`n` must be one positive integer.",
      call. = FALSE
    )
  }

  if (
    !is.numeric(entities_per_group) ||
    length(entities_per_group) != 1L ||
    !is.finite(entities_per_group) ||
    entities_per_group != as.integer(entities_per_group) ||
    entities_per_group < 1L
  ) {
    stop(
      "`entities_per_group` must be one positive integer.",
      call. = FALSE
    )
  }

  n <- as.integer(n)
  entities_per_group <- as.integer(
    entities_per_group
  )

  group_names <- names(
    model$weights
  )

  number_entities <-
    length(group_names) *
    entities_per_group

  entity_key <- data.frame(
    name = sprintf(
      "entity_%02d",
      seq_len(number_entities)
    ),
    group = rep(
      group_names,
      each = entities_per_group
    ),
    true_label = rep(
      seq_along(group_names),
      each = entities_per_group
    ),
    stringsAsFactors = FALSE
  )

  simulated_rows <- vector(
    "list",
    number_entities
  )

  for (entity_index in seq_len(
    number_entities
  )) {

    group_name <- entity_key$group[
      entity_index
    ]

    theta <- .asym_sample_measure(
      n = n,
      weights = model$weights[[group_name]],
      alpha_grid = model$alpha_grid
    )

    radial_base <- 1 / pmax(
      stats::runif(n),
      .Machine$double.xmin
    )

    z <- 3 * radial_base * theta

    simulated_rows[[entity_index]] <- data.frame(
      name = entity_key$name[entity_index],
      group = group_name,
      time = seq_len(n),
      Z1 = z[, 1L],
      Z2 = z[, 2L],
      Z3 = z[, 3L],
      radial = rowSums(z),
      Theta1 = theta[, 1L],
      Theta2 = theta[, 2L],
      Theta3 = theta[, 3L],
      stringsAsFactors = FALSE
    )
  }

  simulated_data <- do.call(
    rbind,
    simulated_rows
  )

  row.names(simulated_data) <- NULL

  true_labels <- stats::setNames(
    entity_key$true_label,
    entity_key$name
  )

  structure(
    list(
      data = simulated_data,
      entity_key = entity_key,
      true_labels = true_labels,
      model = model
    ),
    class = c(
      "asymmetric_trivariate_simulation",
      "list"
    )
  )
}
