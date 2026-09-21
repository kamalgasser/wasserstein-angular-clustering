test_that("asymmetric model satisfies population constraints", {

  model <- asymmetric_trivariate_model(
    chi = c(
      chi12 = 0.45,
      chi13 = 0.45,
      chi23 = 0.45
    ),
    order = 18L,
    delta = 0.60
  )

  expect_s3_class(
    model,
    "asymmetric_trivariate_model"
  )

  for (variable in c("mean1", "mean2", "mean3")) {
    expect_equal(
      model$diagnostics[[variable]],
      rep(1 / 3, 3),
      tolerance = 1e-8
    )
  }

  for (variable in c("chi12", "chi13", "chi23")) {
    expect_equal(
      model$diagnostics[[variable]],
      rep(0.45, 3),
      tolerance = 1e-8
    )
  }

  expect_lt(
    model$maximum_constraint_error,
    1e-7
  )
})


test_that("chirality directions are correctly constructed", {

  model <- asymmetric_trivariate_model(
    order = 18L,
    delta = 1
  )

  chirality <- stats::setNames(
    model$diagnostics$chirality,
    model$diagnostics$group
  )

  positive_chirality <- unname(
    chirality["Positive direction"]
  )

  balanced_chirality <- unname(
    chirality["Balanced group"]
  )

  negative_chirality <- unname(
    chirality["Negative direction"]
  )

  expect_gt(
    positive_chirality,
    0
  )

  expect_lt(
    negative_chirality,
    0
  )

  expect_equal(
    balanced_chirality,
    0,
    tolerance = 1e-10
  )

  expect_equal(
    positive_chirality,
    -negative_chirality,
    tolerance = 1e-8
  )
})


test_that("delta zero makes all measures identical", {

  model <- asymmetric_trivariate_model(
    delta = 0
  )

  expect_equal(
    model$weights[["Positive direction"]],
    model$weights[["Balanced group"]],
    tolerance = 1e-12
  )

  expect_equal(
    model$weights[["Negative direction"]],
    model$weights[["Balanced group"]],
    tolerance = 1e-12
  )
})


test_that("simulation has expected dimensions and labels", {

  model <- asymmetric_trivariate_model(
    delta = 0.60
  )

  set.seed(123)

  simulation <- simulate_asymmetric_trivariate(
    model = model,
    n = 50L,
    entities_per_group = 2L
  )

  expect_s3_class(
    simulation,
    "asymmetric_trivariate_simulation"
  )

  expect_equal(
    dim(simulation$data),
    c(300L, 10L)
  )

  expect_equal(
    nrow(simulation$entity_key),
    6L
  )

  expect_equal(
    length(simulation$true_labels),
    6L
  )

  expect_equal(
    names(simulation$true_labels),
    simulation$entity_key$name
  )

  expect_equal(
    sort(
      unique(simulation$true_labels)
    ),
    1:3
  )
})


test_that("simulated angular and radial quantities are coherent", {

  model <- asymmetric_trivariate_model(
    delta = 0.80
  )

  set.seed(456)

  simulation <- simulate_asymmetric_trivariate(
    model = model,
    n = 100L,
    entities_per_group = 1L
  )

  simulated_data <- simulation$data

  theta <- as.matrix(
    simulated_data[
      ,
      c(
        "Theta1",
        "Theta2",
        "Theta3"
      )
    ]
  )

  z <- as.matrix(
    simulated_data[
      ,
      c(
        "Z1",
        "Z2",
        "Z3"
      )
    ]
  )

  expect_equal(
    rowSums(theta),
    rep(
      1,
      nrow(theta)
    ),
    tolerance = 1e-12
  )

  expect_true(
    all(theta > 0)
  )

  expect_true(
    all(z > 0)
  )

  expect_equal(
    simulated_data$radial,
    rowSums(z),
    tolerance = 1e-12
  )

  expect_equal(
    unname(
      z / rowSums(z)
    ),
    unname(theta),
    tolerance = 1e-12
  )
})


test_that("simulation is reproducible under set.seed", {

  model <- asymmetric_trivariate_model(
    delta = 0.50
  )

  set.seed(1992)

  simulation_1 <- simulate_asymmetric_trivariate(
    model = model,
    n = 25L,
    entities_per_group = 1L
  )

  set.seed(1992)

  simulation_2 <- simulate_asymmetric_trivariate(
    model = model,
    n = 25L,
    entities_per_group = 1L
  )

  expect_identical(
    simulation_1$data,
    simulation_2$data
  )

  expect_identical(
    simulation_1$entity_key,
    simulation_2$entity_key
  )

  expect_identical(
    simulation_1$true_labels,
    simulation_2$true_labels
  )
})


test_that("simulated data are compatible with angular_data", {

  model <- asymmetric_trivariate_model(
    delta = 1
  )

  set.seed(789)

  simulation <- simulate_asymmetric_trivariate(
    model = model,
    n = 200L,
    entities_per_group = 1L
  )

  angular <- angular_data(
    data = simulation$data,
    id = "name",
    vars = c(
      "Z1",
      "Z2",
      "Z3"
    ),
    extreme_fraction = 0.10,
    margins = "empirical"
  )

  expect_s3_class(
    angular,
    "angular_data"
  )

  expect_equal(
    length(angular),
    3L
  )

  dimensions <- vapply(
    angular,
    function(entity) {
      ncol(
        entity$theta_extreme
      )
    },
    integer(1)
  )

  extreme_counts <- vapply(
    angular,
    function(entity) {
      nrow(
        entity$theta_extreme
      )
    },
    integer(1)
  )

  expect_equal(
    unname(dimensions),
    rep(3L, 3)
  )

  expect_equal(
    unname(extreme_counts),
    rep(20L, 3)
  )
})


test_that("model arguments are validated", {

  expect_error(
    asymmetric_trivariate_model(
      chi = c(
        0.45,
        0.45,
        0.45
      )
    ),
    "must be named",
    fixed = TRUE
  )

  expect_error(
    asymmetric_trivariate_model(
      chi = c(
        chi12 = 0,
        chi13 = 0.45,
        chi23 = 0.45
      )
    ),
    "strictly between zero and one",
    fixed = TRUE
  )

  expect_error(
    asymmetric_trivariate_model(
      chi = c(
        chi12 = 0.90,
        chi13 = 0.90,
        chi23 = 0.10
      )
    ),
    "necessary trivariate constraint",
    fixed = TRUE
  )

  expect_error(
    asymmetric_trivariate_model(
      order = 5L
    ),
    "greater than or equal to 6",
    fixed = TRUE
  )

  expect_error(
    asymmetric_trivariate_model(
      order = 18.5
    ),
    "must be one integer",
    fixed = TRUE
  )

  expect_error(
    asymmetric_trivariate_model(
      delta = -0.1
    ),
    "between zero and one",
    fixed = TRUE
  )

  expect_error(
    asymmetric_trivariate_model(
      delta = 1.5
    ),
    "between zero and one",
    fixed = TRUE
  )
})


test_that("simulation arguments are validated", {

  model <- asymmetric_trivariate_model()

  expect_error(
    simulate_asymmetric_trivariate(
      model = list(),
      n = 100L
    ),
    "must be created by",
    fixed = TRUE
  )

  expect_error(
    simulate_asymmetric_trivariate(
      model = model,
      n = 0L
    ),
    "`n` must be one positive integer.",
    fixed = TRUE
  )

  expect_error(
    simulate_asymmetric_trivariate(
      model = model,
      n = 10.5
    ),
    "`n` must be one positive integer.",
    fixed = TRUE
  )

  expect_error(
    simulate_asymmetric_trivariate(
      model = model,
      entities_per_group = 0L
    ),
    "`entities_per_group` must be one positive integer.",
    fixed = TRUE
  )
})
