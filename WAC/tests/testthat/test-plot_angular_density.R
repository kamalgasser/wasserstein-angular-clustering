make_bivariate_angular_data <- function() {

  structure(
    list(
      A = list(
        theta_extreme = cbind(
          X1 = c(0.10, 0.20, 0.35, 0.55, 0.75),
          X2 = c(0.90, 0.80, 0.65, 0.45, 0.25)
        )
      ),
      B = list(
        theta_extreme = cbind(
          X1 = c(0.30, 0.45, 0.60, 0.75, 0.90),
          X2 = c(0.70, 0.55, 0.40, 0.25, 0.10)
        )
      ),
      C = list(
        theta_extreme = cbind(
          X1 = c(0.15, 0.25, 0.50, 0.70, 0.85),
          X2 = c(0.85, 0.75, 0.50, 0.30, 0.15)
        )
      )
    ),
    settings = list(
      variables = c("X1", "X2"),
      id = "name",
      margins = "empirical",
      extreme_fraction = 0.10
    ),
    class = c("angular_data", "list")
  )
}


test_that("plot_angular_density returns a ggplot", {

  angular <- make_bivariate_angular_data()

  plot <- plot_angular_density(
    angular,
    entities = c("A", "B")
  )

  expect_s3_class(
    plot,
    "ggplot"
  )

  expect_equal(
    unique(as.character(plot$data$entity)),
    c("A", "B")
  )

  expect_equal(
    range(plot$data$theta),
    c(0, 1)
  )

  expect_true(
    all(is.finite(plot$data$density))
  )

  expect_true(
    all(plot$data$density >= 0)
  )
})


test_that("one or several entities can be selected", {

  angular <- make_bivariate_angular_data()

  one_entity <- plot_angular_density(
    angular,
    entities = "C"
  )

  expect_equal(
    unique(as.character(one_entity$data$entity)),
    "C"
  )

  all_entities <- plot_angular_density(
    angular
  )

  expect_equal(
    unique(as.character(all_entities$data$entity)),
    c("A", "B", "C")
  )
})


test_that("entity order is preserved", {

  angular <- make_bivariate_angular_data()

  plot <- plot_angular_density(
    angular,
    entities = c("C", "A")
  )

  expect_equal(
    levels(plot$data$entity),
    c("C", "A")
  )
})


test_that("unknown entities produce an informative error", {

  angular <- make_bivariate_angular_data()

  expect_error(
    plot_angular_density(
      angular,
      entities = c("A", "Unknown")
    ),
    "Unknown entity: Unknown",
    fixed = TRUE
  )
})


test_that("plot_angular_density rejects non-bivariate data", {

  angular <- make_bivariate_angular_data()

  angular[[1]]$theta_extreme <- cbind(
    angular[[1]]$theta_extreme,
    X3 = 0.25
  )

  attr(angular, "settings")$variables <- c(
    "X1",
    "X2",
    "X3"
  )

  expect_error(
    plot_angular_density(angular),
    "requires exactly two variables",
    fixed = TRUE
  )
})


test_that("plot arguments are validated", {

  angular <- make_bivariate_angular_data()

  expect_error(
    plot_angular_density(
      angular,
      adjust = 0
    ),
    "`adjust` must be one positive finite number.",
    fixed = TRUE
  )

  expect_error(
    plot_angular_density(
      angular,
      variable_labels = "Only one label"
    ),
    "`variable_labels` must be a character vector of length two.",
    fixed = TRUE
  )

  expect_error(
    plot_angular_density(
      angular,
      alpha = 2
    ),
    "`alpha` must be between zero and one.",
    fixed = TRUE
  )
})
