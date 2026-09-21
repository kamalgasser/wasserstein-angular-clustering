make_trivariate_angular_data <- function() {

  structure(
    list(
      A = list(
        theta_extreme = rbind(
          c(X1 = 1, X2 = 0, X3 = 0),
          c(X1 = 0, X2 = 1, X3 = 0),
          c(X1 = 0, X2 = 0, X3 = 1),
          c(X1 = 1 / 3, X2 = 1 / 3, X3 = 1 / 3)
        )
      ),
      B = list(
        theta_extreme = rbind(
          c(X1 = 0.60, X2 = 0.30, X3 = 0.10),
          c(X1 = 0.20, X2 = 0.50, X3 = 0.30),
          c(X1 = 0.10, X2 = 0.20, X3 = 0.70)
        )
      ),
      C = list(
        theta_extreme = rbind(
          c(X1 = 0.70, X2 = 0.10, X3 = 0.20),
          c(X1 = 0.20, X2 = 0.70, X3 = 0.10),
          c(X1 = 0.30, X2 = 0.20, X3 = 0.50)
        )
      )
    ),
    settings = list(
      variables = c("X1", "X2", "X3"),
      id = "name",
      margins = "empirical",
      extreme_fraction = 0.10
    ),
    class = c("angular_data", "list")
  )
}


test_that("plot_angular_simplex returns a ggplot", {

  angular <- make_trivariate_angular_data()

  plot <- plot_angular_simplex(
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

  expect_true(
    all(is.finite(plot$data$simplex_x))
  )

  expect_true(
    all(is.finite(plot$data$simplex_y))
  )
})


test_that("simplex vertices and centre are projected correctly", {

  angular <- make_trivariate_angular_data()

  plot <- plot_angular_simplex(
    angular,
    entities = "A"
  )

  entity_a <- plot$data

  expect_equal(
    entity_a$simplex_x,
    c(0, 0.5, 1, 0.5),
    tolerance = 1e-12
  )

  expect_equal(
    entity_a$simplex_y,
    c(
      0,
      sqrt(3) / 2,
      0,
      sqrt(3) / 6
    ),
    tolerance = 1e-12
  )
})


test_that("one or several entities can be selected", {

  angular <- make_trivariate_angular_data()

  one_entity <- plot_angular_simplex(
    angular,
    entities = "C"
  )

  expect_equal(
    unique(as.character(one_entity$data$entity)),
    "C"
  )

  all_entities <- plot_angular_simplex(
    angular
  )

  expect_equal(
    unique(as.character(all_entities$data$entity)),
    c("A", "B", "C")
  )
})


test_that("entity order is preserved", {

  angular <- make_trivariate_angular_data()

  plot <- plot_angular_simplex(
    angular,
    entities = c("C", "A")
  )

  expect_equal(
    levels(plot$data$entity),
    c("C", "A")
  )
})


test_that("faceting can be enabled", {

  angular <- make_trivariate_angular_data()

  plot <- plot_angular_simplex(
    angular,
    entities = c("A", "B"),
    facet = TRUE
  )

  expect_true(
    inherits(
      plot$facet,
      "FacetWrap"
    )
  )
})


test_that("the simplex grid can be removed", {

  angular <- make_trivariate_angular_data()

  with_grid <- plot_angular_simplex(
    angular,
    entities = "A",
    grid = TRUE
  )

  without_grid <- plot_angular_simplex(
    angular,
    entities = "A",
    grid = FALSE
  )

  expect_equal(
    length(with_grid$layers),
    length(without_grid$layers) + 1L
  )
})


test_that("unknown entities produce an informative error", {

  angular <- make_trivariate_angular_data()

  expect_error(
    plot_angular_simplex(
      angular,
      entities = c("A", "Unknown")
    ),
    "Unknown entity: Unknown",
    fixed = TRUE
  )
})


test_that("plot_angular_simplex rejects non-trivariate data", {

  angular <- make_trivariate_angular_data()

  angular[[1]]$theta_extreme <-
    angular[[1]]$theta_extreme[, 1:2]

  attr(angular, "settings")$variables <- c(
    "X1",
    "X2"
  )

  expect_error(
    plot_angular_simplex(angular),
    "requires exactly three variables",
    fixed = TRUE
  )
})


test_that("plot arguments are validated", {

  angular <- make_trivariate_angular_data()

  expect_error(
    plot_angular_simplex(
      angular,
      variable_labels = c("Only", "Two")
    ),
    "`variable_labels` must be a character vector of length three.",
    fixed = TRUE
  )

  expect_error(
    plot_angular_simplex(
      angular,
      point_size = 0
    ),
    "`point_size` must be one positive finite number.",
    fixed = TRUE
  )

  expect_error(
    plot_angular_simplex(
      angular,
      alpha = 2
    ),
    "`alpha` must be between zero and one.",
    fixed = TRUE
  )

  expect_error(
    plot_angular_simplex(
      angular,
      facet = 1
    ),
    "`facet` must be `TRUE` or `FALSE`.",
    fixed = TRUE
  )
})
