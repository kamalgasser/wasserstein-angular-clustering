test_that("supplied Pareto data produce correct angular coordinates", {
  input <- data.frame(
    station = c("A", "A"),
    x = c(2, 4),
    y = c(3, 2),
    z = c(5, 4)
  )

  result <- angular_data(
    input,
    id = "station",
    vars = c("x", "y", "z"),
    margins = "pareto",
    extreme_fraction = 0.5
  )

  expect_s3_class(result, "angular_data")

  expect_equal(result$A$radial, c(10, 10))

  expected_theta <- matrix(
    c(0.2, 0.3, 0.5,
      0.4, 0.2, 0.4),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(NULL, c("x", "y", "z"))
  )

  expect_equal(result$A$theta, expected_theta)
  expect_equal(rowSums(result$A$theta), c(1, 1))
  expect_equal(result$A$threshold, 10)
  expect_equal(result$A$extreme, c(TRUE, TRUE))
  expect_equal(result$A$theta_extreme, expected_theta)
})

test_that("extreme selection preserves original row indices", {
  input <- data.frame(
    station = c("A", "B", "A", "B"),
    x = c(1, 2, 4, 5),
    y = c(2, 3, 5, 6),
    z = c(3, 4, 6, 7)
  )

  result <- angular_data(
    input,
    id = "station",
    vars = c("x", "y", "z"),
    margins = "pareto",
    extreme_fraction = 0.5
  )

  expect_equal(result$A$threshold, 10.5)
  expect_equal(result$B$threshold, 13.5)

  expect_equal(result$A$extreme, c(FALSE, TRUE))
  expect_equal(result$B$extreme, c(FALSE, TRUE))

  expect_equal(result$A$row_indices, 3L)
  expect_equal(result$B$row_indices, 4L)

  expect_equal(
    result$A$theta_extreme,
    result$A$theta[2, , drop = FALSE]
  )
})

test_that("empirical margins use average ranks for ties", {
  input <- data.frame(
    station = rep("A", 3),
    x = c(1, 1, 3),
    y = c(1, 2, 3)
  )

  result <- angular_data(
    input,
    id = "station",
    vars = c("x", "y"),
    extreme_fraction = 1
  )

  # x ranks: 1.5, 1.5, 3; y ranks: 1, 2, 3.
  # Divide by n + 1 = 4, then apply 1 / (1 - u).
  expected_pareto <- cbind(
    x = c(1.6, 1.6, 4),
    y = c(4 / 3, 2, 4)
  )

  expected_radial <- rowSums(expected_pareto)
  expected_theta <- sweep(
    expected_pareto, 1L, expected_radial, "/"
  )

  expect_equal(result$A$radial, expected_radial)
  expect_equal(result$A$theta, expected_theta)
  expect_equal(result$A$extreme, rep(TRUE, 3))
})

test_that("invalid inputs produce informative errors", {
  input <- data.frame(
    station = c("A", "A"),
    x = c(1, 2),
    y = c(2, 3)
  )

  expect_error(
    angular_data(input, "station", c("x", "y"),
                 extreme_fraction = 2),
    "extreme_fraction must be greater than 0 and at most 1",
    fixed = TRUE
  )

  missing_id <- input
  missing_id$station[1] <- NA_character_

  expect_error(
    angular_data(missing_id, "station", c("x", "y")),
    "Entity identifiers cannot be missing",
    fixed = TRUE
  )

  missing_value <- input
  missing_value$x[1] <- NA_real_

  expect_error(
    angular_data(missing_value, "station", c("x", "y")),
    "Measurement columns cannot contain missing or infinite values",
    fixed = TRUE
  )

  invalid_pareto <- input
  invalid_pareto$x[1] <- 0.5

  expect_error(
    angular_data(invalid_pareto, "station", c("x", "y"),
                 margins = "pareto"),
    "all measurement values must be at least 1",
    fixed = TRUE
  )
})
