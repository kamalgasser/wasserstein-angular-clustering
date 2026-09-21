test_that("Wasserstein helpers handle unequal sample sizes", {
  expect_equal(
    wasserstein_1d(c(0, 2), c(0, 0, 0)),
    1
  )

  expect_equal(
    wasserstein_1d(c(1, 2, 3), c(1, 2, 3)),
    0
  )

  x <- rbind(c(0, 0), c(2, 0))
  y <- rbind(c(0, 0), c(0, 0), c(0, 0))

  expect_equal(wasserstein_points(x, y), 1)
  expect_equal(wasserstein_points(y, x), 1)
})

test_that("trivariate angular distances match Aitchison geometry", {
  input <- data.frame(
    station = c("A", "B", "A", "B"),
    x = c(1, 2, 4, 5),
    y = c(2, 3, 5, 6),
    z = c(3, 4, 6, 7)
  )

  angular <- angular_data(
    input,
    id = "station",
    vars = c("x", "y", "z"),
    margins = "pareto",
    extreme_fraction = 0.5
  )

  d <- angular_distance(angular)

  theta_a <- angular$A$theta_extreme[1, ]
  theta_b <- angular$B$theta_extreme[1, ]
  log_difference <- log(theta_a) - log(theta_b)

  expected <- sqrt(
    sum(outer(log_difference, log_difference, "-")^2) /
      (2 * length(theta_a))
  )

  expect_s3_class(d, "dist")
  expect_identical(attr(d, "Labels"), c("A", "B"))
  expect_equal(as.numeric(d), expected)
  expect_equal(diag(as.matrix(d)), c(A = 0, B = 0))

  d_simplex <- angular_distance(angular, geometry = "simplex")

  expected_simplex <- sqrt(sum((theta_a - theta_b)^2))

  expect_equal(as.numeric(d_simplex), expected_simplex)
})


