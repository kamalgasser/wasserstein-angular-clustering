test_that("runs declustering keeps one maximum per event", {
  input <- data.frame(
    site = "A",
    day = 1:12,
    x = c(1, 9, 8, 3, 2, 1.5, 7, 1.2, 1.1, 2.5, 10, 9.5),
    y = c(2, 8, 9, 1, 2.2, 1.3, 6, 2.1, 1.4, 1.6, 9.5, 10)
  )

  angular <- angular_data(
    input,
    id = "site",
    vars = c("x", "y"),
    extreme_fraction = 0.4
  )

  events <- decluster_runs(angular, time = input$day, run_length = 1)

  # Exceedances on days 2, 3, 7, 11 and 12 form three runs: {2, 3}, {7},
  # {11, 12}. Within each run the largest radial value is retained.
  raw_rows <- angular$A$row_indices
  expect_equal(raw_rows, c(2L, 3L, 7L, 11L, 12L))

  radial <- angular$A$radial
  expected <- c(
    c(2L, 3L)[which.max(radial[c(2, 3)])],
    7L,
    c(11L, 12L)[which.max(radial[c(11, 12)])]
  )

  expect_s3_class(events, "angular_data")
  expect_equal(events$A$row_indices, expected)
  expect_equal(sum(events$A$extreme), 3L)
  expect_equal(events$A$n_exceedances, 5L)
  expect_equal(
    events$A$theta_extreme,
    angular$A$theta[expected, , drop = FALSE]
  )
  expect_equal(attr(events, "settings")$declustering$run_length, 1)

  # Gaps between successive exceedances are 1, 4, 4 and 1 days, so a run
  # length of four merges all exceedances into a single event.
  merged <- decluster_runs(angular, time = input$day, run_length = 4)
  expect_equal(sum(merged$A$extreme), 1L)
  expect_equal(merged$A$row_indices, which.max(angular$A$radial))
})

test_that("declustering respects time order and original row indices", {
  input <- data.frame(
    site = rep(c("A", "B"), each = 6),
    day = as.Date("2000-01-01") + c(5:0, 0:5),
    x = c(1, 2, 9, 8, 1, 7, 7, 1, 8, 9, 2, 1),
    y = c(1, 2, 8, 9, 1, 6, 6, 1, 9, 8, 2, 1)
  )

  angular <- angular_data(
    input,
    id = "site",
    vars = c("x", "y"),
    extreme_fraction = 0.5
  )

  events <- decluster_runs(angular, time = input$day, run_length = 1)

  for (site in c("A", "B")) {
    rows <- events[[site]]$row_indices
    expect_true(all(input$site[rows] == site))
    expect_true(all(rows %in% angular[[site]]$row_indices))
  }

  expect_error(decluster_runs(events, time = input$day), "already")
  expect_error(decluster_runs(angular, time = input$day[1:3]), "aligned")
  expect_error(decluster_runs(angular, time = input$day, run_length = 0),
               "run_length")
})

test_that("declustered objects work with distances and plots", {
  set.seed(1)
  input <- data.frame(
    site = rep(c("A", "B", "C"), each = 200),
    day = rep(1:200, 3),
    x = stats::rexp(600),
    y = stats::rexp(600),
    z = stats::rexp(600)
  )

  events <- decluster_runs(
    angular_data(input, "site", c("x", "y", "z"), extreme_fraction = 0.1),
    time = input$day
  )

  d <- angular_distance(events)
  expect_s3_class(d, "dist")
  expect_s3_class(plot_angular_simplex(events), "ggplot")
  expect_output(print(events), "Runs declustering")
})
