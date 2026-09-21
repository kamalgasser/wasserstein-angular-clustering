test_that("PAM results support standard silhouette diagnostics", {
  points <- matrix(
    c(0, 0.1, 5, 5.1),
    ncol = 1,
    dimnames = list(c("A", "B", "C", "D"), "x")
  )

  d <- stats::dist(points)
  fit <- angular_cluster(d, k = 2)

  expect_s3_class(fit, "angular_cluster")
  expect_s3_class(fit$model, "pam")
  expect_identical(names(fit$cluster), c("A", "B", "C", "D"))

  expect_equal(fit$cluster["A"], fit$cluster["B"],
               ignore_attr = TRUE)
  expect_equal(fit$cluster["C"], fit$cluster["D"],
               ignore_attr = TRUE)
  expect_true(fit$cluster["A"] != fit$cluster["C"])

  sil <- cluster::silhouette(fit)
  reference <- cluster::silhouette(fit$cluster, d)

  expect_s3_class(sil, "silhouette")
  attr(sil, "call") <- NULL
  attr(reference, "call") <- NULL

  expect_equal(sil, reference)
})

test_that("hierarchical results support silhouette diagnostics", {
  points <- matrix(
    c(0, 0.1, 5, 5.1),
    ncol = 1,
    dimnames = list(c("A", "B", "C", "D"), "x")
  )

  d <- stats::dist(points)

  fit <- angular_cluster(
    d,
    k = 2,
    method = "hierarchical",
    linkage = "average"
  )

  expect_s3_class(fit$model, "hclust")
  expect_equal(fit$cluster, stats::cutree(fit$model, k = 2))
  expect_identical(fit$settings$linkage, "average")

  sil <- cluster::silhouette(fit)
  reference <- cluster::silhouette(fit$cluster, d)

  attr(sil, "call") <- NULL
  attr(reference, "call") <- NULL

  expect_s3_class(sil, "silhouette")
  expect_equal(sil, reference)
})
