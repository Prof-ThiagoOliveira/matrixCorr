test_that("complete Pearson preserves large-offset associations in all outputs", {
  x <- cbind(a = c(1, 3, 5, 8, 10, 15),
             b = c(0, 2, 6, 7, 12, 14),
             c = c(15, 12, 9, 8, 3, 2),
             constant = 1)
  x <- sweep(x, 2L, c(1e9, 1e9, 0, 1e9), "+")
  expected <- stats::cor(x[, 1:3])
  expect_equal(estimate(pearson_corr(x))[1:3, 1:3], expected, tolerance = 1e-12)
  expect_true(all(is.na(estimate(pearson_corr(x))[, "constant"])))

  sparse <- pearson_corr(x, output = "sparse", threshold = 0.8, diag = FALSE)
  diag(expected) <- 0
  expect_equal(as.matrix(estimate(sparse))[1:3, 1:3], expected, tolerance = 1e-12)
  triplets <- pearson_threshold_triplets_cpp(x, 0.8, FALSE, block_size = 2L)
  expect_length(triplets$x, 3L)
  expect_equal(triplets$x, expected[cbind(triplets$i, triplets$j)], tolerance = 1e-12)
})

test_that("complete CCC preserves original mean differences at large offsets", {
  x <- cbind(a = c(1, 3, 5, 8, 10, 15),
             b = c(0, 2, 6, 7, 12, 14) + 2,
             c = c(15, 12, 9, 8, 3, 2))
  shifted <- x + 1e9
  cov_pop <- stats::cov(x) * (nrow(x) - 1) / nrow(x)
  gap <- outer(colMeans(x), colMeans(x), "-")
  expected <- 2 * cov_pop / (outer(diag(cov_pop), diag(cov_pop), "+") + gap^2)

  expect_equal(estimate(ccc(shifted)), expected, tolerance = 1e-12)
  for (component in c("est", "lwr.ci", "upr.ci")) {
    expect_equal(ccc(shifted, ci = TRUE)[[component]],
                 ccc(x, ci = TRUE)[[component]], tolerance = 1e-12)
  }
  diag(expected) <- 0
  sparse <- ccc(shifted, output = "sparse", threshold = 0.8, diag = FALSE)
  expect_equal(as.matrix(estimate(sparse)), expected, tolerance = 1e-12)

  triplets <- ccc_threshold_triplets_cpp(shifted, 0.8, FALSE, block_size = 2L)
  expect_length(triplets$x, 3L)
  expect_equal(triplets$x, expected[cbind(triplets$i, triplets$j)], tolerance = 1e-12)

  shifted[, "c"] <- x[, "c"]
  expected_mixed <- expected[1, 3] *
    (cov_pop[1, 1] + cov_pop[3, 3] + gap[1, 3]^2) /
    (cov_pop[1, 1] + cov_pop[3, 3] + (gap[1, 3] + 1e9)^2)
  expect_equal(estimate(ccc(shifted))[1, 3] / expected_mixed, 1, tolerance = 1e-12)
})
