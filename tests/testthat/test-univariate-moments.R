test_that("univariate exact moments match exhaustive enumeration", {
  set.seed(42)
  N <- 10L
  n <- 4L
  x <- stats::runif(N)
  y <- stats::runif(N)
  radii <- seq(0, 1.2, by = 0.15)
  D <- as.matrix(stats::dist(cbind(x, y)))
  M <- enum_uni(D, radii, n)

  cf <- csr_moments_r(x, y, radii, n_i = n)
  ccpp <- permfreeG:::csr_uni_moments_cpp(x, y, radii, n)

  expect_equal(cf$mean, pop_mean(M), tolerance = 1e-10)
  expect_equal(cf$var, pop_var(M), tolerance = 1e-10)
  expect_equal(ccpp$mean, pop_mean(M), tolerance = 1e-10)
  expect_equal(ccpp$var, pop_var(M), tolerance = 1e-10)
})

test_that("public API reproduces the exact mean and variance", {
  set.seed(42)
  N <- 10L
  n <- 4L
  d <- data.frame(x = stats::runif(N), y = stats::runif(N),
                  m = factor(c(rep("A", n), rep("B", N - n))))
  radii <- seq(0, 1.2, by = 0.15)
  res <- as.data.frame(exact_gest(d, radii = radii, mark_col = "m",
                                  marks_i = "A"))
  D <- as.matrix(stats::dist(cbind(d$x, d$y)))
  M <- enum_uni(D, radii, n)
  expect_equal(res$csr_mean, pop_mean(M), tolerance = 1e-10)
  expect_equal(res$csr_var, pop_var(M), tolerance = 1e-10)
  expect_true(all(is.na(res$z[res$csr_var == 0])))
})

test_that("independence approximation changes only the variance", {
  set.seed(7)
  N <- 20L
  n <- 6L
  x <- stats::runif(N)
  y <- stats::runif(N)
  radii <- seq(0, 1.5, by = 0.25)
  full <- permfreeG:::csr_uni_moments_cpp(x, y, radii, n)
  indep <- permfreeG:::csr_uni_moments_cpp(x, y, radii, n, covariance = FALSE)
  expect_equal(full$mean, indep$mean, tolerance = 1e-12)
  expect_true(all(full$var >= 0))
  expect_true(all(indep$var >= 0))
})

test_that("exact moments are correctly rounded (independent exact enumeration)", {
  # Ground truth: exhaustive enumeration of all C(30, 5) = 142,506 label
  # assignments with exact integer sums (development harness), converted from
  # the exact rational to the nearest double.  The package engine should agree
  # at the 1e-16 level, not just at the old 1e-10 test tolerance.
  set.seed(20240101)
  x <- stats::runif(30)
  y <- stats::runif(30)
  radii <- seq(0, 1.2, by = 0.1)
  d <- data.frame(x = x, y = y, m = factor(c(rep("A", 5), rep("B", 25))))
  res <- as.data.frame(exact_gest(d, radii = radii, mark_col = "m",
                                  marks_i = "A"))
  mean_truth <- c(0, 0.11609195402298851, 0.32276395379843653,
                  0.54908986288296635, 0.77423968113623287,
                  0.91633194391815076, 0.96472288886081992,
                  0.98952465159361713, 0.99860918136780208,
                  0.99994947581154481, 1, 1, 1)
  var_truth <- c(0, 0.03791165235873916, 0.070223665907946833,
                 0.070673002927707756, 0.040981529686126277,
                 0.015903393777980546, 0.0070689999500450074,
                 0.0021122086080512512, 0.00027791348958709365,
                 1.0102284997425529e-05, 0, 0, 0)
  expect_equal(res$csr_mean, mean_truth, tolerance = 1e-14)
  expect_equal(res$csr_var, var_truth, tolerance = 1e-14)
})

test_that("a deterministic neighbourhood tail returns exact (1, 0)", {
  set.seed(11)
  N <- 20L
  n <- 5L
  d <- data.frame(x = stats::runif(N), y = stats::runif(N),
                  m = factor(c(rep("A", n), rep("B", N - n))))
  # 1.5 exceeds the largest possible distance (sqrt(2)) in the unit square, so
  # every point is a neighbour of every other and G == 1 for all permutations.
  radii <- c(0, 0.5, 1.5)
  res <- as.data.frame(exact_gest(d, radii = radii, mark_col = "m",
                                  marks_i = "A"))
  expect_identical(res$csr_mean[3L], 1)
  expect_identical(res$csr_var[3L], 0)
  expect_true(is.na(res$z[3L]))
})

test_that("exact mean agrees with a permutation run", {
  skip_on_cran()
  set.seed(1)
  N <- 20L
  n <- 6L
  d <- data.frame(x = stats::runif(N), y = stats::runif(N),
                  m = factor(c(rep("A", n), rep("B", N - n))))
  radii <- seq(0, 1.5, by = 0.25)
  ex <- as.data.frame(exact_gest(d, radii = radii, mark_col = "m",
                                 marks_i = "A"))
  pm <- permute_gest(d, radii = radii, mark_col = "m", marks_i = "A",
                     nsim = 400L)
  expect_equal(ex$csr_mean, pm$mean, tolerance = 0.05)
})
