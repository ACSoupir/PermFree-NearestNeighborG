test_that("border correction matches subset enumeration", {
  set.seed(3)
  N <- 10L
  n <- 4L
  d <- data.frame(x = stats::runif(N), y = stats::runif(N))
  d$m <- factor(c(rep("A", n), rep("B", N - n)))
  pp <- spatstat.geom::ppp(d$x, d$y,
                           window = spatstat.geom::owin(c(0, 1), c(0, 1)),
                           marks = d$m)
  radii <- seq(0, 0.3, by = 0.05)
  bd <- spatstat.geom::bdist.points(pp)
  D <- as.matrix(stats::dist(cbind(d$x, d$y)))
  ci <- utils::combn(N, n)
  est <- matrix(NA_real_, ncol(ci), length(radii))
  for (c in seq_len(ncol(ci))) {
    S <- ci[, c]
    nnd <- apply(D[S, S], 1, function(z) min(z[z > 0]))
    for (k in seq_along(radii)) {
      den <- sum(bd[S] > radii[k])
      est[c, k] <- if (den > 0) {
        sum(nnd <= radii[k] & bd[S] > radii[k]) / den
      } else NA_real_
    }
  }
  # The exact moments are conditional on the estimator being defined (Y > 0),
  # so compare with the conditional sample moments over the defined subsets.
  ppos_enum <- colMeans(!is.na(est))
  em <- colMeans(est, na.rm = TRUE)
  ev <- apply(est, 2L, function(z) {
    m <- mean(z, na.rm = TRUE)
    mean((z - m)^2, na.rm = TRUE)
  })

  res <- exact_gest(pp, radii = radii, marks_i = "A", correction = "rs")
  gr <- as.data.frame(res)
  expect_equal(res$ppos, ppos_enum, tolerance = 1e-14)
  ok <- ppos_enum > 0
  expect_true(any(ok))
  expect_equal(gr$csr_mean[ok], em[ok], tolerance = 1e-12)
  expect_equal(gr$csr_var[ok], ev[ok], tolerance = 1e-12)
  expect_true(all(is.na(gr$csr_mean[!ok])))
  expect_true(all(is.na(gr$csr_var[!ok])))
})

test_that("han and km mean-field curves track the permutation mean", {
  skip_on_cran()
  set.seed(99)
  N <- 40L
  n <- 15L
  d <- data.frame(x = stats::runif(N), y = stats::runif(N))
  d$m <- factor(c(rep("A", n), rep("B", N - n)))
  pp <- spatstat.geom::ppp(d$x, d$y,
                           window = spatstat.geom::owin(c(0, 1), c(0, 1)),
                           marks = d$m)
  radii <- seq(0, 0.4, by = 0.05)
  for (cor in c("han", "km")) {
    ex <- as.data.frame(exact_gest(pp, radii = radii, marks_i = "A",
                                   correction = cor))
    pm <- permute_gest(pp, radii = radii, marks_i = "A",
                       correction = cor, nsim = 200L)
    fin <- is.finite(ex$csr_mean) & is.finite(pm$mean)
    expect_true(any(fin))
    expect_equal(ex$csr_mean[fin], pm$mean[fin], tolerance = 0.12)
    expect_true(all(is.na(ex$csr_var)))
  }
})

test_that("han and km return well-formed curves", {
  radii <- seq(0, 1.5, by = 0.25)
  for (cor in c("han", "km")) {
    res <- exact_gest(sim_nnG, radii = radii, mark_col = "m", marks_i = "A",
                      correction = cor)
    df <- as.data.frame(res)
    expect_true(all(is.finite(df$csr_mean) | is.na(df$csr_mean)))
    fin <- df$csr_mean[is.finite(df$csr_mean)]
    expect_true(all(fin >= 0 & fin <= 1))
    expect_true(all(is.na(df$csr_var)))
    expect_false(res$exact)
  }
})

test_that("cross reduced-sample curve is well formed", {
  set.seed(5)
  N <- 20L
  ni <- 5L
  nj <- 7L
  d <- data.frame(x = stats::runif(N), y = stats::runif(N),
                  m = factor(c(rep("A", ni), rep("B", nj),
                               rep("C", N - ni - nj))))
  pp <- spatstat.geom::ppp(d$x, d$y,
                           window = spatstat.geom::owin(c(0, 1), c(0, 1)),
                           marks = d$m)
  radii <- seq(0, 0.4, by = 0.05)
  gr <- as.data.frame(exact_gcross(pp, radii = radii, marks_i = "A",
                                   marks_j = "B", correction = "rs"))
  fin <- is.finite(gr$csr_mean)
  expect_true(any(fin))
  expect_true(all(gr$csr_mean[fin] >= 0 & gr$csr_mean[fin] <= 1))
  vfin <- is.finite(gr$csr_var)
  expect_true(any(vfin))
  expect_true(all(gr$csr_var[vfin] >= 0))
})

test_that("cross han/km fail with an informative message", {
  radii <- seq(0, 1.5, by = 0.25)
  expect_error(exact_gcross(sim_nnG, radii = radii, mark_col = "m",
                            marks_i = "A", marks_j = "B",
                            correction = "han"),
               "univariate")
})
