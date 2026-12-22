test_that("exact reduced-sample moments match exhaustive enumeration", {
  set.seed(7)
  N <- 12L
  n <- 4L
  # four interior points plus a hull ring, so that bdist > 0 for the interior
  x <- c(0, 1, 1, 0, 0.2, 0.8, 0.5, 0.3, 0.7, 0.5, 0.45, 0.55)
  y <- c(0, 0, 1, 1, 0.2, 0.8, 0.5, 0.7, 0.3, 0.2, 0.6, 0.4)
  x <- x + stats::runif(N, -0.02, 0.02)
  y <- y + stats::runif(N, -0.02, 0.02)
  m <- factor(c(rep("A", n), rep("B", N - n)))
  pp <- spatstat.geom::ppp(x, y,
                           window = spatstat.geom::convexhull.xy(x, y),
                           marks = m)
  bd <- spatstat.geom::bdist.points(pp)
  radii <- seq(0, 0.35, by = 0.05)
  D <- as.matrix(stats::dist(cbind(x, y)))
  ci <- utils::combn(N, n)

  est <- matrix(NA_real_, ncol(ci), length(radii))
  for (c in seq_len(ncol(ci))) {
    S <- ci[, c]
    nnd <- apply(D[S, S], 1, function(z) min(z[z > 0]))
    for (k in seq_along(radii)) {
      den <- sum(bd[S] > radii[k])
      est[c, k] <- if (den > 0) {
        sum(nnd <= radii[k] & bd[S] > radii[k]) / den
      } else {
        NA_real_
      }
    }
  }
  ppos <- colMeans(!is.na(est))
  em <- colMeans(est, na.rm = TRUE)
  ev <- apply(est, 2L, function(z) {
    m <- mean(z, na.rm = TRUE)
    mean((z - m)^2, na.rm = TRUE)
  })

  out <- permfreeG:::rs_moments_cpp(x, y, bd, radii, n, -1L)
  expect_equal(out$ppos, ppos, tolerance = 1e-14)
  ok <- ppos > 0
  expect_equal(out$mean[ok], em[ok], tolerance = 1e-12)
  expect_equal(out$var[ok], ev[ok], tolerance = 1e-12)
  expect_equal(out$mean_unc[ok], em[ok] * ppos[ok], tolerance = 1e-12)
  expect_true(all(is.na(out$mean[!ok])))

  gr <- exact_gest(pp, radii = radii, marks_i = "A", correction = "rs")
  expect_true(gr$exact)
  expect_equal(gr$ppos, ppos, tolerance = 1e-14)
  expect_equal(as.data.frame(gr)$csr_mean, out$mean, tolerance = 1e-12)
  expect_equal(as.data.frame(gr)$csr_var, out$var, tolerance = 1e-12)
})

test_that("recovers the uncorrected moments when nothing is censored", {
  set.seed(21)
  N <- 20L
  n <- 6L
  d <- data.frame(x = stats::runif(N), y = stats::runif(N))
  d$m <- factor(c(rep("A", n), rep("B", N - n)))
  pp <- spatstat.geom::ppp(d$x, d$y,
                           window = spatstat.geom::owin(c(-10, 10), c(-10, 10)),
                           marks = d$m)
  radii <- seq(0, 0.8, by = 0.1)
  raw <- as.data.frame(exact_gest(pp, radii = radii, marks_i = "A",
                                  correction = "none"))
  rs <- exact_gest(pp, radii = radii, marks_i = "A", correction = "rs")
  expect_equal(rs$ppos, rep(1, length(radii)))
  expect_equal(as.data.frame(rs)$csr_mean, raw$csr_mean, tolerance = 1e-12)
  expect_equal(as.data.frame(rs)$csr_var, raw$csr_var, tolerance = 1e-12)
})

test_that("reduced-sample moments are NA beyond the last censored point", {
  set.seed(31)
  N <- 8L
  n <- 3L
  d <- data.frame(x = stats::runif(N), y = stats::runif(N))
  d$m <- factor(c(rep("A", n), rep("B", N - n)))
  pp <- spatstat.geom::ppp(d$x, d$y,
                           window = spatstat.geom::convexhull.xy(d$x, d$y),
                           marks = d$m)
  bd <- spatstat.geom::bdist.points(pp)
  radii <- c(0, 0.05, max(bd) + 0.1)
  res <- exact_gest(pp, radii = radii, marks_i = "A", correction = "rs")
  expect_equal(res$ppos[3L], 0)
  expect_true(is.na(as.data.frame(res)$csr_mean[3L]))
  expect_true(is.na(as.data.frame(res)$csr_var[3L]))
  expect_true(is.na(as.data.frame(res)$obs[3L]))
})
