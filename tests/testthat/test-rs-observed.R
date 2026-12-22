# Observed and permutation reduced-sample curves are evaluated continuously

test_that("rs_observed routines match the continuous definition on random subsets", {
  set.seed(42)
  N <- 30L; n <- 8L
  d <- data.frame(x = stats::runif(N), y = stats::runif(N))
  d$m <- factor(c(rep("A", n), rep("B", N - n)))
  pp <- spatstat.geom::ppp(d$x, d$y,
                           window = spatstat.geom::owin(c(0, 1), c(0, 1)),
                           marks = d$m)
  bd <- spatstat.geom::bdist.points(pp)
  radii <- seq(0, 0.5, by = 0.05)
  D <- as.matrix(stats::dist(cbind(d$x, d$y)))

  for (rep in 1:5) {
    S <- sample.int(N, n)
    DS <- D[S, S, drop = FALSE]
    diag(DS) <- Inf
    nnd <- apply(DS, 1, min)
    manual <- vapply(radii, function(r) {
      den <- sum(bd[S] > r)
      if (den == 0) NA_real_ else sum(nnd <= r & bd[S] > r) / den
    }, numeric(1))
    expect_equal(permfreeG:::rs_observed_uni_cpp(pp$x, pp$y, bd, radii, S),
                 manual, tolerance = 1e-12)
  }

  for (rep in 1:5) {
    Si <- sample.int(N, 6L)
    Sj <- sample(setdiff(seq_len(N), Si), 7L)
    nnd <- apply(D[Si, Sj, drop = FALSE], 1, min)
    manual <- vapply(radii, function(r) {
      den <- sum(bd[Si] > r)
      if (den == 0) NA_real_ else sum(nnd <= r & bd[Si] > r) / den
    }, numeric(1))
    expect_equal(
      permfreeG:::rs_observed_cross_cpp(pp$x, pp$y, bd, radii, Si, Sj),
      manual, tolerance = 1e-12)
  }
})

test_that("observed rs curve is the continuous statistic, not the binned column", {
  set.seed(2)
  N <- 80L; n <- 6L
  d <- data.frame(x = stats::runif(N), y = stats::runif(N))
  d$m <- factor(c(rep("A", n), rep("B", N - n)))
  pp <- spatstat.geom::ppp(d$x, d$y,
                           window = spatstat.geom::owin(c(0, 1), c(0, 1)),
                           marks = d$m)
  radii <- seq(0, 0.4, by = 0.1)
  S <- which(d$m == "A")
  bd <- spatstat.geom::bdist.points(pp)
  D <- as.matrix(stats::dist(cbind(d$x, d$y)))
  diag(D) <- Inf
  nnd <- apply(D[S, S, drop = FALSE], 1, min)
  manual <- vapply(radii, function(r) {
    den <- sum(bd[S] > r)
    if (den == 0) NA_real_ else sum(nnd <= r & bd[S] > r) / den
  }, numeric(1))
  res <- as.data.frame(exact_gest(pp, radii = radii, marks_i = "A",
                                  correction = "rs"))
  expect_equal(res$obs, manual, tolerance = 1e-12)
  # spatstat's rs column is built from histogram bins; on this coarse grid it
  # is a different number, while the package reports the statistic whose exact
  # conditional moments are in csr_mean/csr_var.
  binned <- as.numeric(spatstat.explore::Gest(pp[S], r = radii,
                                              correction = "rs")[["rs"]])
  expect_false(isTRUE(all.equal(res$obs, binned, tolerance = 1e-8)))
})

test_that("observed rs equals the degenerate null when all points are selected", {
  set.seed(7)
  N <- 25L
  d <- data.frame(x = stats::runif(N), y = stats::runif(N))
  pp <- spatstat.geom::ppp(d$x, d$y,
                           window = spatstat.geom::owin(c(0, 1), c(0, 1)))
  radii <- seq(0, 0.4, by = 0.05)
  obj <- exact_gest(pp, radii = radii, correction = "rs")
  df <- as.data.frame(obj)
  ok <- is.finite(df$obs)
  expect_true(any(ok))
  expect_equal(df$csr_mean[ok], df$obs[ok], tolerance = 1e-12)
  expect_equal(df$csr_var[ok], rep(0, sum(ok)), tolerance = 1e-12)
  expect_equal(obj$ppos[ok], rep(1, sum(ok)), tolerance = 1e-12)
})

test_that("permutation rs uses the continuous definition and matches exact moments", {
  skip_on_cran()
  set.seed(2)
  N <- 80L; n <- 6L
  d <- data.frame(x = stats::runif(N), y = stats::runif(N))
  d$m <- factor(c(rep("A", n), rep("B", N - n)))
  pp <- spatstat.geom::ppp(d$x, d$y,
                           window = spatstat.geom::owin(c(0, 1), c(0, 1)),
                           marks = d$m)
  radii <- seq(0, 0.4, by = 0.1)
  obj <- exact_gest(pp, radii = radii, marks_i = "A", correction = "rs")
  df <- as.data.frame(obj)
  set.seed(10)
  pm <- permute_gest(pp, radii = radii, marks_i = "A", correction = "rs",
                     nsim = 500L)
  expect_equal(pm$r, radii)
  expect_true(all(c("mean", "var", "r", "nsim", "correction", "ppos")
                    %in% names(pm)))
  expect_equal(pm$ppos, obj$ppos, tolerance = 0.08)
  ok <- obj$ppos > 0.9 & is.finite(pm$mean)
  expect_true(any(ok))
  se <- sqrt(df$csr_var[ok] / (500 * pm$ppos[ok]))
  expect_true(all(abs(pm$mean[ok] - df$csr_mean[ok]) <= 5 * se))
  expect_equal(pm$var[ok], df$csr_var[ok], tolerance = 0.15)
})

test_that("observed cross rs curve is the continuous statistic", {
  set.seed(3)
  N <- 60L; ni <- 8L; nj <- 10L
  d <- data.frame(x = stats::runif(N), y = stats::runif(N),
                  m = factor(c(rep("A", ni), rep("B", nj),
                               rep("C", N - ni - nj))))
  pp <- spatstat.geom::ppp(d$x, d$y,
                           window = spatstat.geom::owin(c(0, 1), c(0, 1)),
                           marks = d$m)
  radii <- seq(0, 0.4, by = 0.1)
  Si <- which(d$m == "A")
  Sj <- which(d$m == "B")
  bd <- spatstat.geom::bdist.points(pp)
  D <- as.matrix(stats::dist(cbind(d$x, d$y)))
  nnd <- apply(D[Si, Sj, drop = FALSE], 1, min)
  manual <- vapply(radii, function(r) {
    den <- sum(bd[Si] > r)
    if (den == 0) NA_real_ else sum(nnd <= r & bd[Si] > r) / den
  }, numeric(1))
  res <- as.data.frame(exact_gcross(pp, radii = radii, marks_i = "A",
                                    marks_j = "B", correction = "rs"))
  expect_equal(res$obs, manual, tolerance = 1e-12)
  binned <- as.numeric(spatstat.explore::Gcross(pp, i = "A", j = "B",
                                                r = radii,
                                                correction = "rs")[["rs"]])
  expect_false(isTRUE(all.equal(res$obs, binned, tolerance = 1e-8)))
})

test_that("permutation cross rs matches exhaustive enumeration", {
  skip_on_cran()
  set.seed(11)
  N <- 10L; ni <- 3L; nj <- 3L
  d <- data.frame(x = stats::runif(N), y = stats::runif(N),
                  m = factor(c(rep("A", ni), rep("B", nj),
                               rep("C", N - ni - nj))))
  pp <- spatstat.geom::ppp(d$x, d$y,
                           window = spatstat.geom::owin(c(0, 1), c(0, 1)),
                           marks = d$m)
  radii <- c(0, 0.15, 0.25)
  bd <- spatstat.geom::bdist.points(pp)
  D <- as.matrix(stats::dist(cbind(d$x, d$y)))
  ci <- utils::combn(N, ni)
  n_comb <- choose(N, ni) * choose(N - ni, nj)
  est <- matrix(NA_real_, n_comb, length(radii))
  row <- 0L
  for (cc in seq_len(ncol(ci))) {
    Si <- ci[, cc]
    rem <- setdiff(seq_len(N), Si)
    cj <- utils::combn(rem, nj)
    for (c2 in seq_len(ncol(cj))) {
      Sj <- cj[, c2]
      nnd <- apply(D[Si, Sj, drop = FALSE], 1, min)
      row <- row + 1L
      est[row, ] <- vapply(radii, function(r) {
        den <- sum(bd[Si] > r)
        if (den == 0) NA_real_ else sum(nnd <= r & bd[Si] > r) / den
      }, numeric(1))
    }
  }
  ppos_enum <- colMeans(is.finite(est))
  enum_mean <- colMeans(est, na.rm = TRUE)
  enum_var <- apply(est, 2L, function(z) {
    z <- z[is.finite(z)]
    mean((z - mean(z))^2)
  })
  set.seed(12)
  pg <- permute_gcross(pp, radii = radii, marks_i = "A", marks_j = "B",
                       correction = "rs", nsim = 1000L)
  expect_equal(pg$r, radii)
  expect_true(all(c("mean", "var", "ppos") %in% names(pg)))
  expect_equal(pg$ppos, ppos_enum, tolerance = 0.08)
  ok <- ppos_enum > 0
  n_def <- pmax(1000 * pg$ppos[ok], 1)
  se <- sqrt(enum_var[ok] / n_def)
  expect_true(all(abs(pg$mean[ok] - enum_mean[ok]) <= 5 * pmax(se, 1e-3)))
  expect_true(all(abs(pg$var[ok] - enum_var[ok]) <=
                    pmax(10 * enum_var[ok] / sqrt(n_def), 0.02)))
})
