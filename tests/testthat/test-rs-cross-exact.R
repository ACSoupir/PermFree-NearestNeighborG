enum_rs_cross <- function(x, y, bd, radii, n_i, n_j) {
  N <- length(x)
  D <- as.matrix(dist(cbind(x, y)))
  vals <- list()
  for (S in utils::combn(N, n_i, simplify = FALSE)) {
    rest <- setdiff(seq_len(N), S)
    Js <- if (length(rest) == n_j) list(rest) else utils::combn(rest, n_j, simplify = FALSE)
    for (Sj in Js) {
      nn <- apply(D[S, Sj, drop = FALSE], 1, min)
      vals[[length(vals) + 1]] <- vapply(radii, function(r) {
        Y <- sum(bd[S] > r)
        if (Y == 0) NA_real_ else sum(bd[S] > r & nn <= r) / Y
      }, numeric(1))
    }
  }
  est <- do.call(rbind, vals)
  list(mean = colMeans(est, na.rm = TRUE), ppos = colMeans(!is.na(est)))
}

test_that('exact bivariate rs mean matches exhaustive enumeration', {
  expect_under({
    set.seed(11)
    radii <- c(0, 0.05, 0.1, 0.2, 0.3, 0.45)
    for (t in 1:5) {
      N <- sample(8:11, 1); n_i <- sample(2:3, 1); n_j <- sample(1:3, 1)
      x <- runif(N); y <- runif(N); bd <- pmin(x, 1 - x, y, 1 - y)
      e <- enum_rs_cross(x, y, bd, radii, n_i, n_j)
      a <- rs_cross_exact_mean_cpp(x, y, bd, radii, n_i, n_j)
      expect_equal(a$ppos, e$ppos, tolerance = 1e-12)
      expect_identical(is.finite(a$mean), is.finite(e$mean))
      ok <- is.finite(e$mean)
      expect_equal(a$mean[ok], e$mean[ok], tolerance = 1e-12)
    }
  }, secs = 60)
})

test_that('exact_gcross rs reports the exact mean and ppos', {
  expect_under({
    set.seed(5)
    N <- 11
    d <- data.frame(x = runif(N), y = runif(N),
                    m = factor(c(rep('A', 3), rep('B', 3), rep('C', 5))))
    pp <- spatstat.geom::ppp(d$x, d$y, window = spatstat.geom::owin(c(0, 1), c(0, 1)),
                             marks = d$m)
    radii <- c(0, 0.1, 0.2, 0.3)
    res <- exact_gcross(pp, radii = radii, marks_i = 'A', marks_j = 'B', correction = 'rs')
    df <- as.data.frame(res)
    bd <- spatstat.geom::bdist.points(pp)
    e <- enum_rs_cross(pp$x, pp$y, bd, df$r, 3, 3)
    ok <- is.finite(e$mean)
    expect_equal(df$csr_mean[ok], e$mean[ok], tolerance = 1e-12)
    expect_equal(res$ppos, e$ppos, tolerance = 1e-12)
    expect_false(res$exact)
  }, secs = 60)
})

test_that('exact bivariate rs mean is fast at realistic size', {
  skip_on_cran()
  set.seed(2)
  N <- 2000; x <- runif(N, 0, 1000); y <- runif(N, 0, 1000)
  bd <- pmin(x, 1000 - x, y, 1000 - y)
  expect_under(rs_cross_exact_mean_cpp(x, y, bd, 0:150, 400, 300), secs = 30)
})
