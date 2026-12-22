# Permutation reference ------------------------------------------------------

#' Column name holding the observed curve for a correction
#'
#' @param correction One of "none", "rs", "han", "km".
#' @return Character scalar.
#' @keywords internal
.obs_col_name <- function(correction) {
  switch(correction, none = "raw", rs = "rs", han = "han", km = "km")
}

#' Summarise permutation replicates
#'
#' @param M Matrix of replicate curves (one row per permutation).
#' @param conditional Logical; when \code{TRUE}, moments are taken over the
#'   defined (finite) replicates only and the fraction defined is returned.
#' @return A list with \code{mean}, \code{var} and, when \code{conditional},
#'   \code{ppos}.
#' @keywords internal
.summarise_sims <- function(M, conditional = FALSE) {
  if (!conditional) {
    return(list(mean = colMeans(M), var = apply(M, 2L, stats::var)))
  }
  defined <- is.finite(M)
  M[!defined] <- NA_real_
  mn <- colMeans(M, na.rm = TRUE)
  mn[is.nan(mn)] <- NA_real_
  vr <- apply(M, 2L, function(z) {
    z <- z[is.finite(z)]
    if (length(z) < 2L) NA_real_ else stats::var(z)
  })
  list(mean = as.numeric(mn), var = as.numeric(vr),
       ppos = as.numeric(colMeans(defined)))
}

#' Permutation null for the univariate G function
#'
#' Exact-by-simulation reference: repeatedly draw a random subset of size
#' \code{n} from all locations and recompute the observed statistic.  For
#' \code{correction = "rs"} the continuous reduced-sample statistic is used
#' (boundary distance \eqn{b_p > r}, neighbour distance \eqn{\le r}) at every
#' radius, matching the definition used by [exact_gest()].  A replicate is
#' undefined at a radius where no selected point survives the border correction
#' (\eqn{Y(r) = 0}); the returned moments are conditional on \eqn{Y > 0}, over
#' the defined replicates, and \code{ppos} is the fraction of replicates that
#' were defined.
#'
#' @inheritParams exact_gest
#' @param nsim Number of permutations.
#' @return A list with \code{mean}, \code{var}, \code{r}, \code{nsim} and
#'   \code{correction}; for \code{correction = "rs"} it also contains
#'   \code{ppos}, the fraction of replicates with a positive denominator.
#' @seealso [exact_gest()]
#' @export
permute_gest <- function(data, radii = NULL, mark_col = NULL, marks_i = NULL,
                         correction = c("none", "rs", "han", "km"),
                         nsim = 999L, n_cores = 1L) {
  correction <- match.arg(correction)
  if (is.null(radii)) {
    stop("'radii' is required for permutation runs so that every replicate ",
         "uses the same radius grid.", call. = FALSE)
  }
  radii <- .check_radii(radii)
  pp <- .prepare_ppp(data, mark_col = mark_col)
  if (is.null(marks_i)) {
    pp_sub <- pp
  } else {
    pp_sub <- .subset_mark(pp, marks_i)
  }
  N <- spatstat.geom::npoints(pp)
  n_obs <- spatstat.geom::npoints(pp_sub)

  if (identical(correction, "rs")) {
    bd <- spatstat.geom::bdist.points(pp)
    xi <- as.numeric(pp$x)
    yi <- as.numeric(pp$y)
    rr <- radii
    sims <- .lapply_cores(seq_len(as.integer(nsim)), function(b) {
      S <- sample.int(N, n_obs)
      rs_observed_uni_cpp(xi, yi, bd, rr, as.integer(S))
    }, n_cores = n_cores)
    M <- do.call(rbind, sims)
    out <- .summarise_sims(M, conditional = TRUE)
    return(list(mean = out$mean, var = out$var, ppos = out$ppos,
                r = as.numeric(rr), nsim = as.integer(nsim),
                correction = correction))
  }

  obs <- .gest_fv(pp_sub, radii = radii, correction = correction)
  rr <- as.numeric(obs$r)
  col <- .obs_col_name(correction)

  sims <- .lapply_cores(seq_len(as.integer(nsim)), function(b) {
    S <- sample.int(N, n_obs)
    g <- .gest_fv(pp[S], radii = radii, correction = correction)
    as.numeric(g[[col]])
  }, n_cores = n_cores)

  M <- do.call(rbind, sims)
  list(mean = colMeans(M), var = apply(M, 2L, stats::var),
       r = rr, nsim = as.integer(nsim), correction = correction)
}

#' Permutation null for bivariate cross G
#'
#' Exact-by-simulation reference: permute the mark labels among all locations,
#' keeping the type counts fixed, and recompute \eqn{G_{ij}}.  For
#' \code{correction = "rs"} the continuous cross reduced-sample statistic is
#' used at every radius (a type-i point contributes when its boundary distance
#' exceeds \eqn{r} and its cross nearest-neighbour distance is at most
#' \eqn{r}), matching [exact_gcross()].  The moments are conditional on the
#' denominator being positive, and \code{ppos} reports the fraction of
#' replicates where it is.
#'
#' @inheritParams exact_gcross
#' @param nsim Number of permutations.
#' @return A list with \code{mean}, \code{var}, \code{r}, \code{nsim} and
#'   \code{correction}; for \code{correction = "rs"} it also contains
#'   \code{ppos}, the fraction of replicates with a positive denominator.
#' @seealso [exact_gcross()]
#' @export
permute_gcross <- function(data, radii = NULL, mark_col = NULL,
                           marks_i, marks_j,
                           correction = c("none", "rs", "han", "km"),
                           nsim = 999L, n_cores = 1L) {
  correction <- match.arg(correction)
  if (is.null(radii)) {
    stop("'radii' is required for permutation runs so that every replicate ",
         "uses the same radius grid.", call. = FALSE)
  }
  radii <- .check_radii(radii)
  if (missing(marks_i) || missing(marks_j)) {
    stop("Both 'marks_i' and 'marks_j' are required.", call. = FALSE)
  }
  pp <- .prepare_ppp(data, mark_col = mark_col)

  if (identical(as.character(marks_i), as.character(marks_j))) {
    return(permute_gest(data = pp, radii = radii, marks_i = marks_i,
                        correction = correction, nsim = nsim,
                        n_cores = n_cores))
  }

  pp_i <- .subset_mark(pp, marks_i)
  n_i <- spatstat.geom::npoints(pp_i)
  pp_j <- .subset_mark(pp, marks_j)
  n_j <- spatstat.geom::npoints(pp_j)
  N <- spatstat.geom::npoints(pp)
  if (n_i + n_j > N) {
    stop("Disjoint label permutation requires n_i + n_j <= N.", call. = FALSE)
  }

  if (identical(correction, "rs")) {
    bd <- spatstat.geom::bdist.points(pp)
    xi <- as.numeric(pp$x)
    yi <- as.numeric(pp$y)
    rr <- radii
    sims <- .lapply_cores(seq_len(as.integer(nsim)), function(b) {
      Si <- sample.int(N, n_i)
      rem <- setdiff(seq_len(N), Si)
      Sj <- sample(rem, n_j)
      rs_observed_cross_cpp(xi, yi, bd, rr, as.integer(Si), as.integer(Sj))
    }, n_cores = n_cores)
    M <- do.call(rbind, sims)
    out <- .summarise_sims(M, conditional = TRUE)
    return(list(mean = out$mean, var = out$var, ppos = out$ppos,
                r = as.numeric(rr), nsim = as.integer(nsim),
                correction = correction))
  }

  obs <- .gcross_fv(pp, marks_i, marks_j, radii = radii,
                    correction = correction)
  rr <- as.numeric(obs$r)
  col <- .obs_col_name(correction)
  W <- spatstat.geom::Window(pp)

  sims <- .lapply_cores(seq_len(as.integer(nsim)), function(b) {
    Si <- sample.int(N, n_i)
    rem <- setdiff(seq_len(N), Si)
    Sj <- sample(rem, n_j)
    mk <- rep("..other", N)
    mk[Si] <- "i"
    mk[Sj] <- "j"
    pp2 <- spatstat.geom::ppp(x = pp$x, y = pp$y, window = W,
                              marks = factor(mk))
    g <- spatstat.explore::Gcross(pp2, i = "i", j = "j", r = radii,
                                  correction = correction)
    as.numeric(g[[col]])
  }, n_cores = n_cores)

  M <- do.call(rbind, sims)
  list(mean = colMeans(M), var = apply(M, 2L, stats::var),
       r = rr, nsim = as.integer(nsim), correction = correction)
}
