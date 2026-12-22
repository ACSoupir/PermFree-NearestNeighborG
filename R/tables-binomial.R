# Binomial / avoidance-table helpers ---------------------------------------
#
# The exact moments only ever need the ratio
#
#   T_{B,s}(k) = choose(B - k, s) / choose(B, s),   k = 0, ..., B
#
# which is the probability that a uniformly chosen s-subset of a set of size B
# avoids k designated elements.  It is built from the exact multiplicative
# recurrence T(0) = 1, T(k + 1) = T(k) (B - k - s) / (B - k) instead of
# exp(lchoose(B - k, s) - lchoose(B, s)): the recurrence has no large
# log-factorial terms (for N in the thousands lgamma-based tables carry about
# 1e-11 relative error, which the moment calculation then amplifies).

#' Log binomial coefficient in log space
#'
#' \code{log_comb(n, k) = lgamma(n + 1) - lgamma(k + 1) -
#' lgamma(n - k + 1)}. Used to avoid overflow for large \code{n}.
#'
#' @param n,k Numeric vectors (recycled).
#' @return Numeric vector of log-binomial coefficients.
#' @keywords internal
log_comb <- function(n, k) {
  lgamma(n + 1) - (lgamma(k + 1) + lgamma(n - k + 1))
}

#' Avoidance table
#'
#' \code{avoid_table(B, s)[k + 1] = choose(B - k, s) / choose(B, s)}, with
#' value zero whenever \code{B - k < s}.
#'
#' @param B,s Non-negative integers.
#' @return Numeric vector of length \code{B + 1}.
#' @keywords internal
avoid_table <- function(B, s) {
  B <- as.integer(B)
  s <- as.integer(s)
  stopifnot(length(B) == 1L, length(s) == 1L, B >= 0L)
  out <- numeric(B + 1L)
  if (s < 0L || B < s) return(out)   # all-zero table, as before
  out[1L] <- 1.0
  if (B >= 1L) {
    for (k in seq_len(B)) {
      # T[k] (1-based: out[k + 1]) from T[k - 1] (out[k])
      if (B - (k - 1L) < s) break
      out[k + 1L] <- out[k] * (B - (k - 1L) - s) / (B - (k - 1L))
    }
  }
  out
}
