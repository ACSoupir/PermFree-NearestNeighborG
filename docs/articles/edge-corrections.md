# Supplement: edge corrections for the permutation-free G function

This vignette supplements the two derivation vignettes. It defines each
edge correction supported by the package, states exactly which part of
its null distribution is available in closed form, and says plainly
where an approximation enters. The notation follows “Derivation:
univariate Gest”.

## 1. Why a correction is needed

A point p near the boundary of the observation window has no neighbours
outside it. Its observed nearest-neighbour distance is therefore biased
upward, and the raw empirical G curve underestimates the true one. All
corrections below trade a small amount of information for reduced bias;
they are different estimators, not different null models. Crucially,
under the mark-permutation null *the locations do not move*, so every
correction’s null distribution is still induced purely by the random
choice of S.

Let

b_p = d(p, W^c)

denote the distance from location p to the boundary of the window W, and
let u_p(r) = \mathbf{1}\\b_p \> r\\ mark the points that are still “at
risk” at radius r.

## 2. Correction none (raw)

The raw estimator is exactly the statistic of Theorem 1,

\hat{G}\_{\mathrm{none}}(r) = G_S(r) = \frac{1}{n}\sum\_{p\in S} X_p,

so its null mean and variance are given exactly by Theorems 1 and 2.
Together with the univariate reduced-sample moments of section 3, this
is a fully exact combination in the package: mean **and** variance, for
both G and G\_{ij}, with no approximation of any kind.

## 3. Correction rs (reduced sample / border)

Only points farther than r from the boundary contribute:

\hat{G}\_{\mathrm{rs}}(r) = \frac{Z(r)}{Y(r)}, \qquad Y(r) =
\sum\_{p=1}^{N} u_p(r)\\\mathbf{1}\\p \in S\\, \qquad Z(r) =
\sum\_{p=1}^{N} u_p(r)\\ X_p ,

where X_p = \mathbf{1}\\\mathrm{nnd}\_p \le r\\ is evaluated on the
selected subset S and u_p(r) = \mathbf{1}\\b_p \> r\\. Write U_r = \\p :
u_p(r) = 1\\, s_u = \|U_r\|, C = N - s_u, and let A_p = \\q \ne p :
\\x_p - x_q\\ \le r\\ be the neighbour set of p. For p \in U_r put

a_p = \|A_p \cap (U_r \setminus \\p\\)\|, \qquad c_p = \|A_p \cap
U_r^{c}\| ,

the number of neighbours of p that survive the border correction and the
number that are censored. Define the avoidance table

T\_{B,s}(k) = \frac{\binom{B-k}{s}}{\binom{B}{s}} = \mathbb{P}(\text{a
uniform } s\text{-subset of } B \text{ points avoids } k \text{
designated points}),

with T\_{B,s}(k) = 0 when k \> B - s.

**Exact distribution of Y.** S is a uniform n-subset of the N locations,
so Y is hypergeometric:

P_k = \mathbb{P}(Y = k) =
\frac{\binom{s_u}{k}\binom{C}{n-k}}{\binom{N}{n}}, \qquad k = k\_{\min},
\dots, k\_{\max},

and P\_{\mathrm{pos}} = \mathbb{P}(Y \> 0) = \sum\_{k \ge 1} P_k. The
observed statistic is undefined when Y = 0, so the moments below are
conditional on Y \> 0.

**Conditioning on Y = k.** Given Y = k, the k selected points of U_r
form a uniform k-subset T of U_r, and the remaining n-k selected
locations form a uniform (n-k)-subset V of U_r^{c}, independent of T.
For p \in U_r, conditional on p \in T, the event that p has no selected
neighbour is the intersection of two independent avoidance events: the
other k-1 points of T avoid the a_p surviving neighbours of p, and V
avoids the c_p censored neighbours. Hence

V_p(k) = T\_{s_u-1,\\k-1}(a_p)\\ T\_{C,\\n-k}(c_p), \qquad D(k) =
\mathbb{E}\[Z \mid Y = k\] = \frac{k}{s_u}\sum\_{p \in U_r} \bigl(1 -
V_p(k)\bigr).

**Pair term.** For two retained points p, q \in U_r the probability that
both are selected is \rho(k) = k(k-1)/\[s_u(s_u-1)\]. If \\x_p - x_q\\
\le r then both are automatically hits, contributing the base count
s_u(s_u-1) of ordered pairs. For the remaining (non-neighbour) ordered
pairs, at least one of p, q must be isolated, so with X\_{pq} = \|(A_p
\cup A_q) \cap (U_r \setminus \\p,q\\)\| and Y\_{pq} = \|(A_p \cup A_q)
\cap U_r^{c}\|,

B(k) = s_u(s_u-1) - 2 A(k) + 2 W(k),

where

A(k) = \sum\_{p \in U_r} (s_u - 1 - a_p)\\ T\_{s_u-2,\\k-2}(a_p)\\
T\_{C,\\n-k}(c_p), \qquad W(k) = \sum\_{\substack{p\<q \in U_r \\
\\x_p-x_q\\ \> r}} T\_{s_u-2,\\k-2}(X\_{pq})\\ T\_{C,\\n-k}(Y\_{pq}),

and therefore \mathbb{E}\[Z^2 \mid Y = k\] = D(k) + \rho(k)\\B(k).

**Exact conditional mean and variance.** With S_1 = \sum\_{k \ge 1} P_k
D(k)/k and S\_{2a} = \sum\_{k \ge 1} P_k D(k)/k^2,

S_2 = S\_{2a} + (P\_{\mathrm{pos}} - E_1) - \frac{2
S\_{2b}}{s_u(s_u-1)} + \frac{2 W\_{\mathrm{tot}}}{s_u(s_u-1)},

where E_1 = \sum\_{k \ge 1} P_k/k and S\_{2b}, W\_{\mathrm{tot}} are the
same sums with A(k) and W(k) weighted by P_k (k-1)/k. The reported
moments are

\mathbb{E}\bigl\[\hat{G}\_{\mathrm{rs}} \mid Y \> 0\bigr\] =
\frac{S_1}{P\_{\mathrm{pos}}}, \qquad
\mathbb{E}\bigl\[\hat{G}\_{\mathrm{rs}}^2 \mid Y \> 0\bigr\] =
\frac{S_2}{P\_{\mathrm{pos}}}, \qquad
\mathrm{Var}\bigl(\hat{G}\_{\mathrm{rs}} \mid Y \> 0\bigr) =
\frac{S_2}{P\_{\mathrm{pos}}} -
\left(\frac{S_1}{P\_{\mathrm{pos}}}\right)^2 .

All quantities are finite sums of binomial coefficients: the mean and
variance are exact, with only floating-point rounding in the
implementation. The engine evaluates them with one bucketed pair pass,
an incremental bit-set sweep over radii, histograms of the sufficient
statistics, and double-double accumulation. The returned object also
stores `ppos` = P\_{\mathrm{pos}}; radii with P\_{\mathrm{pos}} = 0 have
no defined statistic and are returned as `NA`.

A complete proof of the formulas above, including the conditional
decomposition, the pair inclusion-exclusion kernel and the reduction to
the uncorrected curve, is in the companion vignette “Derivation: exact
conditional moments of the reduced-sample G function”.

**What the package computes.** Both the observed curve and the
permutation reference are evaluated from the definition above at the
requested radii, with the boundary condition b_p \> r checked pointwise
and no histogram binning. The `rs` column returned by
[`spatstat.explore::Gest()`](https://rdrr.io/pkg/spatstat.explore/man/Gest.html)
is a binned version of the same estimator and can differ from this
definition on coarse radius grids; the package therefore computes the
reduced-sample curves itself, so that the observed value, the
permutation reference and the exact conditional moments all refer to the
same statistic.

**Bivariate Gcross.** The cross reduced-sample statistic uses type-i
points in U_r as the denominator and type-j neighbours, so the pair
structure is different. Its null mean E\[Z/Y \mid Y \> 0\] is exact
(Theorem 7 of the vignette “Derivation: exact mean of the bivariate
reduced-sample cross G”) and costs about as much as the uncorrected
mean; the variance is still the delta-method approximation built from
exact moments of (Z, Y). The exact mean replaces the earlier ratio of
expectations E\[Z\]/E\[Y\], which is biased by O(1/n_i).

## 4. Correction han (Hanisch)

The Hanisch estimator re-weights each event by the area still available
at its radius. With bin edges 0 = r_0 \< r_1 \< \dots and the
eroded-window areas a(r) = \|W \ominus r\| (the area of the set of
window points with boundary distance greater than r),

\hat{G}\_{\mathrm{han}}(r_k) = \frac{\sum\_{j\le k} h_j / a(r_j)}
{\max_k \sum\_{j\le k} h_j/a(r_j)},

where h_j counts the uncensored events whose observed distance o_p =
\min(\mathrm{nnd}\_p, b_p) falls in bin j. Equivalently, h_j counts
marked points with \mathrm{nnd}\_p \in (r\_{j-1}, r_j\] and
\mathrm{nnd}\_p \le b_p.

Under the null, conditional on p \in S, at least one selected neighbour
within distance t has probability

F_p(t) = 1 - T\_{N-1,n-1}\big(m_p(t)\big), \qquad m_p(t) = \|\\q \neq p
: \\x_p-x_q\\ \le t\\\|,

so the *exact* expected bin counts are

\mathbb{E}\[h_j\] = \frac{n}{N}\sum\_{p=1}^{N} \Big\[
F_p\\\left(\min(r_j, b_p)\right) - F_p\\\left(\min(r\_{j-1}, b_p)\right)
\Big\].

The package computes these expectations exactly and then forms the
corrected curve by plug-in, replacing each h_j with \mathbb{E}\[h_j\].
The expected bin counts are exact; the curve assembled from them is a
mean-field approximation, because \mathbb{E}\[f(H)\] \neq f(\mathbb{E}H)
for the nonlinear normalisation. No closed-form variance is available,
so csr_var is NA; use the permutation fallback if a null band for han is
needed.

## 5. Correction km (Kaplan-Meier)

The Kaplan-Meier correction treats a point whose nearest neighbour lies
beyond the boundary as right-censored at b_p. The observed variable is
again o_p = \min(\mathrm{nnd}\_p, b_p) with event indicator \delta_p =
\mathbf{1}\\\mathrm{nnd}\_p \le b_p\\, and the product-limit estimate of
the survival function is converted to a distribution function:

\hat{G}\_{\mathrm{km}}(r_k) = 1 - \prod\_{j\le k} \left(1 -
\frac{\mathrm{nco}\_j}{d_j}\right),

where \mathrm{nco}\_j is the number of uncensored events in bin j (so
\mathbb{E}\[\mathrm{nco}\_j\] = \mathbb{E}\[h_j\] above) and d_j is the
number at risk just before bin j.

The expected histogram of o_p is exact as well:

\mathbb{E}\[\mathrm{obs}\_j\] = \frac{n}{N}\sum\_{p=1}^{N} \Big\[
F_p(\min(r_j,b_p)) - F_p(\min(r\_{j-1},b_p)) + \mathbf{1}\\r\_{j-1} \<
b_p \le r_j\\\big(1 - F_p(b_p)\big) \Big\].

The last term is the censoring mass: when the boundary distance itself
falls in bin j, then o_p = b_p exactly and no event can occur beyond it.
Setting

d_k = \sum\_{j \ge k} \mathbb{E}\[\mathrm{obs}\_j\], \qquad s_k = 1 -
\frac{\mathbb{E}\[\mathrm{nco}\_k\]}{d_k},

the reported mean-field curve is 1 - \prod\_{j\le k} s_j. As with han
the bin expectations are exact and the product-limit assembly is a
plug-in, so no closed-form variance is reported.

## 6. What is exact

| correction | null mean | null variance | status |
|----|----|----|----|
| none | exact (Theorem 1 / Theorem 3) | exact (Theorem 2 / Theorem 4) | fully exact |
| rs, univariate Gest | exact conditional on Y \> 0 (Theorem 5) | exact conditional on Y \> 0 (Theorem 6) | fully exact (conditional); P(Y\>0) reported |
| rs, bivariate Gcross | exact conditional on Y \> 0 (Theorem 7) | delta method from exact moments | exact mean, approximate variance; P(Y\>0) reported |
| han | plug-in of exact bin expectations | not available | mean-field; permutation for variance |
| km | plug-in of exact bin expectations | not available | mean-field; permutation for variance |

The package records this in the returned object: `exact` is `TRUE` for
`correction = "none"` with `method = "exact"`, and for the univariate
`correction = "rs"`; it is `FALSE` for bivariate `rs` (whose variance is
approximate), for `han`/`km`, and for `method = "approx"`.

## 7. Practical guidance

- Because the window built automatically from a data frame is the
  **convex hull** of the points, many locations sit on or near its
  boundary and b_p can be very small. Edge-corrected analyses are much
  more informative when the user supplies a meaningful window, for
  example by passing a spatstat ppp object with an explicit observation
  window.
- The reduced-sample estimator is undefined for radii larger than the
  largest b_p; those rows are returned as `NA` and `ppos` is zero there.
  For intermediate radii with 0 \< P(Y\>0) \< 1 the reported mean and
  variance are conditional on the estimator being defined, which is the
  relevant target for the observed curve.
- The Hanisch curve is undefined once the eroded window has zero area,
  and those rows are NA as well.
- If a null band is required for bivariate Gcross, han or km, use
  permute_gest with the same correction.

## 8. Numerical check: rs against exhaustive enumeration

With an explicit unit-square window, every marked subset can be
enumerated for a small pattern and the exact conditional moments
compared with the enumeration. The script below computes the conditional
sample moments over the subsets with Y \> 0, and the fraction of defined
subsets, which should equal `ppos`.

``` r

suppressPackageStartupMessages(library(permfreeG))
set.seed(3)
N <- 10; n <- 4
d <- data.frame(x = stats::runif(N), y = stats::runif(N))
d$m <- factor(c(rep("A", n), rep("B", N - n)))
pp <- spatstat.geom::ppp(d$x, d$y,
                         window = spatstat.geom::owin(c(0, 1), c(0, 1)),
                         marks = d$m)
radii <- seq(0, 0.3, by = 0.05)

D <- as.matrix(stats::dist(cbind(d$x, d$y)))
bd <- spatstat.geom::bdist.points(pp)
ci <- utils::combn(N, n)
est <- matrix(NA_real_, ncol(ci), length(radii))
for (j in seq_len(ncol(ci))) {
  S <- ci[, j]
  nnd <- apply(D[S, S], 1, function(z) min(z[z > 0]))
  for (k in seq_along(radii)) {
    den <- sum(bd[S] > radii[k])
    est[j, k] <- if (den > 0) {
      sum(nnd <= radii[k] & bd[S] > radii[k]) / den
    } else NA_real_
  }
}
ppos_enum <- colMeans(!is.na(est))
enum_mean <- colMeans(est, na.rm = TRUE)
enum_var <- apply(est, 2, function(z) {
  m <- mean(z, na.rm = TRUE)
  mean((z - m)^2, na.rm = TRUE)
})
res <- exact_gest(pp, radii = radii, marks_i = "A", correction = "rs")
ok <- ppos_enum > 0
data.frame(r = radii[ok],
           enumerated_mean = enum_mean[ok],
           exact_rs_mean   = as.data.frame(res)$csr_mean[ok],
           enumerated_var  = enum_var[ok],
           exact_rs_var    = as.data.frame(res)$csr_var[ok])
#>      r enumerated_mean exact_rs_mean enumerated_var exact_rs_var
#> 1 0.00       0.0000000     0.0000000     0.00000000   0.00000000
#> 2 0.05       0.1250000     0.1250000     0.05312500   0.05312500
#> 3 0.10       0.2416667     0.2416667     0.07582341   0.07582341
#> 4 0.15       0.1809524     0.1809524     0.07148904   0.07148904
#> 5 0.20       0.3910256     0.3910256     0.21023997   0.21023997
#> 6 0.25       0.5192308     0.5192308     0.20892505   0.20892505
#> 7 0.30       0.7142857     0.7142857     0.20408163   0.20408163
```

The agreement is at floating-point precision, because both sides
evaluate the same conditional closed form; only subsets with Y = 0 are
excluded, and the fraction excluded is exactly `1 - ppos`.

## 9. Numerical check: han and km against permutation

On a window with mild censoring, the mean-field curves are close to the
permutation average.

``` r

set.seed(99)
N <- 40; n <- 15
d2 <- data.frame(x = stats::runif(N), y = stats::runif(N))
d2$m <- factor(c(rep("A", n), rep("B", N - n)))
pp2 <- spatstat.geom::ppp(d2$x, d2$y,
                          window = spatstat.geom::owin(c(0, 1), c(0, 1)),
                          marks = d2$m)
radii <- seq(0, 0.4, by = 0.05)

out <- lapply(c("han", "km"), function(cor) {
  ex <- as.data.frame(exact_gest(pp2, radii = radii, marks_i = "A",
                                 correction = cor))
  pm <- permute_gest(pp2, radii = radii, marks_i = "A", correction = cor,
                     nsim = 200)
  data.frame(correction = cor, r = radii,
             mean_field = ex$csr_mean, permutation_mean = pm$mean)
})
out <- do.call(rbind, out)
aggregate(abs(out$mean_field - out$permutation_mean),
          by = list(correction = out$correction), FUN = max)
#>   correction          x
#> 1        han 0.01480883
#> 2         km 0.05338997
```

The mean-field approximation is adequate here (differences of a few
percent) but should not be trusted when the marked count is very small
or when most points are heavily censored; in those regimes the
permutation fallback is the right tool.
