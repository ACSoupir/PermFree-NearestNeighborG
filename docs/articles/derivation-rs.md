# Derivation: exact conditional moments of the reduced-sample G function

This vignette proves, without reference to any code, the closed-form
null mean and variance of the univariate **reduced-sample**
(border-corrected) nearest-neighbour function. The statistic is a ratio
of two random quantities, so its moments are derived *conditional on the
estimator being defined*; this is the target reported by
`exact_gest(correction = "rs")`.

The uncorrected curve is proved in the companion vignette “Derivation:
exact mean and variance of the univariate nearest-neighbour G function”.
The two derivations are genuinely different: in the uncorrected case the
denominator is the fixed mark count `n`, while here the denominator `Y`
is a random hypergeometric count, the selected points are split into two
independent uniform subsets, and the moments are finite sums over the
possible values of `Y`. Section 7 makes this relation precise.

Theorems are numbered consecutively across the derivation vignettes:
Theorems 1–2 (univariate, uncorrected), 3–4 (bivariate, uncorrected),
5–6 (univariate reduced sample, this vignette) and 7 (bivariate reduced
sample). Lemmas are numbered within each vignette.

The exact mean of the bivariate (Gcross) reduced-sample correction is
proved in the companion vignette “Derivation: exact mean of the
bivariate reduced-sample cross G”; its variance is still the
delta-method approximation of the supplement “Edge corrections”.

## 1. The null model, the border correction and the statistic

Let `X = \{x_1, \dots, x_N\} \subset \mathbb{R}^2` be the observed
spatial locations in a window `W`, held **fixed**. A mark is assigned to
exactly `n` locations, and the null hypothesis of CSR for the marks says
that the marked set

S \sim \mathrm{Uniform}\\\textstyle T \subset X : \|T\| = n\\

is a uniformly random `n`-subset of `X`. All expectations below are over
this uniform subset.

For `p \in X` let `b_p` be the distance from `x_p` to the boundary of
the window (so `b_p = 0` on the boundary). At radius `r` the
border-corrected (reduced-sample) estimator uses only points that are
farther than `r` from the boundary:

G\_{\mathrm{rs}}(r) = \frac{Z(r)}{Y(r)}, \qquad Y(r) = \sum\_{p \in X}
\mathbf{1}\\p \in S\\\\\mathbf{1}\\b_p \> r\\, \qquad Z(r) = \sum\_{p
\in S} \mathbf{1}\\b_p \> r\\\\ \mathbf{1}\\\left\\ \min\_{q \in S
\setminus \\p\\} \\x_p - x_q\\ \le r \right\\.

Write

U_r = \\ p \in X : b_p \> r \\, \qquad s_u = \|U_r\|, \qquad C = N - s_u
.

The denominator `Y(r)` is the number of selected points that survive the
border correction; the numerator `Z(r)` counts how many of them have a
selected neighbour within distance `r`. The ratio is undefined when
`Y(r) = 0`, so the reported null moments are **conditional on `Y > 0`**.
Equivalently, with `R = Z/Y`, the package reports
`\mathbb{E}[R \mid Y > 0]` and `\mathrm{Var}(R \mid Y > 0)`.

Throughout, we use the closed convention “distance `\le r`”, matching
[`spatstat.explore::Gest()`](https://rdrr.io/pkg/spatstat.explore/man/Gest.html);
the difference from a strict inequality is a null set for continuous
locations.

**Observed and permutation curves.** The package evaluates the
definition above directly at the supplied radii for the observed pattern
and for every permutation replicate, so the observed curve, the
permutation reference and the exact null moments all refer to the same
statistic. In particular the boundary condition is checked pointwise,
`b_p > r`, with no grouping of distances into histogram bins. The `rs`
column returned by
[`spatstat.explore::Gest()`](https://rdrr.io/pkg/spatstat.explore/man/Gest.html)
is a histogram-binned version of the same estimator and can differ from
the definition here on coarse radius grids; the package therefore
computes the reduced-sample observed and permutation curves itself.

## 2. The distribution of Y and the conditional decomposition

The denominator `Y` is a hypergeometric count of how many of the `s_u`
surviving locations happen to be selected.

**Lemma 1 (law of `Y`).** For `k = 0, 1, \dots, \min(n, s_u)` with
`n - k \le C`,

P_k \\=\\ \Pr(Y = k) \\=\\
\frac{\binom{s_u}{k}\binom{C}{n-k}}{\binom{N}{n}} .

In particular `P_0 = T_{N,n}(s_u)`, and

P\_{\mathrm{pos}} \\=\\ \Pr(Y \> 0) \\=\\ \sum\_{k \ge 1} P_k .

*Proof.* The marked set `S` is a uniform `n`-subset of `X`. Choosing `S`
is the same as choosing `k` of the `s_u` surviving locations and `n-k`
of the `C` censored locations; the number of such pairs is
`\binom{s_u}{k}\binom{C}{n-k}`, and all `\binom{N}{n}` subsets are
equally likely. `\square`

**Lemma 2 (conditional split).** Conditional on `Y = k \ge 1`, the two
parts

T = S \cap U_r, \qquad V = S \cap U_r^{c}

are **independent** uniform subsets: `T` is a uniform `k`-subset of
`U_r` and `V` is a uniform `(n-k)`-subset of `U_r^{c}`.

*Proof.* Fix any `T \subset U_r` with `|T| = k` and any
`V \subset U_r^{c}` with `|V| = n-k`. There is exactly one subset
`S = T \cup V` realising this pair, and it has probability
`1/\binom{N}{n}`. Hence

\Pr(T, V \mid Y = k) = \frac{1}{\binom{N}{n}} \Big/
\frac{\binom{s_u}{k}\binom{C}{n-k}}{\binom{N}{n}} =
\frac{1}{\binom{s_u}{k}}\\\frac{1}{\binom{C}{n-k}},

which factorises into the uniform laws of `T` and `V`. `\square`

Consequently, conditional on `Y = k`, expectations of functions of `T`
and `V` factor whenever the function separates. In particular, for
`p \in U_r` the remaining members of `T` after fixing `p \in T` form a
uniform `(k-1)`-subset of `U_r \setminus \{p\}`, independent of `V`.

## 3. The avoidance table

All combinatorial probabilities in the sequel are values of one
quantity. For integers `B \ge s \ge 0` and `h \ge 0` define

T\_{B,s}(h) \\=\\ \frac{\binom{B-h}{s}}{\binom{B}{s}}, \qquad
T\_{B,s}(h) := 0 \\ \text{ when } s \< 0,\\ s \> B \\ \text{ or }\\ h \>
B - s .

**Lemma 3 (avoidance).** Let `\mathcal{B}` be a set with `B` elements
and `M \subset \mathcal{B}` with `|M| = h`. A uniform `s`-subset of
`\mathcal{B}` avoids `M` with probability `T_{B,s}(h)`.

*Proof.* Choosing the subset uniformly is equivalent to choosing its
complement, a uniform `(B-s)`-subset, which must contain all `h` points
of `M`. The number of such complements is
`\binom{B-h}{B-s} = \binom{B-h}{s}` and the total is
`\binom{B}{B-s} = \binom{B}{s}`. `\square`

Two special values are used repeatedly: `T_{B,s}(0) = 1` and
`T_{B,0}(h) = 1` (the empty subset avoids everything).

## 4. The single-point term

For `p \in U_r` let

A_p = \\ q \ne p : \\x_p - x_q\\ \le r \\

be its neighbour set, and split it according to whether the neighbour
survives the border correction:

a_p = \|A_p \cap (U_r \setminus \\p\\)\|, \qquad c_p = \|A_p \cap
U_r^{c}\| .

Neither `p` nor any censored point contributes to `a_p`; the two counts
add up to the number of neighbours of `p` that are not `p` itself.

**Lemma 4 (isolation probability).** Conditional on `Y = k \ge 1` and on
`p \in T`, the probability that `p` has **no** selected neighbour is

V_p(k) \\=\\ T\_{s_u-1,\\k-1}(a_p)\\ T\_{C,\\n-k}(c_p).

*Proof.* Conditional on `p \in T`, the other `k-1` members of `T` form a
uniform `(k-1)`-subset of `U_r \setminus \{p\}` and avoid the `a_p`
surviving neighbours of `p` with probability `T_{s_u-1,k-1}(a_p)` by
Lemma 3. Independently, `V` is a uniform `(n-k)`-subset of `U_r^{c}` and
avoids the `c_p` censored neighbours with probability `T_{C,n-k}(c_p)`.
The two events are independent by Lemma 2, and together they are exactly
the event that no selected point other than `p` lies within distance
`r`. `\square`

**Lemma 5 (conditional mean of the numerator).** With
`D(k) := \mathbb{E}[Z \mid Y = k]`,

D(k) \\=\\ \frac{k}{s_u} \sum\_{p \in U_r} \bigl(1 - V_p(k)\bigr).

*Proof.* By linearity,
`D(k) = \sum_{p \in U_r} \Pr(p \in T,\ X_p = 1 \mid Y = k)`, where `X_p`
is the indicator that `p` has a selected neighbour. The two events are
not independent, but `\Pr(p \in T \mid Y = k) = k/s_u` and, conditional
on `p \in T`, `\Pr(X_p = 0 \mid Y = k) = V_p(k)` by Lemma 4. Multiplying
gives `\Pr(p \in T,\ X_p = 1 \mid Y = k) = (k/s_u)(1 - V_p(k))`.
`\square`

## 5. The pair term

Write `I_p = \mathbf{1}\{p \in T\}\,\mathbf{1}\{X_p = 1\}`, so that
`Z = \sum_{p \in U_r} I_p` and

Z^2 = Z + 2 \sum\_{p \< q} I_p I_q ,

the sum being over unordered pairs in `U_r`. For such a pair,

\Pr(p, q \in T \mid Y = k) = \frac{k(k-1)}{s_u(s_u-1)} =: \rho(k),

by Lemma 2 (or directly: the survival set `T` is a uniform `k`-subset).
This probability is zero when `s_u < 2` or `k < 2`; we use the
convention `\rho = 0` there.

There are two cases.

**Neighbours (e = 1).** If `\|x_p - x_q\| \le r`, then `p` and `q` are
neighbours of each other, so `I_p = I_q = 1` whenever both are selected.
The conditional probability of the pair product is `1`.

**Non-neighbours (e = 0).** If `\|x_p - x_q\| > r`, then each of `p`,
`q` can fail to be a hit only through its other selected neighbours.
Given both are in `T`, the remaining `k-2` members of `T` form a uniform
subset of `U_r \setminus \{p,q\}` and `V` is uniform on `U_r^{c}`. Put

X\_{pq} = \|(A_p \cup A_q) \cap (U_r \setminus \\p,q\\)\| = a_p + a_q -
w^{U}\_{pq}, \qquad Y\_{pq} = \|(A_p \cup A_q) \cap U_r^{c}\| = c_p +
c_q - w^{C}\_{pq},

where `w^{U}_{pq} = |A_p \cap A_q \cap (U_r \setminus \{p,q\})|` and
`w^{C}_{pq} = |A_p \cap A_q \cap U_r^{c}|` are the common neighbours of
the pair in the two pools.

**Lemma 6 (pair product).** For a non-neighbour pair `p < q` with
`Y = k \ge 2`,

\Pr(I_p I_q = 1 \mid p, q \in T,\\ Y = k) = 1 - f_p - f_q + g\_{pq},

where

f_p = T\_{s_u-2,\\k-2}(a_p)\\ T\_{C,\\n-k}(c_p), \qquad g\_{pq} =
T\_{s_u-2,\\k-2}(X\_{pq})\\ T\_{C,\\n-k}(Y\_{pq}).

*Proof.* Conditional on `p, q \in T`, the event `I_p = 0` (that `p` is
not a hit) is the avoidance of the `a_p` surviving neighbours of `p` by
`T \setminus \{p,q\}` and of the `c_p` censored neighbours by `V`; since
`q \notin A_p` (the pair is e = 0), the removal of `q` does not change
these counts. Lemma 3 applied to the two independent pools gives
`\Pr(I_p = 0) = f_p`. Likewise `\Pr(I_q = 0) = f_q`. The joint event
that both are not hits is the avoidance of the union of the two
neighbour sets, whose sizes in the two pools are `X_{pq}` and `Y_{pq}`,
so its probability is `g_{pq}`. The inclusion-exclusion formula
`\Pr(I_p = I_q = 1) = 1 - \Pr(I_p = 0) - \Pr(I_q = 0) + \Pr(I_p = I_q = 0)`
completes the proof. `\square`

**Lemma 7 (conditional second moment of the numerator).** For `R = Z/Y`
and `Y = k \ge 1`,

\mathbb{E}\[Z^2 \mid Y = k\] = D(k) + \rho(k)\\ B(k), \qquad B(k) =
s_u(s_u-1) - 2A(k) + 2W(k),

where

A(k) = \sum\_{p \in U_r} (s_u-1-a_p)\\ T\_{s_u-2,\\k-2}(a_p)\\
T\_{C,\\n-k}(c_p),

and

W(k) = \sum\_{\substack{p \< q \\ \\x_p - x_q\\ \> r}}
T\_{s_u-2,\\k-2}(X\_{pq})\\ T\_{C,\\n-k}(Y\_{pq})

sums over the non-neighbour pairs `e = 0`.

*Proof.* Start from `Z^2 = Z + 2\sum_{p<q} I_p I_q`. The e = 1 pairs
each contribute `\rho(k)` to the expectation of `I_p I_q` through the
pair-inclusion probability; the e = 0 pairs contribute
`\rho(k)(1 - f_p - f_q + g_{pq})` by Lemma 6. Summing the linear terms
`f_p + f_q` over unordered non-neighbour pairs counts each location `p`
once for every non-neighbour in `U_r`, of which there are
`s_u - 1 - a_p`; hence the sum is `A(k)`. The linear terms and the
constant `1` combine using `\#\{e=1\} + \#\{e=0\} = s_u(s_u-1)/2`: twice
the total pair sum equals `\rho(k)[s_u(s_u-1) - 2A(k) + 2W(k)]`. Adding
`\mathbb{E}[Z \mid Y=k]` gives the claim. `\square`

Every object in `D(k)`, `A(k)`, `W(k)` is either a single `O(s_u + C)`
sum over the locations or a pair sum with an explicit
inclusion-exclusion kernel; there are no remaining expectations to
approximate.

## 6. Exact conditional mean and variance

**Theorem 5 (conditional mean).**

\mathbb{E}\bigl\[G\_{\mathrm{rs}}(r) \mid Y \> 0\bigr\] =
\frac{S_1}{P\_{\mathrm{pos}}}, \qquad S_1 = \sum\_{k \ge 1} P_k\\
\frac{D(k)}{k} .

*Proof.* By the law of total expectation over the event `Y > 0` and
Lemma 5,

\mathbb{E}\[R \mid Y \> 0\] = \frac{1}{P\_{\mathrm{pos}}} \sum\_{k \ge
1} P_k\\ \mathbb{E}\[Z/k \mid Y = k\] = \frac{1}{P\_{\mathrm{pos}}}
\sum\_{k \ge 1} P_k\\ \frac{D(k)}{k},

since `R = Z/Y = Z/k` on `\{Y = k\}`. `\square`

**Theorem 6 (conditional variance).** Define

\begin{aligned} S\_{2a} &= \sum\_{k \ge 1} P_k\\ \frac{D(k)}{k^2}, & E_1
&= \sum\_{k \ge 1} P_k\\ \frac{1}{k},\\ S\_{2b} &= \sum\_{k \ge 1} P_k\\
\frac{k-1}{k}\\ A(k), & W\_{\mathrm{tot}} &= \sum\_{k \ge 1} P_k\\
\frac{k-1}{k}\\ W(k),\\ S_2 &= S\_{2a} + (P\_{\mathrm{pos}} - E_1) -
\frac{2 S\_{2b}}{s_u(s_u-1)} + \frac{2 W\_{\mathrm{tot}}}{s_u(s_u-1)} .
\end{aligned}

Then

\mathbb{E}\bigl\[G\_{\mathrm{rs}}^2 \mid Y \> 0\bigr\] =
\frac{S_2}{P\_{\mathrm{pos}}}, \qquad \mathrm{Var}\bigl(G\_{\mathrm{rs}}
\mid Y \> 0\bigr) = \frac{S_2}{P\_{\mathrm{pos}}} -
\left(\frac{S_1}{P\_{\mathrm{pos}}}\right)^2 .

Theorem 6 requires the neighbour relation to be symmetric,
`q \in A_p \iff p \in A_q`: the e = 1 case and Lemma 6 use it. This
holds for Euclidean distance. Theorem 5 needs only `p \notin A_p`.

*Proof.* On `\{Y = k\}`, `R^2 = Z^2/k^2`. By Lemma 7 and
`\rho(k)/k^2 = (k-1)\big/\!\left[ k\, s_u(s_u-1) \right]`,

\mathbb{E}\[R^2 \mathbf{1}\\Y\>0\\\] = \sum\_{k \ge 1} P_k\\
\frac{D(k)}{k^2} + \frac{1}{s_u(s_u-1)} \sum\_{k \ge 1} P_k\\
\frac{k-1}{k}\\ B(k).

Expanding `B(k)` and using
`\sum_{k \ge 1} P_k (k-1)/k = P_{\mathrm{pos}} - E_1` gives the
expression for `S_2`. Dividing by `P_{\mathrm{pos}}` and subtracting the
square of the conditional mean of Theorem 5 gives the variance.
`\square`

**Edge cases.** If `s_u < 2` or `n < 2` then `\rho(k) = 0` for every
admissible `k`, so the pair term in Lemma 7 vanishes and `S_2 = S_{2a}`.
For `s_u = 1` and `n \ge 2` the numerator can still be `Z = 1` (a
selected censored point can be the neighbour of the single selected
surviving point), which the formulas already allow through the
`T_{C,n-k}` factor; the variance then comes entirely from `D(k)/k^2`. If
`n < 2` no two selected points exist, so `Z = 0` and both moments are
zero. If `P_{\mathrm{pos}} = 0` no radius has a defined statistic; the
package returns `NA` and reports `ppos = 0`.

## 7. Relation to the uncorrected curve (why the formulas differ)

The case with no censoring makes the connection explicit. If `b_p > r`
for every location then `U_r = X`, `s_u = N`, `C = 0` and `Y = n`
deterministically. Lemma 1 gives `P_n = 1` and `P_{\mathrm{pos}} = 1`;
Lemma 2 gives `T = S` and `V = \emptyset`. The single-point probability
becomes

V_p(n) = T\_{N-1,\\n-1}(a_p) = T\_{N-1,\\n-1}(m_p),

with `m_p = a_p` the total number of neighbours of `p`, and
`G_{\mathrm{rs}}` is the proportion `Z/n` of marked points with a marked
neighbour: exactly the uncorrected statistic. The pair kernel likewise
carries the same inclusion-exclusion structure as Lemma 3 of the
uncorrected derivation, with `X_{pq} = m_p + m_q - w_{pq}` and
`Y_{pq} = 0`, and Theorems 5 and 6 reduce to Theorems 1 and 2, the
closed form proved in the companion vignette.

When part of the pattern is censored (`C > 0`), two changes happen at
once and explain the structural difference from the uncorrected
formulas:

1.  **Random denominator.** `Y` is a hypergeometric random variable, not
    the fixed number `n`. The ratio `Z/Y` therefore requires the law of
    total expectation over the values of `Y` and a conditioning event
    `Y > 0`; the moments are sums over admissible `k` weighted by `P_k`.
2.  **Split sampling of the selected points.** Conditional on `Y = k`,
    the surviving selected points and the censored selected points are
    independent uniform subsets of two different pools, `U_r` and
    `U_r^{c}`. Consequently every avoidance probability is a **product
    of two** `T` terms whose arguments split between the surviving and
    censored neighbour counts, and the pair kernel counts common
    neighbours in both pools (`w^{U}_{pq}` and `w^{C}_{pq}`).

This is why the reduced-sample mean and variance cannot be obtained by
simply replacing `n` with `Y` in the uncorrected formulas: the
conditional law of the selected pattern, and hence each pair
probability, is different.

## 8. Computational evaluation

The formulas of Theorems 5 and 6 are finite sums of ratios of binomial
coefficients. Nothing is enumerated and no distribution is simulated:
the `P_k` are known analytically, the `D(k)` and `A(k)` are sums over
the `(a_p, c_p)` histogram (and, for `A`, over each location), and
`W(k)` is a pair sum with an explicit kernel. The package evaluates them
with a bucketed pair pass, packed bit sets, and double-double
accumulation, so the cost has the same order as the uncorrected engine.
The only numerical approximations are internal truncation cut-offs whose
contribution is many orders of magnitude below the double-precision
rounding of the sums; the implementation agrees with exact rational
enumeration to about `10^{-15}` relative.

## 9. Numerical illustration

The following small example checks Theorems 5 and 6 against *exhaustive
enumeration* of all marked subsets. An explicit square window is
supplied so that every interior location has a positive boundary
distance.

``` r

suppressPackageStartupMessages(library(permfreeG))
set.seed(11)
N <- 10; n <- 4
x <- stats::runif(N, 0.05, 0.95)
y <- stats::runif(N, 0.05, 0.95)
m <- factor(c(rep("A", n), rep("B", N - n)))
pp <- spatstat.geom::ppp(x, y,
                         window = spatstat.geom::owin(c(0, 1), c(0, 1)),
                         marks = m)
radii <- seq(0, 0.3, by = 0.05)

D <- as.matrix(stats::dist(cbind(x, y)))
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
    } else {
      NA_real_
    }
  }
}
ppos <- colMeans(!is.na(est))
mean_enum <- colMeans(est, na.rm = TRUE)
var_enum <- apply(est, 2, function(z) {
  mu <- mean(z, na.rm = TRUE)
  mean((z - mu)^2, na.rm = TRUE)
})

res <- exact_gest(pp, radii = radii, marks_i = "A", correction = "rs")
ok <- ppos > 0
data.frame(radius = radii[ok],
           ppos = ppos[ok],
           mean_enum = mean_enum[ok],
           mean_exact = as.data.frame(res)$csr_mean[ok],
           var_enum = var_enum[ok],
           var_exact = as.data.frame(res)$csr_var[ok])
#>   radius      ppos  mean_enum mean_exact   var_enum  var_exact
#> 1   0.00 1.0000000 0.00000000 0.00000000 0.00000000 0.00000000
#> 2   0.05 1.0000000 0.06666667 0.06666667 0.02888889 0.02888889
#> 3   0.10 1.0000000 0.13015873 0.13015873 0.06295288 0.06295288
#> 4   0.15 0.9285714 0.28205128 0.28205128 0.15064650 0.15064650
#> 5   0.20 0.6666667 0.20000000 0.20000000 0.16000000 0.16000000
#> 6   0.25 0.4000000 0.76190476 0.76190476 0.18140590 0.18140590
#> 7   0.30 0.4000000 0.88095238 0.88095238 0.10487528 0.10487528
```

The conditional moments agree to floating-point precision, because both
sides evaluate the same conditional average over the subsets with
`Y > 0`; the fraction of subsets with `Y = 0` is `1 - P_{\mathrm{pos}}`.
