# Derivation: exact mean of the bivariate reduced-sample cross G

This vignette proves, without reference to any code, a closed form for
the null mean of the bivariate **reduced-sample** (border-corrected)
cross nearest-neighbour function, conditional on the estimator being
defined. This is the `csr_mean` column of
`exact_gcross(correction = "rs")`. The variance is not covered here; the
package still reports the delta-method approximation described in the
supplement “Edge corrections”, and
[`permute_gcross()`](https://acsoupir.github.io/PermFree-NearestNeighborG/reference/permute_gcross.md)
gives a simulation-based reference.

Theorems are numbered consecutively across the derivation vignettes:
Theorems 1–2 (univariate, uncorrected), 3–4 (bivariate, uncorrected),
5–6 (univariate reduced sample) and 7 (this vignette). Lemmas are
numbered within each vignette.

## 1. Null model and statistic

Let X = \\x_1, \dots, x_N\\ be fixed locations in a window W with
boundary distances b_p = d(x_p, \partial W). Under the disjoint
label-permutation null, a type-i set S_i of size n_i and a disjoint
type-j set S_j of size n_j (n_i + n_j \le N) are drawn uniformly over
all such pairs:

P(S_i = A, S_j = B) = \frac{1}{\binom{N}{n_i}\binom{N - n_i}{n_j}},
\qquad \|A\| = n_i,\\ \|B\| = n_j,\\ A \cap B = \emptyset .

Fix a radius r and write

- U = \\p : b_p \> r\\, u = \|U\| (the surviving locations);
- A_p = \\q \ne p : \lVert x_p - x_q \rVert \le r\\, a_p = \|A_p\|;
- c_p = \|A_p \cap U\|, the number of surviving neighbours of p.

The reduced-sample estimator is Z / Y with

Y = \sum\_{p \in U} \mathbf 1\\p \in S_i\\, \qquad Z = \sum\_{p \in U}
\mathbf 1\\p \in S_i\\\\\mathbf 1\\A_p \cap S_j \ne \emptyset\\.

Only type-i points are censored; their type-j neighbours may lie
anywhere. The estimator is defined only on \\Y \> 0\\, so the target is
\mu(r) = E\[Z/Y \mid Y \> 0\].

## 2. Why the univariate argument does not transfer

In the uncorrected case the denominator is the constant n_i and the mean
is a sum of single-point probabilities. Here Y is random. Once S_i is
known, the probability that p has no type-j neighbour is \binom{N -
n_i - a_p + t_p}{n_j} / \binom{N - n_i}{n_j} with t_p = \|A_p \cap
S_i\|, because neighbours that are type i cannot be type j. Both t_p and
Y depend on how S_i falls on A_p and on U, so E\[Z/Y\] \ne
E\[Z\]/E\[Y\]. The ratio of expectations used earlier is therefore
biased (of order 1/n_i). The way out is to draw the labels in the
opposite order.

## 3. Two lemmas

**Lemma 1 (reordering).** Under the null, the pair (S_j, S_i) has the
same law as: draw S_j uniformly among n_j-subsets of X, then S_i
uniformly among n_i-subsets of X \setminus S_j. Conditional on p \in
S_i, the same holds with X replaced by X \setminus \\p\\ for S_j and S_i
\setminus \\p\\ a uniform (n_i - 1)-subset of X \setminus (S_j \cup
\\p\\).

*Proof.* Both constructions put equal mass on every disjoint pair (A, B)
with the given sizes: the counts \binom{N}{n_i}\binom{N-n_i}{n_j} and
\binom{N}{n_j}\binom{N-n_j}{n_i} are both equal to N! / (n_i!\\ n_j!\\
(N - n_i - n_j)!). Conditioning on p \in S_i restricts to pairs with p
\in A, on which the measure is still uniform, and the same count
argument applies to X \setminus \\p\\. \square

**Lemma 2 (reciprocal hypergeometric moment).** Let K be hypergeometric:
m draws without replacement from R successes and B failures. Then

E\\\left\[\frac{1}{1 + K}\right\] = \frac{\binom{R + B + 1}{m + 1} -
\binom{B}{m + 1}}{(R + 1)\binom{R + B}{m}} = \frac{R + B + 1}{(m +
1)(R + 1)} \left\[1 - \frac{\binom{B}{m+1}}{\binom{R+B+1}{m+1}}\right\]
.

*Proof.* Using \binom{R}{k}/(k+1) = \binom{R+1}{k+1}/(R+1),

E\\\left\[\frac{1}{1+K}\right\] = \frac{1}{(R+1)\binom{R+B}{m}}
\sum\_{k=0}^{m} \binom{R+1}{k+1}\binom{B}{m-k}.

With k' = k + 1 the sum is Vandermonde’s sum
\sum\_{k'=0}^{m+1}\binom{R+1}{k'}\binom{B}{m+1-k'} = \binom{R+B+1}{m+1}
without its k' = 0 term \binom{B}{m+1}. The second form uses
\binom{R+B+1}{m+1} = \frac{R+B+1}{m+1}\binom{R+B}{m}. \square

Write f(R, B, m) for this quantity (with f = 1 when m = 0 or R = 0).

## 4. The theorem

**Theorem 7 (exact conditional mean).** With m = n_i - 1, P(Y \> 0) =
1 - \binom{N - u}{n_i} / \binom{N}{n_i} and

\mu(r) = \frac{1}{P(Y \> 0)} \frac{n_i}{N} \sum\_{p \in U} \Bigl\[ f(u -
1, N - u, m) - \pi_p \sum\_{J} h_p(J)\\ f(u - 1 - J,\\ N - n_j - u +
J,\\ m) \Bigr\],

where \pi_p = \binom{N - 1 - a_p}{n_j} / \binom{N - 1}{n_j} and h_p is
the hypergeometric probability

h_p(J) = \frac{\binom{u - 1 - c_p}{J}\binom{N - u - a_p + c_p}{n_j - J}}
{\binom{N - 1 - a_p}{n_j}} .

Only J with h_p(J) \> 0 contribute. For those, n_j - J \le N - u - a_p +
c_p \le N - u, so the second argument B = N - n_j - u + J of the inner f
is never negative. Terms with a negative B have weight zero and are
skipped, not evaluated. The implementation sums over \max(0,\\ n_j -
(N - u - a_p + c_p)) \le J \le \min(n_j,\\ u - 1 - c_p), which is
exactly this range, and its log-binomial helper returns zero for a
negative argument.

*Proof.* Because Z/Y is 0 times an indicator off \\Y\>0\\ and every
summand of Z forces Y \ge 1,

E\\\left\[\frac{Z}{Y}\\\Big\|\\ Y \> 0\right\] = \frac{1}{P(Y\>0)}
\sum\_{p \in U} E\\\left\[\frac{\mathbf 1\\p \in S_i\\\\\mathbf 1\\A_p
\cap S_j \ne \emptyset\\}{Y}\right\].

Fix p \in U and condition on p \in S_i (probability n_i/N). Then Y = 1 +
K with K = \|(S_i \setminus \\p\\) \cap U\|. Split \mathbf 1\\A_p \cap
S_j \ne \emptyset\\ = 1 - \mathbf 1\\A_p \cap S_j = \emptyset\\.

*First term.* S_i \setminus \\p\\ is a uniform m-subset of the other N-1
locations, of which u - 1 are in U, so K is hypergeometric and Lemma 2
gives E\[1/(1+K) \mid p \in S_i\] = f(u-1, N-u, m).

*Second term.* By Lemma 1, S_j is a uniform n_j-subset of X \setminus
\\p\\, so P(A_p \cap S_j = \emptyset \mid p \in S_i) = \pi_p, and given
that event S_j is uniform over the N - 1 - a_p non-neighbours. Of those,
u - 1 - c_p are surviving and N - u - a_p + c_p are censored; let J be
the number of type-j points among the surviving non-neighbours, which
has law h_p. Given S_j, Lemma 1 makes S_i \setminus \\p\\ a uniform
m-subset of the N - 1 - n_j remaining locations, of which exactly u -
1 - J survive (no neighbour is type j, and the J surviving
non-neighbours that are type j are removed). So K is hypergeometric with
R = u - 1 - J, B = N - 1 - n_j - R, and Lemma 2 gives the inner f.

Multiplying by n_i/N, summing over p \in U and dividing by P(Y\>0) = 1 -
P(S_i \cap U = \emptyset) proves the theorem. \square

**Remarks.**

1.  Points with a_p = 0 contribute zero: then \pi_p = 1, h_p is the law
    of type-j points among all surviving others, and the bracket
    vanishes by Lemma 1. They can be skipped.
2.  With n_j = 0 the bracket is zero and \mu = 0, as it must be.
3.  The cost is one pass over pairs to obtain a_p and c_p at every
    radius, plus a sum over J for each surviving point. h_p is unimodal,
    so the sum can start at the mode and stop once terms fall below
    double precision. On 2268 locations with n_i = 430, n_j = 300 and
    151 radii this takes about 1.6 s.
4.  The variance would need E\[(Z/Y)^2\], that is pairs of points and
    E\[1/(1+K)^2\] over a four-way split of the locations. It is also a
    finite exact sum, but much more expensive, and is not implemented.

## 5. Check against exhaustive enumeration

For a small pattern every disjoint labelling can be listed. The exact
mean agrees with the enumerated conditional mean to floating-point
precision, whereas the old ratio of expectations does not.

``` r

library(permfreeG)
set.seed(1)
N <- 12; n_i <- 3; n_j <- 3
x <- runif(N); y <- runif(N)
bd <- pmin(x, 1 - x, y, 1 - y)
radii <- c(0, 0.1, 0.2, 0.3)
D <- as.matrix(dist(cbind(x, y)))

vals <- list()
for (S in combn(N, n_i, simplify = FALSE)) {
  for (Sj in combn(setdiff(seq_len(N), S), n_j, simplify = FALSE)) {
    nn <- apply(D[S, Sj, drop = FALSE], 1, min)
    vals[[length(vals) + 1]] <- vapply(radii, function(r) {
      Y <- sum(bd[S] > r)
      if (Y == 0) NA_real_ else sum(bd[S] > r & nn <= r) / Y
    }, numeric(1))
  }
}
est <- do.call(rbind, vals)

exact <- permfreeG:::rs_cross_exact_mean_cpp(x, y, bd, radii, n_i, n_j)
ratio <- permfreeG:::rs_moments_cpp(x, y, bd, radii, n_i, n_j)$mean
data.frame(radius = radii,
           ppos_enum = colMeans(!is.na(est)),
           ppos_exact = exact$ppos,
           mean_enum = colMeans(est, na.rm = TRUE),
           mean_exact = exact$mean,
           ratio_of_expectations = ratio)
#>   radius ppos_enum ppos_exact mean_enum mean_exact ratio_of_expectations
#> 1    0.0 1.0000000  1.0000000 0.0000000  0.0000000             0.0000000
#> 2    0.1 0.9545455  0.9545455 0.3018519  0.3018519             0.2883117
#> 3    0.2 0.9090909  0.9090909 0.4231944  0.4231944             0.4090909
#> 4    0.3 0.2500000  0.2500000 0.0000000  0.0000000             0.0000000
```
