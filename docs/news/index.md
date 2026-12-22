# Changelog

## permfreeG (development version)

- The bivariate Gcross reduced-sample (`correction = "rs"`) null mean is
  now the **exact** conditional mean `E[Z/Y | Y > 0]`, replacing the
  ratio of expectations `E[Z]/E[Y]`, and `P(Y > 0)` is returned as
  `ppos`. The proof reorders the disjoint labelling (type-j first) so
  that the conditional problem reduces to a single hypergeometric sum
  with the closed form `E[1/(1+K)]` for hypergeometric `K`; it matches
  exhaustive enumeration to ~1e-14 and takes about 1.6 s for N = 2268,
  n_i = 430, n_j = 300 at 151 radii. The variance remains the
  delta-method approximation (use
  [`permute_gcross()`](https://acsoupir.github.io/PermFree-NearestNeighborG/reference/permute_gcross.md)
  for an exact variance), so the object is still marked `exact = FALSE`.
  New vignette: “Derivation: exact mean of the bivariate reduced-sample
  cross G”.

- The observed and permutation reduced-sample (`correction = "rs"`)
  curves now use the continuous definition at the requested radii, with
  the boundary distance compared pointwise (`b_p > r`), instead of
  spatstat’s histogram-binned `rs` column. On coarse radius grids the
  two differ, and previously the observed curve was binned while the
  null moments were computed for the continuous estimator; now `obs`,
  `csr_mean`, `csr_var` and the permutation reference all describe the
  same statistic for both Gest and Gcross.
  [`permute_gest()`](https://acsoupir.github.io/PermFree-NearestNeighborG/reference/permute_gest.md)
  and
  [`permute_gcross()`](https://acsoupir.github.io/PermFree-NearestNeighborG/reference/permute_gcross.md)
  with `correction = "rs"` return moments conditional on a positive
  denominator, together with `ppos` (the fraction of defined
  replicates).

- The univariate reduced-sample (`correction = "rs"`) null mean and
  variance are now **exact conditional moments** of `Z/Y` given `Y > 0`,
  replacing the previous ratio-of-expectations mean and delta-method
  variance. The engine reuses the bucketed pair pass and evaluates the
  pair term as a histogram convolution of a closed-form pair kernel in
  double-double arithmetic; the probability `P(Y > 0)` is returned as
  the `ppos` element of the result. The bivariate Gcross reduced sample
  keeps the delta-method approximation. No API change: `csr_mean` and
  `csr_var` are in the same columns, and for `rs` the returned object is
  now marked `exact = TRUE`. A new vignette, “Derivation: exact
  conditional moments of the reduced-sample G function”, proves the
  closed form and explains how it differs structurally from the
  uncorrected formulas.

- The exact mean and variance are now evaluated numerically faithfully.
  Avoidance tables are built from the exact multiplicative recurrence
  T(k+1) = T(k) (B-k-s)/(B-k) instead of exp(lchoose(…) - lchoose(…)),
  and all accumulations (including the pair sums and the final variance)
  are carried in double-double arithmetic and rounded once. Against
  exact rational references the moments now agree to about 1e-16
  relative, versus 1e-9 to 2.4e-7 for the 0.1.0 double-precision
  summation. The variance no longer collapses to zero in the tail, and a
  deterministic neighbourhood tail returns the exact pair (mean 1,
  variance 0).

- New C++ engine for the raw exact moments: one bucketed pass over the
  pairs that matter (no N-by-N distance matrix), an incremental bit-set
  sweep over radii, integer histograms of the sufficient statistics and
  table dot products. Example: the exact variance for the 2268-cell
  tumour pattern at 151 radii drops from about 0.62 s to 0.11 s per
  call, the mean-only (covariance = FALSE) path from about 0.27 s to
  0.005 s, and the exact curve for a 4717-cell pattern at 251 radii from
  about 10.3 s to 4.3 s. Peak memory falls as well: about 109 MB less on
  the 4717-cell pattern and 233 MB less on 5000 points at 16 radii (the
  distance matrix is gone).

- The reduced-sample inner loop now uses the exact recurrence tables
  (instead of the old lgamma table), skips the intersection popcount for
  pairs farther apart than twice the radius, and no longer builds the
  N-by-N distance matrix; on the 2268-cell tumour pattern at 151 radii
  the cross rs curve takes 1.2 s instead of 3.0 s, with lower peak
  memory. The bivariate Gcross reduced sample keeps the first-order
  ratio/delta-method approximation. The R helper avoid_table() uses the
  same exact recurrence.

- No API changes beyond the additional `ppos` element returned by the
  permutation functions for `correction = "rs"`; the public functions,
  their arguments and the other returned fields are unchanged.

## permfreeG 0.1.0

- First release.

- Exact closed-form mean and variance of the univariate
  nearest-neighbour G function under the mark-permutation null
  (exact_gest()).

- Exact closed-form mean and variance of the bivariate cross G function
  (exact_gcross()), including the i = j reduction.

- Edge corrections: raw (exact), reduced sample / border via a delta
  method on exact moments, and mean-field Hanisch and Kaplan-Meier
  curves.

- Packed bit-set C++ engine giving exact variance for N = 250 at 151
  radii in a fraction of a second. Pairs whose neighbourhoods cannot
  overlap are summed in closed form, so only genuinely overlapping pairs
  need a bit-set intersection: the exact mean and variance of a
  2268-cell sample at 151 radii take about 3 s, roughly twelve times
  faster than the direct pair sum with identical results.

- Independent-points approximation via covariance = FALSE, and an
  exact-by-simulation permutation fallback (permute_gest(),
  permute_gcross()).

- Four vignettes: two complete derivations, an edge-correction
  supplement and a getting-started guide.
