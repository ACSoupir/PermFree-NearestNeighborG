# Permutation null for the univariate G function

Exact-by-simulation reference: repeatedly draw a random subset of size
`n` from all locations and recompute the observed statistic. For
`correction = "rs"` the continuous reduced-sample statistic is used
(boundary distance \\b_p \> r\\, neighbour distance \\\le r\\) at every
radius, matching the definition used by \[exact_gest()\]. A replicate is
undefined at a radius where no selected point survives the border
correction (\\Y(r) = 0\\); the returned moments are conditional on \\Y
\> 0\\, over the defined replicates, and `ppos` is the fraction of
replicates that were defined.

## Usage

``` r
permute_gest(
  data,
  radii = NULL,
  mark_col = NULL,
  marks_i = NULL,
  correction = c("none", "rs", "han", "km"),
  nsim = 999L,
  n_cores = 1L
)
```

## Arguments

- data:

  A `data.frame` with columns `x`, `y` (and optionally a mark column),
  or an object of class
  [`ppp`](https://rdrr.io/pkg/spatstat.geom/man/ppp.html).

- radii:

  Numeric vector of radii, starting at 0. `NULL` uses the spatstat
  default grid.

- mark_col:

  Name of the mark column when `data` is a data frame.

- marks_i:

  Mark level defining the subset. `NULL` uses all points.

- correction:

  Edge correction: "none" (exact), "rs" (border; exact conditional
  moments of the reduced-sample estimator for univariate Gest), or the
  mean-field "han"/"km" curves. For `"rs"` the observed and permutation
  curves use the continuous reduced-sample definition at the requested
  radii (a selected point contributes when its boundary distance exceeds
  \\r\\), not spatstat's histogram-binned `rs` column.

- nsim:

  Number of permutations.

- n_cores:

  Number of workers used for the C++ engine; currently only affects
  future parallel radius evaluation (reserved).

## Value

A list with `mean`, `var`, `r`, `nsim` and `correction`; for
`correction = "rs"` it also contains `ppos`, the fraction of replicates
with a positive denominator.

## See also

\[exact_gest()\]
