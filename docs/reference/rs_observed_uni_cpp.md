# Observed reduced-sample curve at fixed radii (univariate Gest)

Evaluates \\\hat G\_{rs}(r) = Z(r)/Y(r)\\ directly from its definition,
with \\Y(r)\\ the number of selected points having boundary distance
\\b_p \> r\\ and \\Z(r)\\ the number of those whose nearest selected
neighbour is within \\r\\. The radius grid is used as supplied: no
histogram binning is involved, so the returned value is the statistic
whose null moments the package derives. The entry is `NA` where \\Y(r) =
0\\.

## Usage

``` r
rs_observed_uni_cpp(x, y, bdist, radii, idx)
```

## Arguments

- x, y:

  Point coordinates of the full pattern.

- bdist:

  Distance of each point to the window boundary.

- radii:

  Radii at which to evaluate the curve.

- idx:

  1-based indices of the selected subset.

## Value

Numeric vector with one entry per radius.
