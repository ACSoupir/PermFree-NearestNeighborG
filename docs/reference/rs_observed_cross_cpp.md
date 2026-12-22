# Observed reduced-sample curve at fixed radii (bivariate Gcross)

Evaluates the cross reduced-sample statistic \\Z(r)/Y(r)\\ directly from
its definition: \\Y(r)\\ counts type-i points with boundary distance
\\b_p \> r\\ and \\Z(r)\\ counts those type-i points having a type-j
neighbour within \\r\\. The radius grid is used as supplied (no
histogram binning), and the entry is `NA` where \\Y(r) = 0\\.

## Usage

``` r
rs_observed_cross_cpp(x, y, bdist, radii, idx_i, idx_j)
```

## Arguments

- x, y:

  Point coordinates of the full pattern.

- bdist:

  Distance of each point to the window boundary.

- radii:

  Radii at which to evaluate the curve.

- idx_i:

  1-based indices of the type-i subset.

- idx_j:

  1-based indices of the type-j subset.

## Value

Numeric vector with one entry per radius.
