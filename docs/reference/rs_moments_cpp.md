# Reduced-sample (border) CSR moments

For univariate `Gest` the exact conditional null moments of the
reduced-sample estimator \\\hat G\_{rs}(r) = Z/Y\\ given \\Y \> 0\\ are
returned, together with \\P(Y \> 0)\\ and the unconditional partial
moments \\E\[R 1\\Y\>0\\\]\\ and \\E\[R^2 1\\Y\>0\\\]\\. For bivariate
`Gcross` the ratio-of-expectations mean and the first-order (delta
method) variance are retained.

## Usage

``` r
rs_moments_cpp(x, y, bdist, radii, n_i, n_j = -1L)
```

## Arguments

- x, y:

  Point coordinates of the full pattern.

- bdist:

  Distance from each point to the window boundary.

- radii:

  Radii at which to evaluate the moments.

- n_i:

  Size of the randomly selected subset (type-i set for cross).

- n_j:

  For bivariate Gcross the size of the type-j set; use `-1` for
  univariate Gest.

## Value

For univariate Gest a list with `mean`, `var`, `ppos`, `mean_unc` and
`mean2_unc`. For bivariate Gcross a list with `mean`, `var` and the raw
components `z_mean`, `z_var`, `y_mean`, `y_var`, `cov`.
