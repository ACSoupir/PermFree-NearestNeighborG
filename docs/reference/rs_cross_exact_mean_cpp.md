# Exact CSR mean of the bivariate reduced-sample cross G

Under the disjoint label-permutation null returns \\E\[Z(r)/Y(r) \mid
Y(r) \> 0\]\\ and \\P(Y(r) \> 0)\\, where \\Y\\ counts type-i points
with \\b_p \> r\\ and \\Z\\ those of them with a type-j point within
distance \\r\\.

## Usage

``` r
rs_cross_exact_mean_cpp(x, y, bdist, radii, n_i, n_j)
```

## Arguments

- x, y:

  Coordinates of all N locations.

- bdist:

  Boundary distance of every location.

- radii:

  Radii.

- n_i, n_j:

  Type-i and type-j set sizes.

## Value

A list with `mean` and `ppos`.
