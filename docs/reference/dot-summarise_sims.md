# Summarise permutation replicates

Summarise permutation replicates

## Usage

``` r
.summarise_sims(M, conditional = FALSE)
```

## Arguments

- M:

  Matrix of replicate curves (one row per permutation).

- conditional:

  Logical; when `TRUE`, moments are taken over the defined (finite)
  replicates only and the fraction defined is returned.

## Value

A list with `mean`, `var` and, when `conditional`, `ppos`.
