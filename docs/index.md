# permfreeG

**Exact, permutation-free mean and variance of the nearest-neighbour G
function under complete spatial randomness.**

Instead of approximating a null distribution with thousands of random
permutations, **permfreeG** evaluates the mean and variance of the
permutation null in closed form. A null band, pointwise z-scores and
p-values are therefore available immediately, with no Monte Carlo error.

## The result in one line

Let `X = {x_1, ..., x_N}` be fixed locations and let the marked set S be
a uniformly random n-subset of X. Writing

- m_p(r) for the number of locations within distance r of p,
- T(B, s)(k) = C(B - k, s) / C(B, s), the probability that a uniform
  s-subset avoids k prescribed elements (the “avoidance table”),
- e_p = (n / N) (1 - T(N-1, n-1)(m_p)),
- f_pq = E\[X_p X_q\] as given in the vignettes,

the univariate G statistic satisfies

``` R
E[G_S(r)]  = (1/N) sum_p [ 1 - T(N-1, n-1)(m_p(r)) ]

Var(G_S(r)) = (1/n^2) [ sum_p e_p (1 - e_p)
                        + 2 sum_{p<q} ( f_pq - e_p e_q ) ],
```

and the bivariate cross statistic G_ij satisfies

``` R
E[G_ij(r)] = (1/N) sum_p [ 1 - T(N-1, n_j)(m_p(r)) ],
```

with a variance of the same form using c2 = n_i (n_i - 1) / (N (N - 1)).
The full derivations, with proofs and no code required, are in the
vignettes.

Both formulas are exact for every finite sample. The only numerical
ingredient is the avoidance table, computed once per analysis from the
exact multiplicative recurrence `T(k+1) = T(k) (B-k-s)/(B-k)` and
accumulated in double-double arithmetic, so the closed-form moments
carry only the final double rounding.

## Installation

`{r install, eval = FALSE} # development version remotes::install_github("ACSoupir/PermFree-NearestNeighborG", ref = "dev", build_vignettes = TRUE)`

The package compiles a small C++ engine through Rcpp. On macOS, make
sure an Apple (not Anaconda) compiler is first on the PATH before
installing.

## Quick start

\`\`\`{r example} library(permfreeG)

# 30 points, 5 marked: exactly C(30, 5) = 142506 subsets

radii \<- seq(0, 1.2, by = 0.15) res \<- exact_gest(sim_nnG, radii =
radii, mark_col = “m”, marks_i = “A”) as.data.frame(res)

plot(res)


    The returned object has one row per radius with columns `r`, `theo`,
    `obs`, `csr_mean`, `csr_var`, `z` and `p_value`.  For
    `correction = "rs"` the object also carries `ppos`, the probability that
    the reduced-sample denominator is positive; `csr_mean` and `csr_var` are
    then exact moments conditional on the estimator being defined.

    For two marks, use

    ```{r cross, eval = FALSE}
    exact_gcross(data, radii = radii, mark_col = "m", marks_i = "A",
                 marks_j = "B")

## Edge corrections

| correction | null mean | null variance |
|----|----|----|
| `none` (raw) | exact | **exact** |
| `rs` (border / reduced sample), univariate | exact conditional on `Y > 0` | **exact conditional on `Y > 0`** |
| `rs`, bivariate Gcross | exact conditional on `Y > 0` | delta method from exact moments |
| `han` (Hanisch) | mean-field using exact expected bin counts | not available; use [`permute_gest()`](https://acsoupir.github.io/PermFree-NearestNeighborG/reference/permute_gest.md) |
| `km` (Kaplan-Meier) | mean-field using exact expected bin counts | not available; use [`permute_gest()`](https://acsoupir.github.io/PermFree-NearestNeighborG/reference/permute_gest.md) |

The raw curve and the univariate reduced-sample curve are fully exact
(the latter conditional on the estimator being defined, with `P(Y>0)`
returned). The bivariate reduced-sample mean is exact as well, but its
variance is a delta-method approximation. The bivariate reduced-sample
variance and the Hanisch and Kaplan-Meier curves are labelled as
approximate in the returned object, and their approximations are stated
in the edge-corrections vignette.

For `correction = "rs"` the observed and permutation curves are
evaluated from the continuous reduced-sample definition at the requested
radii (boundary distance above `r`, selected neighbour distance at most
`r`), so `obs`, `csr_mean` and
[`permute_gest()`](https://acsoupir.github.io/PermFree-NearestNeighborG/reference/permute_gest.md)
all refer to the same statistic. This is not spatstat’s histogram-binned
`rs` column, which can differ on coarse grids.

## Speed and accuracy

Pairs are bucketed by the breakpoints `{r, 2r}` and visited once;
neighbour sets are packed 64-bit bit sets updated incrementally as the
radius grows, so a pair intersection is a population count over N/64
words. The per-pair contributions are aggregated into integer
histograms, and the closed-form sums are accumulated in double-double
arithmetic. The exact univariate reduced-sample moments reuse the same
bucketed pair pass; their pair term is a histogram convolution of the
closed-form pair kernel, so the correction costs the same order as the
raw engine and replaced the old first-order delta method at comparable
speed.

On the 2268-cell pattern from the paper, the exact mean and variance at
151 radii take about 0.11 s per call (0.62 s in version 0.1.0); the
`covariance = FALSE` mean-only path takes about 0.005 s (0.27 s in
0.1.0); a 4717-cell pattern at 251 radii takes about 4.3 s (10.3 s in
0.1.0), with about 109 MB lower peak memory. Against exact rational
(GMP) references the moments agree to about 1e-16 relative, versus 1e-9
to 2.4e-7 for the 0.1.0 double-precision summation, and the variance no
longer collapses to zero in the tail of the curve.

## Vignettes

- **Derivation: univariate Gest** - full proof of the mean and variance.
- **Derivation: bivariate Gcross** - conditioning lemma, disjoint
  permutation, full proof.
- **Derivation: reduced-sample Gest** - exact conditional mean and
  variance of `rs` given Y \> 0, with full proof and
  exhaustive-enumeration check.
- **Supplement: edge corrections** - none / rs / han / km, with
  derivations and a table of what is exact.
- **Getting started** - usage, approximations, permutation fallback and
  scaling.

## Data

The proprietary mIF validation data analysed in the paper is **not**
part of this repository. A small synthetic example, `sim_nnG`, is
shipped instead; it can be regenerated with `data-raw/make-sim.R`.

The original paper scripts are preserved under `inst/legacy/` for
provenance.

## Development

The package compiles a small Rcpp engine. On machines where the ambient
C++ compiler is not usable, route build and test commands through the
helper, which puts the Apple toolchain first on PATH and points R at a
project-local Makevars:

``` sh
tools/with-toolchain.sh Rscript -e 'devtools::test()'
tools/with-toolchain.sh R CMD check --no-manual permfreeG_0.1.0.9001.tar.gz
```

The full test suite runs in about two seconds, and every test carries a
hard time budget (see `tests/testthat/helper-enumeration.R`). The closed
forms are verified against exhaustive enumeration to machine precision.

The pkgdown site is built locally and committed under `docs/`, which
GitHub Pages serves directly (source: branch `dev`, folder `/docs`);
there is no deployment workflow to maintain. Rebuild it with
[`pkgdown::build_site()`](https://pkgdown.r-lib.org/reference/build_site.html).

## Citation

Soupir AC, Manley BJ, Peres LC, Fridley BL, Wrobel J. *Exact Expectation
of Complete Spatial Randomness for Nearest Neighbor G(r): A Scalable
Alternative to Permutations.* bioRxiv 2025.06.11.659088.
