# Lean formalization: exact mean and variance of the G function

This directory contains a Lean 4 / Mathlib formalization of Theorems 1--4
from `vignettes/derivation-univariate.Rmd` and
`vignettes/derivation-bivariate.Rmd`.

Univariate (S uniform over n-subsets):

- `expected_G` (Theorem 1): exact mean of the nearest-neighbour G function
  under the uniform mark-permutation null.
- `variance_G` (Theorem 2): exact variance, expressed through the marginal
  probabilities `e` and the pair kernel `pairKernel`.

Bivariate (disjoint pair `(S_i, S_j)` uniform with sizes `n_i`, `n_j`):

- `expected_Gcross` (Theorem 3): exact cross-G mean.
- `variance_Gcross` (Theorem 4): exact cross-G variance, expressed through
  `eCross` and the punctured pair kernel `crossPairKernel`.

The formalization abstracts the geometry to a finite type `α` with an
irreflexive neighbour relation `A : α → Finset α` (plus symmetry where the
univariate variance requires it).  For the spatial statistic,
`A p = {q | q ≠ p ∧ dist p q ≤ r}`.  The theorems concern the uncorrected
(`correction = "none"`) statistics; edge-corrected estimators are not part of
these statements.

`Checks.lean` records an axiom audit, the theorem signatures/preconditions,
the pair-kernel inclusion--exclusion identity, and concrete boundary-case
instantiations (`n = 1` for `expected_G`, `n = 2` for `variance_G`, and the
bivariate analogues).

To rebuild from this directory (the Lean toolchain and Mathlib cache are
installed inside `.elan/` and `.cache/`):

```bash
export ELAN_HOME="$PWD/.elan"
export PATH="$PWD/.elan/bin:$PATH"
export MATHLIB_CACHE_DIR="$PWD/.cache"
lake build PermFreeG
lake env lean PermFreeG.lean
lake env lean Checks.lean
```

Verified with Lean 4.37.1 and Mathlib v4.37.1.  `lake env lean
PermFreeG.lean` and `lake env lean Checks.lean` both exit 0 with no warnings.
