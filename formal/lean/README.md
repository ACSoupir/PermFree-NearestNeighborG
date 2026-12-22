# Lean formalization: exact mean and variance of the G function

This directory contains a Lean 4 / Mathlib formalization of Theorems 1--7 of the
derivation vignettes. Theorems are numbered consecutively across the vignettes, and
the Lean modules follow the same order: each module builds on the one before it.

| Theorem | Statement | Vignette | Lean name | Module |
|---|---|---|---|---|
| 1 | univariate mean, no correction | `derivation-univariate.Rmd` | `expected_G` | `PermFreeG.lean` |
| 2 | univariate variance, no correction | `derivation-univariate.Rmd` | `variance_G` | `PermFreeG.lean` |
| 3 | bivariate (cross) mean, no correction | `derivation-bivariate.Rmd` | `expected_Gcross` | `PermFreeG.lean` |
| 4 | bivariate (cross) variance, no correction | `derivation-bivariate.Rmd` | `variance_Gcross` | `PermFreeG.lean` |
| 5 | univariate reduced-sample mean, given `Y > 0` | `derivation-rs.Rmd` | `rs_expected_G_vignette` | `PermFreeG/Vignette.lean` |
| 6 | univariate reduced-sample variance, given `Y > 0` | `derivation-rs.Rmd` | `rs_second_moment_G_vignette`, `rs_variance_G_vignette` | `PermFreeG/Vignette.lean` |
| 7 | bivariate reduced-sample mean, given `Y > 0` | `derivation-rs-cross.Rmd` | `rs_expected_Gcross_vignette` | `PermFreeG/Vignette.lean` |

Theorems 5--7 are stated in `PermFreeG/Vignette.lean` with every quantity written
as printed in the vignettes. They are proved from working versions
(`rs_expected_G`, `rs_second_moment_G`, `rs_variance_G`, `rs_expected_Gcross`) that
use forms more convenient for the proofs, such as `|A_p ∩ U|` for `a_p` and half an
ordered-pair sum for `W(k)`.

There is no theorem for the bivariate reduced-sample variance. The package still
uses a delta-method approximation for it, and no exact closed form has been
derived yet. The Hanisch (`han`) and Kaplan--Meier (`km`) curves are plug-in
(mean-field) estimates without exact moments, so they are not formalized either.

## Model

The geometry is abstracted to a finite type `α` (`N = Fintype.card α`) with a
neighbour relation `A : α → Finset α`. The relation must be irreflexive, and
Theorems 2 and 6 also require it to be symmetric. For the spatial statistic,
`A p = {q | q ≠ p ∧ dist p q ≤ r}`.

- Univariate: `S` is uniform over the `n`-subsets of `α`.
- Bivariate: the disjoint pair `(S_i, S_j)` is uniform, with sizes `n_i` and `n_j`.
- Reduced sample: the survivor set `U = {p | b_p > r}` is a fixed `Finset α`, and
  `Y = |S ∩ U|` (or `|S_i ∩ U|`). The estimator `Z / Y` is defined to be `0` when
  `Y = 0`, which is Lean's `x / 0 = 0`. The theorems are stated for the
  conditional average over the samples with `Y > 0` (`condAvgPos`,
  `condAvgPosCross`).

## Notation

The statements in `PermFreeG/Vignette.lean` follow the vignettes. These points are
specific to Lean:

- `W(k)` sums over pairs `p < q`, so Theorem 6 is stated for locations with a
  linear order (any indexing `1, ..., N` of the points). The result does not depend
  on the order chosen.
- Natural-number subtraction stops at `0`, so in Theorem 7 the censored
  non-neighbour count `N - u - a_p + c_p` is written `N - u + c_p - a_p`, and the
  inner `B = N - n_j - u + J` is written `N + J - n_j - u`. The first is always the
  true count. The second equals `N - n_j - u + J` whenever `h_p(J) > 0`; the other
  terms are zero whatever `B` is. `muV_eq` proves this.
- `k ≥ 1` sums run over `1, ..., n`, because `P_k = 0` for `k > n`.

## Files

- `PermFreeG.lean`: Theorems 1--4.
- `PermFreeG/ReducedSample.lean`: Theorems 5--6, built on Theorems 1--4. It
  reuses the avoidance kernel `T`, the hit indicator `X`, and the subset counts,
  and adds a survivor/censored split count (`card_rs`).
- `PermFreeG/ReducedSampleCross.lean`: Theorem 7, built on the previous module. It
  adds the reciprocal hypergeometric moment (`recip_hyper`, from Vandermonde's
  identity) and the draw-`S_j`-first reordering (`sum_bivSamples_snd`).
- `PermFreeG/Vignette.lean`: Theorems 5--7 restated in the vignettes' notation and
  proved from the two previous modules.
- `Checks.lean`: an axiom audit, the theorem signatures and preconditions, two
  notation identities, and concrete boundary-case instances.

## Rebuilding

Run these commands from this directory. The Lean toolchain and Mathlib cache are
installed inside `.elan/` and `.cache/`.

```bash
export ELAN_HOME="$PWD/.elan"
export PATH="$PWD/.elan/bin:$PATH"
export MATHLIB_CACHE_DIR="$PWD/.cache"
lake build
lake env lean Checks.lean
```

Verified with Lean 4.37.1 and Mathlib v4.37.1. The library builds with no Lean
warnings. Every theorem depends only on the standard axioms `propext`,
`Classical.choice`, and `Quot.sound`; there is no `sorry` and there are no custom
axioms.