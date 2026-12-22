import PermFreeG
import PermFreeG.ReducedSampleCross
import PermFreeG.Vignette

open PermFreeG

/-! ## Axiom audit -/

#print axioms PermFreeG.expected_G
#print axioms PermFreeG.variance_G
#print axioms PermFreeG.expected_Gcross
#print axioms PermFreeG.variance_Gcross
#print axioms PermFreeG.rs_expected_G
#print axioms PermFreeG.rs_second_moment_G
#print axioms PermFreeG.rs_variance_G
#print axioms PermFreeG.rs_expected_Gcross
#print axioms PermFreeG.rs_expected_G_vignette
#print axioms PermFreeG.rs_second_moment_G_vignette
#print axioms PermFreeG.rs_variance_G_vignette
#print axioms PermFreeG.rs_expected_Gcross_vignette

/-! ## Signatures and preconditions -/

#check @PermFreeG.expected_G
#check @PermFreeG.variance_G
#check @PermFreeG.expected_Gcross
#check @PermFreeG.variance_Gcross
#check @PermFreeG.rs_expected_G
#check @PermFreeG.rs_second_moment_G
#check @PermFreeG.rs_variance_G
#check @PermFreeG.rs_expected_Gcross
#check @PermFreeG.rs_expected_G_vignette
#check @PermFreeG.rs_second_moment_G_vignette
#check @PermFreeG.rs_variance_G_vignette
#check @PermFreeG.rs_expected_Gcross_vignette

/-! ## Pair-kernel formula -/

section PairKernel

variable {α : Type*} [Fintype α] [DecidableEq α]

/-- Inclusion--exclusion for the union in the univariate pair kernel. -/
example (A : α → Finset α) (p q : α) (_hq : q ∉ A p) :
    (A p ∪ A q).card = (A p).card + (A q).card - (A p ∩ A q).card :=
  Finset.card_union _ _

/-- The univariate `pairKernel` in the non-neighbour case, with the union
expanded as `n_p + n_q - n_{p,q}`. -/
example (A : α → Finset α) (n : ℕ) (p q : α) (hq : q ∉ A p) :
    pairKernel A n p q = c2 (α := α) n *
      (1 - T (Fintype.card α - 2) (n - 2) (A p).card
         - T (Fintype.card α - 2) (n - 2) (A q).card
         + T (Fintype.card α - 2) (n - 2)
             ((A p).card + (A q).card - (A p ∩ A q).card)) := by
  simp [pairKernel, hq, Finset.card_union]

/-- The bivariate pair kernel with its union written by inclusion--exclusion. -/
example (A : α → Finset α) (ni nj : ℕ) (p q : α) :
    crossPairKernel A ni nj p q = c2 (α := α) ni *
      (1 - T (Fintype.card α - 2) nj (A p \ {q}).card
         - T (Fintype.card α - 2) nj (A q \ {p}).card
         + T (Fintype.card α - 2) nj
             (((A p \ {q}).card + (A q \ {p}).card
               - ((A p \ {q}) ∩ (A q \ {p})).card))) := by
  simp [crossPairKernel, Finset.card_union]

end PairKernel

/-! ## Boundary cases -/

section Boundary

open PermFreeG

/-- `expected_G` at `n = 1` and `Fintype.card α = 2`. -/
example :
    unifAvg (α := Fin 2) 1
        (fun S => G (fun _ => (∅ : Finset (Fin 2))) 1 S)
      = (1 / (Fintype.card (Fin 2) : ℝ)) *
          ∑ p : Fin 2,
            (1 - T (Fintype.card (Fin 2) - 1) (1 - 1)
              ((fun _ => (∅ : Finset (Fin 2))) p).card) :=
  expected_G (α := Fin 2) (fun _ => ∅) (fun _ => by simp) 1
    (by norm_num) (by norm_num)

/-- `variance_G` at `n = 2` and `Fintype.card α = 3`. -/
example :
    variance (α := Fin 3) 2
        (fun S => G (fun _ => (∅ : Finset (Fin 3))) 2 S)
      = (1 / (2 : ℝ) ^ 2) *
          ((∑ p : Fin 3, e (fun _ => (∅ : Finset (Fin 3))) 2 p *
              (1 - e (fun _ => (∅ : Finset (Fin 3))) 2 p))
            + ∑ p : Fin 3, ∑ q ∈ Finset.univ.erase p,
                (pairKernel (fun _ => (∅ : Finset (Fin 3))) 2 p q
                  - e (fun _ => (∅ : Finset (Fin 3))) 2 p *
                    e (fun _ => (∅ : Finset (Fin 3))) 2 q)) :=
  variance_G (α := Fin 3) (fun _ => ∅) (fun _ => by simp)
    (fun p q h => by simp at h) 2 (by norm_num) (by norm_num)

/-- `expected_Gcross` at `n_i = 1`, `n_j = 1`, `Fintype.card α = 2`. -/
example :
    bivAvg (Fin 2) 1 1
        (fun P => Gcross (fun _ => (∅ : Finset (Fin 2))) 1 1 P)
      = (1 / (Fintype.card (Fin 2) : ℝ)) *
          ∑ p : Fin 2,
            (1 - T (Fintype.card (Fin 2) - 1) 1
              ((fun _ => (∅ : Finset (Fin 2))) p).card) :=
  expected_Gcross (α := Fin 2) (fun _ => ∅) (fun _ => by simp) 1 1
    (by norm_num) (by norm_num)

/-- `variance_Gcross` at `n_i = 2`, `n_j = 1`, `Fintype.card α = 3`. -/
example :
    crossVariance (α := Fin 3) 2 1
        (fun P => Gcross (fun _ => (∅ : Finset (Fin 3))) 2 1 P)
      = (1 / (2 : ℝ) ^ 2) *
          ((∑ p : Fin 3, eCross (fun _ => (∅ : Finset (Fin 3))) 2 1 p *
              (1 - eCross (fun _ => (∅ : Finset (Fin 3))) 2 1 p))
            + ∑ p : Fin 3, ∑ q ∈ Finset.univ.erase p,
                (crossPairKernel (fun _ => (∅ : Finset (Fin 3))) 2 1 p q
                  - eCross (fun _ => (∅ : Finset (Fin 3))) 2 1 p *
                    eCross (fun _ => (∅ : Finset (Fin 3))) 2 1 q)) :=
  variance_Gcross (α := Fin 3) (fun _ => ∅) (fun _ => by simp) 2 1
    (by norm_num) (by norm_num)

end Boundary

/-! ## Reduced-sample notation -/

section ReducedSampleNotation

variable {α : Type*} [Fintype α] [DecidableEq α]

/-- Theorem 7 writes `N - u - a_p + c_p`; the Lean statement uses
`N - u - |A_p \ U|`.  They agree because `a_p = c_p + |A_p \ U|`. -/
example (A : α → Finset α) (U : Finset α) (p : α) :
    (A p).card = (A p ∩ U).card + (A p \ U).card := by
  have h := Finset.card_sdiff_add_card_inter (A p) U
  omega

/-- The inner `B = N - n_j - u + J` of Theorem 7 is written `(N - u) - (n_j - J)` in
natural numbers; it equals the integer `N - n_j - u + J` on every `J` with a
nonzero weight (`J ≤ n_j`, `n_j - J ≤ N - u`).  The literal natural-number
expression `N - n_j - u + J` would truncate wrongly when `N - n_j < u`. -/
example (N u nj J : ℕ) (hJ : J ≤ nj) (h : nj - J ≤ N - u) (hu : u ≤ N) :
    ((N - u - (nj - J) : ℕ) : ℤ) = (N : ℤ) - nj - u + J := by omega

end ReducedSampleNotation

/-! ## Reduced-sample boundary cases -/

section ReducedSampleBoundary

/-- Theorem 5 with no censoring (`U = univ`), `n = 2`, `N = 3`. -/
example :
    condAvgPos (Finset.univ : Finset (Fin 3)) 2 (Grs (fun _ => (∅ : Finset (Fin 3))) Finset.univ)
      = S1rs (fun _ => (∅ : Finset (Fin 3))) Finset.univ 2 / Ppos (Finset.univ : Finset (Fin 3)) 2 :=
  rs_expected_G _ (fun _ => by simp) _ 2 (by norm_num)

/-- Theorem 6 with every location censored (`U = ∅`), `n = 2`, `N = 3`. -/
example :
    condVarPos (∅ : Finset (Fin 3)) 2 (Grs (fun _ => (∅ : Finset (Fin 3))) ∅)
      = S2rs (fun _ => (∅ : Finset (Fin 3))) ∅ 2 / Ppos (∅ : Finset (Fin 3)) 2
        - (S1rs (fun _ => (∅ : Finset (Fin 3))) ∅ 2 / Ppos (∅ : Finset (Fin 3)) 2) ^ 2 :=
  rs_variance_G _ (fun _ => by simp) (fun p q h => by simp at h) _ 2 (by norm_num)

/-- Theorem 7 at `n_i = 1`, `n_j = 1`, `N = 2`. -/
example :
    condAvgPosCross (Finset.univ : Finset (Fin 2)) 1 1 (Gcr (fun _ => (∅ : Finset (Fin 2))) Finset.univ)
      = muCross (fun _ => (∅ : Finset (Fin 2))) Finset.univ 1 1 :=
  rs_expected_Gcross _ (fun _ => by simp) _ 1 1 (by norm_num) (by norm_num)

/-- Theorem 6 in vignette notation (pairs `p < q` in `Fin 3`), no censoring. -/
example :
    condVarPos (Finset.univ : Finset (Fin 3)) 2 (Grs (fun _ => (∅ : Finset (Fin 3))) Finset.univ)
      = S2V (fun _ => (∅ : Finset (Fin 3))) Finset.univ 2 / Ppos (Finset.univ : Finset (Fin 3)) 2
        - (S1V (fun _ => (∅ : Finset (Fin 3))) Finset.univ 2
            / Ppos (Finset.univ : Finset (Fin 3)) 2) ^ 2 :=
  rs_variance_G_vignette _ (fun _ => by simp) (fun p q h => by simp at h) _ 2 (by norm_num)

/-- Theorem 7 in vignette notation at `n_i = 1`, `n_j = 1`, `N = 2`. -/
example :
    condAvgPosCross (Finset.univ : Finset (Fin 2)) 1 1 (Gcr (fun _ => (∅ : Finset (Fin 2))) Finset.univ)
      = muV (fun _ => (∅ : Finset (Fin 2))) Finset.univ 1 1 :=
  rs_expected_Gcross_vignette _ (fun _ => by simp) _ 1 1 (by norm_num) (by norm_num)

end ReducedSampleBoundary