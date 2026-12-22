import PermFreeG

open Finset
open scoped BigOperators

/-!
# Exact conditional moments of the univariate reduced-sample G function

This file formalizes Theorems 5 and 6 of `vignettes/derivation-rs.Rmd`.

The marked set `S` is uniform over the `n`-subsets of the finite population `α`
(`N = Fintype.card α`), `U` is the set of survivors of the border correction
(`b_p > r`), `Y = |S ∩ U|`, and `Z` counts selected survivors with a selected
neighbour.  The estimator `G_rs = Z / Y` is only defined on `Y > 0`, so the
results are conditional on that event:

* `card_Y_eq`, `card_posSamples_div`: Lemma 1 (law of `Y`, `P(Y > 0)`);
* `card_rs`: the conditional split of Lemma 2 in counting form;
* `rs_expected_G`: **Theorem 5**, `E[G_rs | Y > 0] = S_1 / P_pos`;
* `rs_second_moment_G`, `rs_variance_G`: **Theorem 6**,
  `E[G_rs² | Y > 0] = S_2 / P_pos` and
  `Var(G_rs | Y > 0) = S_2 / P_pos - (S_1 / P_pos)²`.

Only irreflexivity of the neighbour relation is needed for the mean; the
second moment also uses symmetry (a neighbour pair is a hit pair).
-/

noncomputable section

namespace PermFreeG

variable {α : Type*} [Fintype α] [DecidableEq α]

omit [Fintype α] in
/-- Product counting: subsets of `P ∪ Q` (disjoint pools) whose two parts lie in
prescribed families. -/
lemma card_filter_split (P Q : Finset α) (hPQ : Disjoint P Q)
    (𝒯 𝒱 : Finset (Finset α)) (hT : ∀ t ∈ 𝒯, t ⊆ P) (hV : ∀ v ∈ 𝒱, v ⊆ Q) :
    ((P ∪ Q).powerset.filter (fun S => S ∩ P ∈ 𝒯 ∧ S ∩ Q ∈ 𝒱)).card
      = 𝒯.card * 𝒱.card := by
  rw [← Finset.card_product]
  have key : ∀ x ∈ 𝒯 ×ˢ 𝒱, (x.1 ∪ x.2) ∩ P = x.1 ∧ (x.1 ∪ x.2) ∩ Q = x.2 := by
    intro x hx
    obtain ⟨h1, h2⟩ := Finset.mem_product.mp hx
    constructor
    · ext y
      simp only [Finset.mem_inter, Finset.mem_union]
      constructor
      · rintro ⟨h | h, hp⟩
        · exact h
        · exact absurd (hV _ h2 h) (Finset.disjoint_left.mp hPQ hp)
      · intro h; exact ⟨Or.inl h, hT _ h1 h⟩
    · ext y
      simp only [Finset.mem_inter, Finset.mem_union]
      constructor
      · rintro ⟨h | h, hq⟩
        · exact absurd hq (Finset.disjoint_left.mp hPQ (hT _ h1 h))
        · exact h
      · intro h; exact ⟨Or.inr h, hV _ h2 h⟩
  refine Finset.card_bij' (fun S _ => (S ∩ P, S ∩ Q)) (fun x _ => x.1 ∪ x.2) ?_ ?_ ?_ ?_
  · intro S hS
    exact Finset.mem_product.mpr (Finset.mem_filter.mp hS).2
  · intro x hx
    obtain ⟨e1, e2⟩ := key x hx
    obtain ⟨h1, h2⟩ := Finset.mem_product.mp hx
    simp only [Finset.mem_filter, Finset.mem_powerset, e1, e2]
    exact ⟨Finset.union_subset_union (hT _ h1) (hV _ h2), h1, h2⟩
  · intro S hS
    have hsub : S ⊆ P ∪ Q := Finset.mem_powerset.mp (Finset.mem_filter.mp hS).1
    show S ∩ P ∪ S ∩ Q = S
    rw [← Finset.inter_union_distrib_left, Finset.inter_eq_left.mpr hsub]
  · intro x hx
    obtain ⟨e1, e2⟩ := key x hx
    exact Prod.ext e1 e2

/-- Survivor/censored split count for a uniform `n`-subset: `S` meets the
survivor pool `U` in exactly `k` points, contains the required set `R ⊆ U`,
and avoids the forbidden set `M`. -/
lemma card_rs (U R M : Finset α) (n k : ℕ) (hRU : R ⊆ U) (hRM : Disjoint R M)
    (hRk : R.card ≤ k) (hkn : k ≤ n) :
    ((samples α n).filter (fun S => (S ∩ U).card = k ∧ R ⊆ S ∧ Disjoint S M)).card
      = ((U \ M).card - R.card).choose (k - R.card)
          * ((Finset.univ \ U) \ M).card.choose (n - k) := by
  set P := U \ M with hP
  set Q := (Finset.univ \ U) \ M with hQ
  have hPQ : Disjoint P Q := by
    rw [Finset.disjoint_left]; intro x hx hx'
    simp [P, Q] at hx hx'; exact hx'.1 hx.1
  have hRP : R ⊆ P := by
    intro x hx
    simp only [P, Finset.mem_sdiff]
    exact ⟨hRU hx, Finset.disjoint_left.mp hRM hx⟩
  -- pointwise facts for subsets avoiding `M`
  have parts : ∀ S : Finset α, Disjoint S M →
      S ∩ P = S ∩ U ∧ S ∩ Q = S \ U ∧ S ⊆ P ∪ Q := by
    intro S hS
    have hx : ∀ x ∈ S, x ∉ M := fun x h => Finset.disjoint_left.mp hS h
    refine ⟨?_, ?_, ?_⟩
    · ext x; simp only [P, Finset.mem_inter, Finset.mem_sdiff]
      constructor
      · rintro ⟨h, h', _⟩; exact ⟨h, h'⟩
      · rintro ⟨h, h'⟩; exact ⟨h, h', hx x h⟩
    · ext x; simp only [Q, Finset.mem_inter, Finset.mem_sdiff, Finset.mem_univ, true_and]
      constructor
      · rintro ⟨h, h', _⟩; exact ⟨h, h'⟩
      · rintro ⟨h, h'⟩; exact ⟨h, h', hx x h⟩
    · intro x h
      simp only [P, Q, Finset.mem_union, Finset.mem_sdiff, Finset.mem_univ, true_and]
      by_cases hu : x ∈ U
      · exact Or.inl ⟨hu, hx x h⟩
      · exact Or.inr ⟨hu, hx x h⟩
  have disjOf : ∀ S : Finset α, S ⊆ P ∪ Q → Disjoint S M := by
    intro S hS
    rw [Finset.disjoint_left]; intro x hx hxM
    have := hS hx
    simp [P, Q] at this
    tauto
  have hEq : (samples α n).filter (fun S => (S ∩ U).card = k ∧ R ⊆ S ∧ Disjoint S M)
      = (P ∪ Q).powerset.filter (fun S => S ∩ P ∈ (P.powersetCard k).filter (fun t => R ⊆ t)
          ∧ S ∩ Q ∈ Q.powersetCard (n - k)) := by
    ext S
    simp only [samples, Finset.mem_filter, Finset.mem_powersetCard,
      Finset.subset_univ, true_and, Finset.mem_powerset]
    constructor
    · rintro ⟨hn, hk, hR, hM⟩
      obtain ⟨e1, e2, hsub⟩ := parts S hM
      have hc := Finset.card_sdiff_add_card_inter S U
      refine ⟨hsub, ⟨⟨Finset.inter_subset_right, ?_⟩, ?_⟩, Finset.inter_subset_right, ?_⟩
      · rw [e1]; exact hk
      · rw [e1]; exact Finset.subset_inter hR hRU
      · rw [e2]; omega
    · rintro ⟨hsub, ⟨⟨_, hTk⟩, hRT⟩, _, hVk⟩
      have hM := disjOf S hsub
      obtain ⟨e1, e2, _⟩ := parts S hM
      rw [e1] at hTk hRT
      rw [e2] at hVk
      have hc := Finset.card_sdiff_add_card_inter S U
      exact ⟨by omega, hTk, hRT.trans Finset.inter_subset_left, hM⟩
  rw [hEq, card_filter_split P Q hPQ _ _
    (fun t ht => (Finset.mem_powersetCard.mp (Finset.mem_filter.mp ht).1).1)
    (fun v hv => (Finset.mem_powersetCard.mp hv).1)]
  rw [Finset.card_filter_powersetCard_subset R P k hRP hRk, Finset.card_powersetCard]

/-! ## Reduced-sample statistic: definitions -/

/-- Number of selected survivors, `Y = |S ∩ U|`. -/
def Yrs (U S : Finset α) : ℕ := (S ∩ U).card

/-- Numerator `Z`: selected survivors that have a selected neighbour. -/
def Zrs (A : α → Finset α) (U S : Finset α) : ℝ := ∑ p ∈ U, X A p S

/-- The reduced-sample estimator `Z / Y`.  Lean's convention `x / 0 = 0` makes it
`0` when `Y = 0`; the theorems below condition on `Y > 0`. -/
def Grs (A : α → Finset α) (U S : Finset α) : ℝ := Zrs A U S / (Yrs U S : ℝ)

/-- Samples on which the estimator is defined (`Y > 0`). -/
def posSamples (U : Finset α) (n : ℕ) : Finset (Finset α) :=
  (samples α n).filter (fun S => 0 < Yrs U S)

/-- Conditional average over the uniform `n`-subsets given `Y > 0`. -/
def condAvgPos (U : Finset α) (n : ℕ) (f : Finset α → ℝ) : ℝ :=
  (∑ S ∈ posSamples U n, f S) / ((posSamples U n).card : ℝ)

/-- `P_k = P(Y = k) = C(s_u, k) C(C, n - k) / C(N, n)` with `C = N - s_u`. -/
def Pk (U : Finset α) (n k : ℕ) : ℝ :=
  ((U.card.choose k : ℝ) * ((Fintype.card α - U.card).choose (n - k) : ℝ)) /
    ((Fintype.card α).choose n : ℝ)

/-- `P_pos = P(Y > 0) = ∑_{k ≥ 1} P_k`. -/
def Ppos (U : Finset α) (n : ℕ) : ℝ := ∑ k ∈ Finset.Icc 1 n, Pk U n k

/-- Isolation probability `V_p(k) = T_{s_u-1,k-1}(a_p) T_{C,n-k}(c_p)` with
`a_p = |A_p ∩ U|` (surviving neighbours; `p ∉ A_p`) and `c_p = |A_p \ U|`. -/
def Vrs (A : α → Finset α) (U : Finset α) (n : ℕ) (p : α) (k : ℕ) : ℝ :=
  T (U.card - 1) (k - 1) (A p ∩ U).card *
    T (Fintype.card α - U.card) (n - k) (A p \ U).card

/-- `D(k) = E[Z | Y = k] = (k / s_u) ∑_{p ∈ U} (1 - V_p(k))`. -/
def Drs (A : α → Finset α) (U : Finset α) (n k : ℕ) : ℝ :=
  (k : ℝ) / (U.card : ℝ) * ∑ p ∈ U, (1 - Vrs A U n p k)

/-- `S_1 = ∑_{k ≥ 1} P_k D(k) / k`. -/
def S1rs (A : α → Finset α) (U : Finset α) (n : ℕ) : ℝ :=
  ∑ k ∈ Finset.Icc 1 n, Pk U n k * Drs A U n k / (k : ℝ)

/-! ## Reduced-sample statistic: counting lemmas -/

lemma card_univ_sdiff (U : Finset α) :
    ((Finset.univ : Finset α) \ U).card = Fintype.card α - U.card := by
  rw [Finset.card_sdiff_of_subset (Finset.subset_univ U), Finset.card_univ]

omit [Fintype α] in
lemma card_sdiff_eq (U M : Finset α) : (U \ M).card = U.card - (M ∩ U).card := by
  have h := Finset.card_sdiff_add_card_inter U M
  rw [Finset.inter_comm] at h
  omega

lemma card_compl_sdiff_eq (U M : Finset α) :
    (((Finset.univ : Finset α) \ U) \ M).card = Fintype.card α - U.card - (M \ U).card := by
  have h := Finset.card_sdiff_add_card_inter ((Finset.univ : Finset α) \ U) M
  have hE : ((Finset.univ : Finset α) \ U) ∩ M = M \ U := by
    ext x; simp only [Finset.mem_inter, Finset.mem_sdiff, Finset.mem_univ, true_and]; tauto
  rw [hE, card_univ_sdiff] at h
  omega

/-- `C(B, s) T_{B,s}(h) = C(B - h, s)`, with no side condition. -/
lemma choose_mul_T (B s h : ℕ) : (B.choose s : ℝ) * T B s h = ((B - h).choose s : ℝ) := by
  unfold T
  by_cases hc : B.choose s = 0
  · have hsB : B < s := Nat.choose_eq_zero_iff.mp hc
    have h0 : (B - h).choose s = 0 := Nat.choose_eq_zero_of_lt (by omega)
    simp [hc, h0]
  · have hc' : (B.choose s : ℝ) ≠ 0 := by exact_mod_cast hc
    field_simp

/-- **Lemma 1 (law of `Y`), counting form.** -/
lemma card_Y_eq (U : Finset α) (n k : ℕ) (hkn : k ≤ n) :
    ((samples α n).filter (fun S => Yrs U S = k)).card
      = U.card.choose k * (Fintype.card α - U.card).choose (n - k) := by
  have h := card_rs U ∅ ∅ n k (Finset.empty_subset _) (Finset.disjoint_empty_left _)
    (by simp) hkn
  have hEq : (samples α n).filter (fun S => Yrs U S = k)
      = (samples α n).filter (fun S => (S ∩ U).card = k ∧ ∅ ⊆ S ∧ Disjoint S ∅) := by
    apply Finset.filter_congr; intro S _; simp [Yrs]
  rw [hEq, h]
  simp [card_univ_sdiff]

lemma card_Y_eq_mem (U : Finset α) (n k : ℕ) (p : α) (hp : p ∈ U)
    (hk : 1 ≤ k) (hkn : k ≤ n) :
    ((samples α n).filter (fun S => Yrs U S = k ∧ p ∈ S)).card
      = (U.card - 1).choose (k - 1) * (Fintype.card α - U.card).choose (n - k) := by
  have h := card_rs U {p} ∅ n k (by simpa using hp) (Finset.disjoint_empty_right _)
    (by simpa using hk) hkn
  have hEq : (samples α n).filter (fun S => Yrs U S = k ∧ p ∈ S)
      = (samples α n).filter (fun S => (S ∩ U).card = k ∧ {p} ⊆ S ∧ Disjoint S ∅) := by
    apply Finset.filter_congr; intro S _; simp [Yrs]
  rw [hEq, h]
  simp [card_univ_sdiff]

lemma card_Y_eq_mem_disj (U M : Finset α) (n k : ℕ) (p : α) (hp : p ∈ U) (hpM : p ∉ M)
    (hk : 1 ≤ k) (hkn : k ≤ n) :
    ((samples α n).filter (fun S => Yrs U S = k ∧ p ∈ S ∧ Disjoint S M)).card
      = (U.card - (M ∩ U).card - 1).choose (k - 1)
          * (Fintype.card α - U.card - (M \ U).card).choose (n - k) := by
  have h := card_rs U {p} M n k (by simpa using hp) (by simpa using hpM)
    (by simpa using hk) hkn
  have hEq : (samples α n).filter (fun S => Yrs U S = k ∧ p ∈ S ∧ Disjoint S M)
      = (samples α n).filter (fun S => (S ∩ U).card = k ∧ {p} ⊆ S ∧ Disjoint S M) := by
    apply Finset.filter_congr; intro S _; simp [Yrs]
  rw [hEq, h, card_sdiff_eq, card_compl_sdiff_eq]
  simp

/-- Splitting a sum over `{Y > 0}` by the value of `Y`. -/
lemma sum_posSamples_fiber (U : Finset α) (n : ℕ) (f : Finset α → ℝ) :
    ∑ S ∈ posSamples U n, f S
      = ∑ k ∈ Finset.Icc 1 n, ∑ S ∈ (samples α n).filter (fun S => Yrs U S = k), f S := by
  rw [← Finset.sum_fiberwise_of_maps_to (g := Yrs U) (t := Finset.Icc 1 n)]
  · apply Finset.sum_congr rfl
    intro k hk
    have hk1 : 1 ≤ k := (Finset.mem_Icc.mp hk).1
    apply Finset.sum_congr _ (fun _ _ => rfl)
    ext S
    simp only [posSamples, Finset.mem_filter]
    constructor
    · rintro ⟨⟨h1, _⟩, h3⟩; exact ⟨h1, h3⟩
    · rintro ⟨h1, h3⟩; exact ⟨⟨h1, by omega⟩, h3⟩
  · intro S hS
    simp only [posSamples, samples, Finset.mem_filter, Finset.mem_powersetCard] at hS
    have hle : Yrs U S ≤ n := by
      unfold Yrs; rw [← hS.1.2]; exact Finset.card_le_card Finset.inter_subset_left
    exact Finset.mem_Icc.mpr ⟨hS.2, hle⟩

/-- **Lemma 1 (law of `Y`), `P(Y > 0)`.** -/
lemma card_posSamples_div (U : Finset α) (n : ℕ) :
    ((posSamples U n).card : ℝ) / ((Fintype.card α).choose n : ℝ) = Ppos U n := by
  have h := sum_posSamples_fiber U n (fun _ => (1 : ℝ))
  simp only [Finset.sum_const, nsmul_eq_mul, mul_one] at h
  rw [h, Finset.sum_div]
  unfold Ppos Pk
  apply Finset.sum_congr rfl
  intro k hk
  rw [card_Y_eq U n k (Finset.mem_Icc.mp hk).2]
  push_cast; ring

/-- Count of the fibre `{Y = k}` on which survivor `p` is a hit. -/
lemma sum_fiber_X (A : α → Finset α) (hirr : ∀ p, p ∉ A p) (U : Finset α)
    (n k : ℕ) (p : α) (hp : p ∈ U) (hk : 1 ≤ k) (hkn : k ≤ n) :
    (∑ S ∈ (samples α n).filter (fun S => Yrs U S = k), X A p S)
      = ((U.card - 1).choose (k - 1) : ℝ) * ((Fintype.card α - U.card).choose (n - k) : ℝ)
        - ((U.card - (A p ∩ U).card - 1).choose (k - 1) : ℝ)
          * ((Fintype.card α - U.card - (A p \ U).card).choose (n - k) : ℝ) := by
  unfold X
  rw [sum_ite_one, Finset.filter_filter]
  set F := (samples α n).filter (fun S => Yrs U S = k ∧ p ∈ S) with hF
  have h := Finset.card_filter_add_card_filter_not (s := F) (p := fun S => Disjoint S (A p))
  have h1 : F.filter (fun S => Disjoint S (A p))
      = (samples α n).filter (fun S => Yrs U S = k ∧ p ∈ S ∧ Disjoint S (A p)) := by
    rw [hF, Finset.filter_filter]; apply Finset.filter_congr; intro S _; tauto
  have h2 : F.filter (fun S => ¬ Disjoint S (A p))
      = (samples α n).filter (fun S => Yrs U S = k ∧ (p ∈ S ∧ ¬ Disjoint S (A p))) := by
    rw [hF, Finset.filter_filter]; apply Finset.filter_congr; intro S _; tauto
  rw [h1, h2, hF, card_Y_eq_mem_disj U (A p) n k p hp (hirr p) hk hkn,
    card_Y_eq_mem U n k p hp hk hkn] at h
  have h' := congrArg (Nat.cast : ℕ → ℝ) h
  push_cast at h'
  linarith

/-- The per-survivor, per-`k` identity behind Lemma 5. -/
lemma fiber_term (A : α → Finset α) (U : Finset α)
    (n k : ℕ) (p : α) (hp : p ∈ U) (hk : 1 ≤ k) (hnN : n ≤ Fintype.card α) :
    ((((U.card - 1).choose (k - 1) : ℝ) * ((Fintype.card α - U.card).choose (n - k) : ℝ)
        - ((U.card - (A p ∩ U).card - 1).choose (k - 1) : ℝ)
          * ((Fintype.card α - U.card - (A p \ U).card).choose (n - k) : ℝ)) / (k : ℝ))
        / ((Fintype.card α).choose n : ℝ)
      = Pk U n k * ((k : ℝ) / (U.card : ℝ) * (1 - Vrs A U n p k)) / (k : ℝ) := by
  have hu : 1 ≤ U.card := Finset.card_pos.mpr ⟨p, hp⟩
  have hCN : ((Fintype.card α).choose n : ℝ) ≠ 0 := by
    exact_mod_cast (Nat.choose_pos hnN).ne'
  have hkne : (k : ℝ) ≠ 0 := by exact_mod_cast (show k ≠ 0 by omega)
  have hune : (U.card : ℝ) ≠ 0 := by exact_mod_cast (show U.card ≠ 0 by omega)
  have hC1 : ((U.card - (A p ∩ U).card - 1).choose (k - 1) : ℝ)
      = ((U.card - 1).choose (k - 1) : ℝ) * T (U.card - 1) (k - 1) (A p ∩ U).card := by
    rw [choose_mul_T]
    congr 2
    omega
  have hC2 : ((Fintype.card α - U.card - (A p \ U).card).choose (n - k) : ℝ)
      = ((Fintype.card α - U.card).choose (n - k) : ℝ)
          * T (Fintype.card α - U.card) (n - k) (A p \ U).card := by
    rw [choose_mul_T]
  have hsucc : (U.card : ℝ) * ((U.card - 1).choose (k - 1) : ℝ)
      = (U.card.choose k : ℝ) * (k : ℝ) := by
    have h := Nat.add_one_mul_choose_eq (U.card - 1) (k - 1)
    have e1 : U.card - 1 + 1 = U.card := by omega
    have e2 : k - 1 + 1 = k := by omega
    rw [e1, e2] at h
    exact_mod_cast h
  rw [hC1, hC2]
  unfold Pk Vrs
  field_simp
  linear_combination (((Fintype.card α - U.card).choose (n - k) : ℝ) *
    (1 - T (U.card - 1) (k - 1) (A p ∩ U).card *
      T (Fintype.card α - U.card) (n - k) (A p \ U).card)) * hsucc

/-- **Theorem 5 (exact conditional mean of the reduced-sample G).**
`E[G_rs | Y > 0] = S_1 / P_pos` with `S_1 = ∑_{k ≥ 1} P_k D(k) / k`. -/
theorem rs_expected_G (A : α → Finset α) (hirr : ∀ p, p ∉ A p) (U : Finset α)
    (n : ℕ) (hnN : n ≤ Fintype.card α) :
    condAvgPos U n (Grs A U) = S1rs A U n / Ppos U n := by
  have hCN : ((Fintype.card α).choose n : ℝ) ≠ 0 := by
    exact_mod_cast (Nat.choose_pos hnN).ne'
  have hnum : (∑ S ∈ posSamples U n, Grs A U S) / ((Fintype.card α).choose n : ℝ)
      = S1rs A U n := by
    rw [sum_posSamples_fiber, Finset.sum_div]
    unfold S1rs
    apply Finset.sum_congr rfl
    intro k hk
    obtain ⟨hk1, hkn⟩ := Finset.mem_Icc.mp hk
    have hG : ∑ S ∈ (samples α n).filter (fun S => Yrs U S = k), Grs A U S
        = (∑ p ∈ U, ∑ S ∈ (samples α n).filter (fun S => Yrs U S = k), X A p S)
            / (k : ℝ) := by
      rw [Finset.sum_comm, Finset.sum_div]
      apply Finset.sum_congr rfl
      intro S hS
      have hY : Yrs U S = k := (Finset.mem_filter.mp hS).2
      simp [Grs, Zrs, hY]
    rw [hG]
    unfold Drs
    simp only [Finset.mul_sum, Finset.sum_div]
    apply Finset.sum_congr rfl
    intro p hp
    rw [← Finset.sum_div, ← Finset.sum_div, sum_fiber_X A hirr U n k p hp hk1 hkn]
    exact fiber_term A U n k p hp hk1 hnN
  unfold condAvgPos
  rw [← card_posSamples_div U n, ← hnum, div_div_div_cancel_right₀ hCN]

/-! ## Reduced-sample statistic: second moment -/

/-- `ρ(k) = k(k-1) / (s_u(s_u-1))`, the conditional pair-inclusion probability. -/
def rhoRs (U : Finset α) (k : ℕ) : ℝ :=
  (k : ℝ) * ((k : ℝ) - 1) / ((U.card : ℝ) * ((U.card : ℝ) - 1))

/-- Pair-fibre count `K(M) = C(s_u - |M ∩ U| - 2, k - 2) C(C - |M \ U|, n - k)`. -/
def Kc (U M : Finset α) (n k : ℕ) : ℝ :=
  ((U.card - (M ∩ U).card - 2).choose (k - 2) : ℝ) *
    ((Fintype.card α - U.card - (M \ U).card).choose (n - k) : ℝ)

/-- `f_p(k) = T_{s_u-2,k-2}(a_p) T_{C,n-k}(c_p)`. -/
def fRs (A : α → Finset α) (U : Finset α) (n : ℕ) (p : α) (k : ℕ) : ℝ :=
  T (U.card - 2) (k - 2) (A p ∩ U).card *
    T (Fintype.card α - U.card) (n - k) (A p \ U).card

/-- `g_{pq}(k) = T_{s_u-2,k-2}(X_{pq}) T_{C,n-k}(Y_{pq})` with
`X_{pq} = |(A_p ∪ A_q) ∩ U|` and `Y_{pq} = |(A_p ∪ A_q) \ U|`. -/
def gRs (A : α → Finset α) (U : Finset α) (n : ℕ) (p q : α) (k : ℕ) : ℝ :=
  T (U.card - 2) (k - 2) ((A p ∪ A q) ∩ U).card *
    T (Fintype.card α - U.card) (n - k) ((A p ∪ A q) \ U).card

/-- Conditional pair kernel `P(I_p I_q = 1 | p, q ∈ T, Y = k)` (Lemma 6). -/
def hRs (A : α → Finset α) (U : Finset α) (n : ℕ) (p q : α) (k : ℕ) : ℝ :=
  if q ∈ A p then 1 else 1 - fRs A U n p k - fRs A U n q k + gRs A U n p q k

/-- `A(k) = ∑_{p ∈ U} (s_u - 1 - a_p) f_p(k)`. -/
def Ark (A : α → Finset α) (U : Finset α) (n k : ℕ) : ℝ :=
  ∑ p ∈ U, ((U.card : ℝ) - 1 - ((A p ∩ U).card : ℝ)) * fRs A U n p k

/-- `W(k)`, the sum of `g_{pq}(k)` over unordered non-neighbour pairs of survivors,
written as half the sum over ordered pairs. -/
def Wrk (A : α → Finset α) (U : Finset α) (n k : ℕ) : ℝ :=
  (1 / 2) * ∑ p ∈ U, ∑ q ∈ U.filter (fun q => q ≠ p ∧ q ∉ A p), gRs A U n p q k

/-- `E_1 = ∑_{k ≥ 1} P_k / k`. -/
def E1rs (U : Finset α) (n : ℕ) : ℝ := ∑ k ∈ Finset.Icc 1 n, Pk U n k / (k : ℝ)

/-- `S_{2a} = ∑_{k ≥ 1} P_k D(k) / k²`. -/
def S2a (A : α → Finset α) (U : Finset α) (n : ℕ) : ℝ :=
  ∑ k ∈ Finset.Icc 1 n, Pk U n k * Drs A U n k / (k : ℝ) ^ 2

/-- `S_{2b} = ∑_{k ≥ 1} P_k (k-1)/k A(k)`. -/
def S2b (A : α → Finset α) (U : Finset α) (n : ℕ) : ℝ :=
  ∑ k ∈ Finset.Icc 1 n, Pk U n k * (((k : ℝ) - 1) / (k : ℝ)) * Ark A U n k

/-- `W_tot = ∑_{k ≥ 1} P_k (k-1)/k W(k)`. -/
def Wtot (A : α → Finset α) (U : Finset α) (n : ℕ) : ℝ :=
  ∑ k ∈ Finset.Icc 1 n, Pk U n k * (((k : ℝ) - 1) / (k : ℝ)) * Wrk A U n k

/-- `S_2 = S_{2a} + (P_pos - E_1) - 2 S_{2b}/(s_u(s_u-1)) + 2 W_tot/(s_u(s_u-1))`. -/
def S2rs (A : α → Finset α) (U : Finset α) (n : ℕ) : ℝ :=
  S2a A U n + (Ppos U n - E1rs U n)
    - 2 * S2b A U n / ((U.card : ℝ) * ((U.card : ℝ) - 1))
    + 2 * Wtot A U n / ((U.card : ℝ) * ((U.card : ℝ) - 1))

lemma card_Y_eq_pair_disj (U M : Finset α) (n k : ℕ) (p q : α) (hp : p ∈ U) (hq : q ∈ U)
    (hpq : p ≠ q) (hpM : p ∉ M) (hqM : q ∉ M) (hk : 2 ≤ k) (hkn : k ≤ n) :
    ((samples α n).filter (fun S => Yrs U S = k ∧ p ∈ S ∧ q ∈ S ∧ Disjoint S M)).card
      = (U.card - (M ∩ U).card - 2).choose (k - 2)
          * (Fintype.card α - U.card - (M \ U).card).choose (n - k) := by
  have hR : ({p, q} : Finset α).card = 2 := Finset.card_pair hpq
  have h := card_rs U {p, q} M n k
    (Finset.insert_subset_iff.mpr ⟨hp, Finset.singleton_subset_iff.mpr hq⟩)
    (by rw [Finset.disjoint_insert_left, Finset.disjoint_singleton_left]; exact ⟨hpM, hqM⟩)
    (by rw [hR]; exact hk) hkn
  have hEq : (samples α n).filter (fun S => Yrs U S = k ∧ p ∈ S ∧ q ∈ S ∧ Disjoint S M)
      = (samples α n).filter (fun S => (S ∩ U).card = k ∧ {p, q} ⊆ S ∧ Disjoint S M) := by
    apply Finset.filter_congr; intro S _
    simp only [Yrs, Finset.insert_subset_iff, Finset.singleton_subset_iff, and_assoc]
  rw [hEq, h, hR, card_sdiff_eq, card_compl_sdiff_eq]

lemma card_Y_one_pair (U M : Finset α) (n : ℕ) (p q : α) (hp : p ∈ U) (hq : q ∈ U)
    (hpq : p ≠ q) :
    ((samples α n).filter (fun S => Yrs U S = 1 ∧ p ∈ S ∧ q ∈ S ∧ Disjoint S M)).card
      = 0 := by
  rw [Finset.card_eq_zero, Finset.filter_eq_empty_iff]
  rintro S _ ⟨hY, hpS, hqS, _⟩
  have hsub : ({p, q} : Finset α) ⊆ S ∩ U :=
    Finset.insert_subset_iff.mpr ⟨Finset.mem_inter.mpr ⟨hpS, hp⟩,
      Finset.singleton_subset_iff.mpr (Finset.mem_inter.mpr ⟨hqS, hq⟩)⟩
  have hle := Finset.card_le_card hsub
  rw [Finset.card_pair hpq] at hle
  unfold Yrs at hY
  omega

/-- Pair-fibre sum, `k ≥ 2`, by inclusion--exclusion (Lemma 6, counting form). -/
lemma sum_fiber_XX (A : α → Finset α) (hirr : ∀ p, p ∉ A p)
    (hsym : ∀ p q, q ∈ A p → p ∈ A q) (U : Finset α) (n k : ℕ) (p q : α)
    (hp : p ∈ U) (hq : q ∈ U) (hpq : p ≠ q) (hk : 2 ≤ k) (hkn : k ≤ n) :
    (∑ S ∈ (samples α n).filter (fun S => Yrs U S = k), X A p S * X A q S)
      = if q ∈ A p then Kc U ∅ n k
        else Kc U ∅ n k - Kc U (A p) n k - Kc U (A q) n k + Kc U (A p ∪ A q) n k := by
  have hK : ∀ M : Finset α, p ∉ M → q ∉ M →
      ((((samples α n).filter
        (fun S => Yrs U S = k ∧ p ∈ S ∧ q ∈ S ∧ Disjoint S M)).card : ℕ) : ℝ)
        = Kc U M n k := by
    intro M hpM hqM
    unfold Kc
    rw [card_Y_eq_pair_disj U M n k p q hp hq hpq hpM hqM hk hkn]
    push_cast; ring
  have hK0 : ((((samples α n).filter (fun S => Yrs U S = k ∧ p ∈ S ∧ q ∈ S)).card : ℕ) : ℝ)
      = Kc U ∅ n k := by
    rw [← hK ∅ (by simp) (by simp)]
    congr 2
    apply Finset.filter_congr; intro S _; simp
  simp_rw [X_mul_X_eq]
  rw [sum_ite_one, Finset.filter_filter]
  split_ifs with hqA
  · rw [← hK0]
    congr 2
    apply Finset.filter_congr; intro S _
    constructor
    · rintro ⟨h1, h2, h3, _⟩; exact ⟨h1, h2, h3⟩
    · rintro ⟨h1, h2, h3⟩
      exact ⟨h1, h2, h3, Finset.not_disjoint_iff.mpr ⟨q, h3, hqA⟩,
        Finset.not_disjoint_iff.mpr ⟨p, h2, hsym p q hqA⟩⟩
  · have hpAq : p ∉ A q := fun h => hqA (hsym q p h)
    set s := (samples α n).filter (fun S => Yrs U S = k ∧ p ∈ S ∧ q ∈ S) with hs
    have e0 : (samples α n).filter (fun S => Yrs U S = k ∧ p ∈ S ∧ q ∈ S ∧
        ¬ Disjoint S (A p) ∧ ¬ Disjoint S (A q))
        = s.filter (fun S => ¬ Disjoint S (A p) ∧ ¬ Disjoint S (A q)) := by
      rw [hs, Finset.filter_filter]; apply Finset.filter_congr; intro S _; tauto
    have e1 : s.filter (fun S => Disjoint S (A p))
        = (samples α n).filter (fun S => Yrs U S = k ∧ p ∈ S ∧ q ∈ S ∧ Disjoint S (A p)) := by
      rw [hs, Finset.filter_filter]; apply Finset.filter_congr; intro S _; tauto
    have e2 : s.filter (fun S => Disjoint S (A q))
        = (samples α n).filter (fun S => Yrs U S = k ∧ p ∈ S ∧ q ∈ S ∧ Disjoint S (A q)) := by
      rw [hs, Finset.filter_filter]; apply Finset.filter_congr; intro S _; tauto
    have e3 : s.filter (fun S => Disjoint S (A p) ∧ Disjoint S (A q))
        = (samples α n).filter
            (fun S => Yrs U S = k ∧ p ∈ S ∧ q ∈ S ∧ Disjoint S (A p ∪ A q)) := by
      rw [hs, Finset.filter_filter]; apply Finset.filter_congr; intro S _
      rw [Finset.disjoint_union_right]; tauto
    rw [e0, card_filter_not_and_not_cast, e1, e2, e3, hK0,
      hK (A p) (hirr p) hqA, hK (A q) hpAq (hirr q),
      hK (A p ∪ A q) (by simp [hirr p, hpAq]) (by simp [hqA, hirr q])]

lemma Kc_empty_div (U : Finset α) (n k : ℕ) (hu : 2 ≤ U.card) (hk : 2 ≤ k)
    (hnN : n ≤ Fintype.card α) :
    Kc U ∅ n k / ((Fintype.card α).choose n : ℝ) = Pk U n k * rhoRs U k := by
  have hCN : ((Fintype.card α).choose n : ℝ) ≠ 0 := by
    exact_mod_cast (Nat.choose_pos hnN).ne'
  have h1 : (U.card : ℝ) * ((U.card - 1).choose (k - 1) : ℝ)
      = (U.card.choose k : ℝ) * (k : ℝ) := by
    have h := Nat.add_one_mul_choose_eq (U.card - 1) (k - 1)
    have e1 : U.card - 1 + 1 = U.card := by omega
    have e2 : k - 1 + 1 = k := by omega
    rw [e1, e2] at h
    exact_mod_cast h
  have h2 : ((U.card : ℝ) - 1) * ((U.card - 2).choose (k - 2) : ℝ)
      = ((U.card - 1).choose (k - 1) : ℝ) * ((k : ℝ) - 1) := by
    have h := Nat.add_one_mul_choose_eq (U.card - 2) (k - 2)
    have e1 : U.card - 2 + 1 = U.card - 1 := by omega
    have e2 : k - 2 + 1 = k - 1 := by omega
    rw [e1, e2] at h
    have hc : ((U.card - 1 : ℕ) : ℝ) = (U.card : ℝ) - 1 := by
      rw [Nat.cast_sub (by omega)]; simp
    have hk' : ((k - 1 : ℕ) : ℝ) = (k : ℝ) - 1 := by
      rw [Nat.cast_sub (by omega)]; simp
    have h' : (((U.card - 1 : ℕ) : ℝ)) * ((U.card - 2).choose (k - 2) : ℝ)
        = ((U.card - 1).choose (k - 1) : ℝ) * ((k - 1 : ℕ) : ℝ) := by exact_mod_cast h
    rw [hc, hk'] at h'
    exact h'
  have hune : (U.card : ℝ) ≠ 0 := by exact_mod_cast (show U.card ≠ 0 by omega)
  have hu1 : (U.card : ℝ) - 1 ≠ 0 := by
    have : (2 : ℝ) ≤ U.card := by exact_mod_cast hu
    linarith
  unfold Kc Pk rhoRs
  simp only [Finset.empty_inter, Finset.card_empty, Finset.empty_sdiff, Nat.sub_zero]
  field_simp
  linear_combination ((Fintype.card α - U.card).choose (n - k) : ℝ) *
    ((U.card : ℝ) * h2 + ((k : ℝ) - 1) * h1)

lemma Kc_eq (U M : Finset α) (n k : ℕ) :
    Kc U M n k = Kc U ∅ n k * (T (U.card - 2) (k - 2) (M ∩ U).card *
      T (Fintype.card α - U.card) (n - k) (M \ U).card) := by
  unfold Kc
  simp only [Finset.empty_inter, Finset.card_empty, Finset.empty_sdiff, Nat.sub_zero]
  have e : U.card - (M ∩ U).card - 2 = U.card - 2 - (M ∩ U).card := by omega
  rw [e, ← choose_mul_T (U.card - 2) (k - 2) (M ∩ U).card,
    ← choose_mul_T (Fintype.card α - U.card) (n - k) (M \ U).card]
  ring

/-- **Lemma 6/7 per pair:** the pair-fibre average equals `P_k ρ(k) h_{pq}(k)`. -/
lemma pair_fiber_div (A : α → Finset α) (hirr : ∀ p, p ∉ A p)
    (hsym : ∀ p q, q ∈ A p → p ∈ A q) (U : Finset α) (n k : ℕ) (p q : α)
    (hp : p ∈ U) (hq : q ∈ U) (hpq : p ≠ q) (hk : 1 ≤ k) (hkn : k ≤ n)
    (hnN : n ≤ Fintype.card α) :
    (∑ S ∈ (samples α n).filter (fun S => Yrs U S = k), X A p S * X A q S)
        / ((Fintype.card α).choose n : ℝ)
      = Pk U n k * rhoRs U k * hRs A U n p q k := by
  rcases Nat.lt_or_ge k 2 with hk1 | hk2
  · have hk1' : k = 1 := by omega
    subst hk1'
    have hzero : (∑ S ∈ (samples α n).filter (fun S => Yrs U S = 1), X A p S * X A q S) = 0 := by
      apply Finset.sum_eq_zero
      intro S hS
      have hY : Yrs U S = 1 := (Finset.mem_filter.mp hS).2
      rw [X_mul_X_eq]
      split_ifs with h
      · exfalso
        have hsub : ({p, q} : Finset α) ⊆ S ∩ U :=
          Finset.insert_subset_iff.mpr ⟨Finset.mem_inter.mpr ⟨h.1, hp⟩,
            Finset.singleton_subset_iff.mpr (Finset.mem_inter.mpr ⟨h.2.1, hq⟩)⟩
        have hle := Finset.card_le_card hsub
        rw [Finset.card_pair hpq] at hle
        unfold Yrs at hY
        omega
      · rfl
    rw [hzero]
    simp [rhoRs]
  · have hu : 2 ≤ U.card := by
      have hsub : ({p, q} : Finset α) ⊆ U :=
        Finset.insert_subset_iff.mpr ⟨hp, Finset.singleton_subset_iff.mpr hq⟩
      have := Finset.card_le_card hsub
      rwa [Finset.card_pair hpq] at this
    rw [sum_fiber_XX A hirr hsym U n k p q hp hq hpq hk2 hkn]
    unfold hRs fRs gRs
    split_ifs with hqA
    · rw [Kc_empty_div U n k hu hk2 hnN]; ring
    · rw [add_div, sub_div, sub_div, Kc_eq U (A p), Kc_eq U (A q), Kc_eq U (A p ∪ A q)]
      simp only [mul_div_right_comm _ _ ((Fintype.card α).choose n : ℝ)]
      rw [Kc_empty_div U n k hu hk2 hnN]
      ring

omit [Fintype α] in
/-- Number of non-neighbour survivors of `p`: `s_u - 1 - a_p`. -/
lemma card_nonneighbours (A : α → Finset α) (hirr : ∀ p, p ∉ A p) (U : Finset α)
    (p : α) (hp : p ∈ U) :
    (((U.filter (fun q => q ≠ p ∧ q ∉ A p)).card : ℕ) : ℝ)
      = (U.card : ℝ) - 1 - ((A p ∩ U).card : ℝ) := by
  have h := Finset.card_filter_add_card_filter_not (s := U.erase p) (p := fun q => q ∈ A p)
  have e1 : (U.erase p).filter (fun q => q ∈ A p) = A p ∩ U := by
    ext q; simp only [Finset.mem_filter, Finset.mem_erase, Finset.mem_inter]
    constructor
    · rintro ⟨⟨_, h2⟩, h3⟩; exact ⟨h3, h2⟩
    · rintro ⟨h3, h2⟩
      exact ⟨⟨fun h => hirr p (h ▸ h3), h2⟩, h3⟩
  have e2 : (U.erase p).filter (fun q => ¬ q ∈ A p) = U.filter (fun q => q ≠ p ∧ q ∉ A p) := by
    ext q; simp only [Finset.mem_filter, Finset.mem_erase]; tauto
  rw [e1, e2, Finset.card_erase_of_mem hp] at h
  have hu : 1 ≤ U.card := Finset.card_pos.mpr ⟨p, hp⟩
  have h' : ((A p ∩ U).card : ℝ) + ((U.filter (fun q => q ≠ p ∧ q ∉ A p)).card : ℝ)
      = ((U.card - 1 : ℕ) : ℝ) := by exact_mod_cast h
  rw [Nat.cast_sub hu] at h'
  push_cast at h'
  linarith

/-- `∑_{p ≠ q ∈ U} h_{pq}(k) = s_u(s_u-1) - 2A(k) + 2W(k)` (proof of Lemma 7). -/
lemma sum_hRs (A : α → Finset α) (hirr : ∀ p, p ∉ A p)
    (hsym : ∀ p q, q ∈ A p → p ∈ A q) (U : Finset α) (n k : ℕ) :
    ∑ p ∈ U, ∑ q ∈ U.erase p, hRs A U n p q k
      = (U.card : ℝ) * ((U.card : ℝ) - 1) - 2 * Ark A U n k + 2 * Wrk A U n k := by
  set NN : α → Finset α := fun p => U.filter (fun q => q ≠ p ∧ q ∉ A p) with hNN
  have hrow : ∀ p ∈ U, ∑ q ∈ U.erase p, hRs A U n p q k
      = ((U.card : ℝ) - 1)
        - ∑ q ∈ NN p, (fRs A U n p k + fRs A U n q k - gRs A U n p q k) := by
    intro p hp
    have hu : 1 ≤ U.card := Finset.card_pos.mpr ⟨p, hp⟩
    have hsplit : ∀ q, hRs A U n p q k
        = 1 - (if q ∉ A p then fRs A U n p k + fRs A U n q k - gRs A U n p q k else 0) := by
      intro q; unfold hRs; split_ifs <;> ring
    simp_rw [hsplit]
    rw [Finset.sum_sub_distrib, ← Finset.sum_filter]
    have hf : (U.erase p).filter (fun q => q ∉ A p) = NN p := by
      ext q; simp only [hNN, Finset.mem_filter, Finset.mem_erase]; tauto
    rw [hf, Finset.sum_const, Finset.card_erase_of_mem hp, nsmul_eq_mul, Nat.cast_sub hu]
    push_cast; ring
  rw [Finset.sum_congr rfl hrow, Finset.sum_sub_distrib]
  have hconst : ∑ p ∈ U, ((U.card : ℝ) - 1) = (U.card : ℝ) * ((U.card : ℝ) - 1) := by
    rw [Finset.sum_const, nsmul_eq_mul]
  have hfp : ∑ p ∈ U, ∑ q ∈ NN p, fRs A U n p k = Ark A U n k := by
    unfold Ark
    apply Finset.sum_congr rfl; intro p hp
    rw [Finset.sum_const, nsmul_eq_mul, hNN]
    simp only
    rw [card_nonneighbours A hirr U p hp]
  have hswap : ∑ p ∈ U, ∑ q ∈ NN p, fRs A U n q k = ∑ q ∈ U, ∑ p ∈ NN q, fRs A U n q k := by
    apply Finset.sum_comm'
    intro p q
    simp only [hNN, Finset.mem_filter]
    constructor
    · rintro ⟨hp, hq, hne, hn⟩
      exact ⟨⟨hp, fun h => hne h.symm, fun h => hn (hsym q p h)⟩, hq⟩
    · rintro ⟨⟨hp, hne, hn⟩, hq⟩
      exact ⟨hp, hq, fun h => hne h.symm, fun h => hn (hsym p q h)⟩
  have hW : ∑ p ∈ U, ∑ q ∈ NN p, gRs A U n p q k = 2 * Wrk A U n k := by
    unfold Wrk; rw [hNN]; ring
  have hin : ∑ p ∈ U, ∑ q ∈ NN p, (fRs A U n p k + fRs A U n q k - gRs A U n p q k)
      = ∑ p ∈ U, ∑ q ∈ NN p, fRs A U n p k + ∑ p ∈ U, ∑ q ∈ NN p, fRs A U n q k
        - ∑ p ∈ U, ∑ q ∈ NN p, gRs A U n p q k := by
    simp only [Finset.sum_add_distrib, Finset.sum_sub_distrib]
  rw [hconst, hin, hfp, hswap, hfp, hW]
  ring

omit [Fintype α] in
lemma sq_sum_idem (U : Finset α) (g : α → ℝ) (hg : ∀ p, g p * g p = g p) :
    (∑ p ∈ U, g p) ^ 2 = ∑ p ∈ U, g p + ∑ p ∈ U, ∑ q ∈ U.erase p, g p * g q := by
  rw [sq, Finset.sum_mul_sum, ← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro p hp
  rw [← Finset.add_sum_erase U _ hp, hg]

lemma fiber_X_div (A : α → Finset α) (hirr : ∀ p, p ∉ A p) (U : Finset α)
    (n k : ℕ) (p : α) (hp : p ∈ U) (hk : 1 ≤ k) (hkn : k ≤ n) (hnN : n ≤ Fintype.card α) :
    (∑ S ∈ (samples α n).filter (fun S => Yrs U S = k), X A p S)
        / ((Fintype.card α).choose n : ℝ)
      = Pk U n k * ((k : ℝ) / (U.card : ℝ) * (1 - Vrs A U n p k)) := by
  have h := fiber_term A U n k p hp hk hnN
  rw [← sum_fiber_X A hirr U n k p hp hk hkn] at h
  have hkne : (k : ℝ) ≠ 0 := by exact_mod_cast (show k ≠ 0 by omega)
  have hCN : ((Fintype.card α).choose n : ℝ) ≠ 0 := by
    exact_mod_cast (Nat.choose_pos hnN).ne'
  field_simp at h ⊢
  linarith

omit [DecidableEq α] in
/-- The per-`k` algebra turning `P_k [D(k) + ρ(k) B(k)] / k²` into the terms of `S_2`. -/
lemma term_alg (U : Finset α) (n k : ℕ) (hk : 1 ≤ k) (D Ar W : ℝ) :
    (Pk U n k * D + Pk U n k * rhoRs U k *
        ((U.card : ℝ) * ((U.card : ℝ) - 1) - 2 * Ar + 2 * W)) / (k : ℝ) ^ 2
      = Pk U n k * D / (k : ℝ) ^ 2 + (Pk U n k - Pk U n k / (k : ℝ))
        - 2 * (Pk U n k * (((k : ℝ) - 1) / (k : ℝ)) * Ar) /
            ((U.card : ℝ) * ((U.card : ℝ) - 1))
        + 2 * (Pk U n k * (((k : ℝ) - 1) / (k : ℝ)) * W) /
            ((U.card : ℝ) * ((U.card : ℝ) - 1)) := by
  have hkne : (k : ℝ) ≠ 0 := by exact_mod_cast (show k ≠ 0 by omega)
  rcases Nat.lt_or_ge U.card 2 with hu | hu
  · rcases Nat.lt_or_ge k 2 with hk2 | hk2
    · have : k = 1 := by omega
      subst this
      simp [rhoRs]
    · have h0 : U.card.choose k = 0 := Nat.choose_eq_zero_of_lt (by omega)
      simp [Pk, h0]
  · have hune : (U.card : ℝ) ≠ 0 := by exact_mod_cast (show U.card ≠ 0 by omega)
    have hu1 : (U.card : ℝ) - 1 ≠ 0 := by
      have : (2 : ℝ) ≤ U.card := by exact_mod_cast hu
      linarith
    unfold rhoRs
    field_simp
    ring

lemma S2rs_eq_sum (A : α → Finset α) (U : Finset α) (n : ℕ) :
    S2rs A U n = ∑ k ∈ Finset.Icc 1 n,
      (Pk U n k * Drs A U n k / (k : ℝ) ^ 2 + (Pk U n k - Pk U n k / (k : ℝ))
        - 2 * (Pk U n k * (((k : ℝ) - 1) / (k : ℝ)) * Ark A U n k) /
            ((U.card : ℝ) * ((U.card : ℝ) - 1))
        + 2 * (Pk U n k * (((k : ℝ) - 1) / (k : ℝ)) * Wrk A U n k) /
            ((U.card : ℝ) * ((U.card : ℝ) - 1))) := by
  rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, Finset.sum_add_distrib,
    Finset.sum_sub_distrib, ← Finset.sum_div, ← Finset.sum_div, ← Finset.mul_sum,
    ← Finset.mul_sum]
  rfl

/-- **Theorem 6, second moment:** `E[G_rs² | Y > 0] = S_2 / P_pos`. -/
theorem rs_second_moment_G (A : α → Finset α) (hirr : ∀ p, p ∉ A p)
    (hsym : ∀ p q, q ∈ A p → p ∈ A q) (U : Finset α)
    (n : ℕ) (hnN : n ≤ Fintype.card α) :
    condAvgPos U n (fun S => Grs A U S ^ 2) = S2rs A U n / Ppos U n := by
  have hCN : ((Fintype.card α).choose n : ℝ) ≠ 0 := by
    exact_mod_cast (Nat.choose_pos hnN).ne'
  have hnum : (∑ S ∈ posSamples U n, Grs A U S ^ 2) / ((Fintype.card α).choose n : ℝ)
      = S2rs A U n := by
    rw [sum_posSamples_fiber, Finset.sum_div, S2rs_eq_sum]
    apply Finset.sum_congr rfl
    intro k hk
    obtain ⟨hk1, hkn⟩ := Finset.mem_Icc.mp hk
    set F := (samples α n).filter (fun S => Yrs U S = k) with hF
    have hpt : ∀ S ∈ F, Grs A U S ^ 2
        = (∑ p ∈ U, X A p S + ∑ p ∈ U, ∑ q ∈ U.erase p, X A p S * X A q S)
            / (k : ℝ) ^ 2 := by
      intro S hS
      have hY : Yrs U S = k := (Finset.mem_filter.mp hS).2
      simp only [Grs, Zrs, hY]
      rw [div_pow, sq_sum_idem U (fun p => X A p S) (fun p => X_sq A p S)]
    have h1 : ∑ S ∈ F, ∑ p ∈ U, X A p S = ∑ p ∈ U, ∑ S ∈ F, X A p S := Finset.sum_comm
    have h2 : ∑ S ∈ F, ∑ p ∈ U, ∑ q ∈ U.erase p, X A p S * X A q S
        = ∑ p ∈ U, ∑ q ∈ U.erase p, ∑ S ∈ F, X A p S * X A q S := by
      rw [Finset.sum_comm]
      apply Finset.sum_congr rfl; intro p _
      rw [Finset.sum_comm]
    have hsingle : (∑ p ∈ U, ∑ S ∈ F, X A p S) / ((Fintype.card α).choose n : ℝ)
        = Pk U n k * Drs A U n k := by
      rw [Finset.sum_div]
      unfold Drs
      rw [Finset.mul_sum, Finset.mul_sum]
      apply Finset.sum_congr rfl; intro p hp
      rw [fiber_X_div A hirr U n k p hp hk1 hkn hnN]
    have hpair : (∑ p ∈ U, ∑ q ∈ U.erase p, ∑ S ∈ F, X A p S * X A q S)
          / ((Fintype.card α).choose n : ℝ)
        = Pk U n k * rhoRs U k *
          ((U.card : ℝ) * ((U.card : ℝ) - 1) - 2 * Ark A U n k + 2 * Wrk A U n k) := by
      rw [← sum_hRs A hirr hsym U n k, Finset.mul_sum, Finset.sum_div]
      apply Finset.sum_congr rfl; intro p hp
      rw [Finset.mul_sum, Finset.sum_div]
      apply Finset.sum_congr rfl; intro q hq
      have hqp : q ≠ p := (Finset.mem_erase.mp hq).1
      exact pair_fiber_div A hirr hsym U n k p q hp (Finset.mem_erase.mp hq).2
        (fun h => hqp h.symm) hk1 hkn hnN
    rw [Finset.sum_congr rfl hpt, ← Finset.sum_div, Finset.sum_add_distrib, h1, h2,
      div_right_comm, add_div, hsingle, hpair]
    exact term_alg U n k hk1 _ _ _
  unfold condAvgPos
  rw [← card_posSamples_div U n, ← hnum, div_div_div_cancel_right₀ hCN]

/-- Conditional variance given `Y > 0`. -/
def condVarPos (U : Finset α) (n : ℕ) (f : Finset α → ℝ) : ℝ :=
  condAvgPos U n (fun S => f S ^ 2) - (condAvgPos U n f) ^ 2

/-- **Theorem 6 (exact conditional variance of the reduced-sample G).**
`Var(G_rs | Y > 0) = S_2 / P_pos - (S_1 / P_pos)²`. -/
theorem rs_variance_G (A : α → Finset α) (hirr : ∀ p, p ∉ A p)
    (hsym : ∀ p q, q ∈ A p → p ∈ A q) (U : Finset α)
    (n : ℕ) (hnN : n ≤ Fintype.card α) :
    condVarPos U n (Grs A U) = S2rs A U n / Ppos U n - (S1rs A U n / Ppos U n) ^ 2 := by
  unfold condVarPos
  rw [rs_second_moment_G A hirr hsym U n hnN, rs_expected_G A hirr U n hnN]

end PermFreeG