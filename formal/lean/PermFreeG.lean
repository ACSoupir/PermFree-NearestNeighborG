import Mathlib

open Finset
open scoped BigOperators

/-!
# Exact mean and variance of the finite-population nearest-neighbour G function

This file formalizes Theorems 1 and 2 of
`vignettes/derivation-univariate.Rmd`.

The population `α` is a finite type of size `N`, the marked set `S` is
uniform over all `n`-element subsets, and `A p` is the fixed neighbour set
of `p` (symmetric and irreflexive).  The main results are
`expected_G` (the exact mean) and `variance_G` (the exact variance).
-/

noncomputable section

namespace PermFreeG

variable {α : Type*} [Fintype α] [DecidableEq α]

/-- The sample space: all `n`-element subsets of the finite population `α`. -/
def samples (α : Type*) [Fintype α] [DecidableEq α] (n : ℕ) : Finset (Finset α) :=
  Finset.powersetCard n (Finset.univ : Finset α)

/-- Uniform average over all `n`-subsets. -/
def unifAvg (n : ℕ) (f : Finset α → ℝ) : ℝ :=
  (∑ S ∈ samples α n, f S) / ((Fintype.card α).choose n : ℝ)

/-- Avoidance probability kernel `T_{B,s}(k) = C(B-k,s) / C(B,s)`. -/
def T (B s k : ℕ) : ℝ :=
  ((B - k).choose s : ℝ) / (B.choose s : ℝ)

lemma card_samples (n : ℕ) : (samples α n).card = (Fintype.card α).choose n := by
  simp [samples]

lemma sum_ite_one {β : Type*} (s : Finset β) (P : β → Prop) [DecidablePred P] :
    (∑ x ∈ s, (if P x then (1 : ℝ) else 0)) = ((s.filter P).card : ℝ) := by
  rw [← Finset.sum_filter]
  simp

lemma unifAvg_add (n : ℕ) (f g : Finset α → ℝ) :
    unifAvg (α := α) n (fun S => f S + g S) = unifAvg n f + unifAvg n g := by
  unfold unifAvg
  rw [Finset.sum_add_distrib, add_div]

lemma unifAvg_smul (n : ℕ) (c : ℝ) (f : Finset α → ℝ) :
    unifAvg (α := α) n (fun S => c * f S) = c * unifAvg n f := by
  unfold unifAvg
  rw [← Finset.mul_sum, mul_div_assoc]

lemma unifAvg_const (n : ℕ) (hnN : n ≤ Fintype.card α) (c : ℝ) :
    unifAvg (α := α) n (fun _ => c) = c := by
  unfold unifAvg
  rw [Finset.sum_const, nsmul_eq_mul, card_samples]
  have hpos : (((Fintype.card α).choose n : ℕ) : ℝ) ≠ 0 := by
    exact_mod_cast (Nat.choose_pos hnN).ne'
  field_simp [hpos]

lemma unifAvg_sum {ι : Type*} (n : ℕ) (s : Finset ι) (f : ι → Finset α → ℝ) :
    unifAvg (α := α) n (fun S => ∑ i ∈ s, f i S) = ∑ i ∈ s, unifAvg n (f i) := by
  unfold unifAvg
  rw [Finset.sum_comm]
  simp_rw [Finset.sum_div]

/-- Counting subsets that contain a required set `R` and avoid a forbidden set `M`. -/
lemma card_required_disjoint (n : ℕ) (R M : Finset α)
    (hRM : Disjoint R M) (hRn : R.card ≤ n) :
    ((samples α n).filter (fun S => R ⊆ S ∧ Disjoint S M)).card
      = (Fintype.card α - M.card - R.card).choose (n - R.card) := by
  have hU : R ⊆ Finset.univ \ M := by
    intro x hx
    simp only [Finset.mem_sdiff, Finset.mem_univ, true_and]
    intro hxM
    exact Finset.disjoint_left.mp hRM hx hxM
  have hEq : (samples α n).filter (fun S => R ⊆ S ∧ Disjoint S M)
      = ((Finset.univ \ M).powersetCard n).filter (fun S => R ⊆ S) := by
    ext S
    simp [samples, Finset.mem_powersetCard, Finset.disjoint_left, Finset.subset_iff,
      and_comm, and_left_comm]
  rw [hEq, Finset.card_filter_powersetCard_subset R (Finset.univ \ M) n hU hRn]
  rw [Finset.card_sdiff_of_subset (Finset.subset_univ M), Finset.card_univ]


lemma card_contains (n : ℕ) (p : α) (hn : 1 ≤ n) :
    ((samples α n).filter (fun S => p ∈ S)).card
      = (Fintype.card α - 1).choose (n - 1) := by
  have h := card_required_disjoint n {p} ∅ (by simp) (by simpa using hn)
  have hEq : (samples α n).filter (fun S => ({p} : Finset α) ⊆ S ∧ Disjoint S ∅)
      = (samples α n).filter (fun S => p ∈ S) := by
    ext S; simp
  rw [← hEq, h]; simp

lemma card_contains_disjoint (n : ℕ) (p : α) (M : Finset α) (hpM : p ∉ M) (hn : 1 ≤ n) :
    ((samples α n).filter (fun S => p ∈ S ∧ Disjoint S M)).card
      = (Fintype.card α - M.card - 1).choose (n - 1) := by
  have hRM : Disjoint ({p} : Finset α) M := by
    rw [Finset.disjoint_left]
    intro x hx hxM
    rw [Finset.mem_singleton] at hx
    subst hx
    exact hpM hxM
  have h := card_required_disjoint n {p} M hRM (by simpa using hn)
  have hEq : (samples α n).filter (fun S => ({p} : Finset α) ⊆ S ∧ Disjoint S M)
      = (samples α n).filter (fun S => p ∈ S ∧ Disjoint S M) := by
    ext S; simp
  rw [← hEq, h]
  simp

/-- Indicator that a marked location `p` has a marked neighbour. -/
def X (A : α → Finset α) (p : α) (S : Finset α) : ℝ :=
  if p ∈ S ∧ ¬ Disjoint S (A p) then 1 else 0

lemma sum_X (A : α → Finset α) (p : α) (n : ℕ) :
    (∑ S ∈ samples α n, X A p S)
      = (((samples α n).filter (fun S => p ∈ S ∧ ¬ Disjoint S (A p))).card : ℝ) := by
  unfold X
  rw [sum_ite_one]

omit [DecidableEq α] in
lemma choose_pred_ratio (n : ℕ) (hn : 1 ≤ n) (hnN : n ≤ Fintype.card α) :
    ((((Fintype.card α - 1).choose (n - 1) : ℕ) : ℝ) / ((Fintype.card α).choose n : ℝ))
      = (n : ℝ) / (Fintype.card α : ℝ) := by
  have hNpos : 0 < Fintype.card α := by omega
  have h := Nat.add_one_mul_choose_eq (Fintype.card α - 1) (n - 1)
  have hNs : (Fintype.card α - 1) + 1 = Fintype.card α := Nat.sub_add_cancel hNpos
  have hns : (n - 1) + 1 = n := Nat.sub_add_cancel hn
  rw [hNs, hns] at h
  have hR : (Fintype.card α : ℝ) * ((Fintype.card α - 1).choose (n - 1) : ℝ)
      = ((Fintype.card α).choose n : ℝ) * (n : ℝ) := by exact_mod_cast h
  have hNne : (Fintype.card α : ℝ) ≠ 0 := by exact_mod_cast hNpos.ne'
  have hCne : (((Fintype.card α).choose n : ℕ) : ℝ) ≠ 0 := by
    exact_mod_cast (Nat.choose_pos hnN).ne'
  rw [div_eq_div_iff hCne hNne]
  linarith

lemma unifAvg_X (A : α → Finset α) (hirr : ∀ p, p ∉ A p)
    (n : ℕ) (hn : 1 ≤ n) (hnN : n ≤ Fintype.card α) (p : α) :
    unifAvg (α := α) n (X A p)
      = ((n : ℝ) / (Fintype.card α : ℝ)) *
          (1 - T (Fintype.card α - 1) (n - 1) (A p).card) := by
  let C := (samples α n).filter (fun S => p ∈ S)
  let D := (samples α n).filter (fun S => p ∈ S ∧ Disjoint S (A p))
  let E := (samples α n).filter (fun S => p ∈ S ∧ ¬ Disjoint S (A p))
  have hC : C.card = (Fintype.card α - 1).choose (n - 1) := card_contains n p hn
  have hD : D.card = (Fintype.card α - (A p).card - 1).choose (n - 1) :=
    card_contains_disjoint n p (A p) (hirr p) hn
  have hsplit : D.card + E.card = C.card := by
    have h := Finset.card_filter_add_card_filter_not (s := C)
      (p := fun S => Disjoint S (A p))
    have hDf : C.filter (fun S => Disjoint S (A p)) = D := by
      ext S; simp [C, D, Finset.filter_filter]
    have hEf : C.filter (fun S => ¬ Disjoint S (A p)) = E := by
      ext S; simp [C, E, Finset.filter_filter]
    rw [hDf, hEf] at h
    exact h
  have hEreal : ((E.card : ℕ) : ℝ) = ((C.card : ℕ) : ℝ) - ((D.card : ℕ) : ℝ) := by
    have h : ((D.card : ℕ) : ℝ) + ((E.card : ℕ) : ℝ) = ((C.card : ℕ) : ℝ) := by
      exact_mod_cast hsplit
    linarith
  have hDtop : Fintype.card α - (A p).card - 1 = Fintype.card α - 1 - (A p).card := by
    have hmN : (A p).card ≤ Fintype.card α := Finset.card_le_univ _
    omega
  have hCratio : (((C.card : ℕ) : ℝ) / ((Fintype.card α).choose n : ℝ))
      = (n : ℝ) / (Fintype.card α : ℝ) := by
    rw [hC]; exact choose_pred_ratio n hn hnN
  have hDratio : (((D.card : ℕ) : ℝ) / ((Fintype.card α).choose n : ℝ))
      = ((n : ℝ) / (Fintype.card α : ℝ)) *
          T (Fintype.card α - 1) (n - 1) (A p).card := by
    rw [hD, hDtop]
    unfold T
    have hNpos : 0 < Fintype.card α := by omega
    have hNne : (Fintype.card α : ℝ) ≠ 0 := by exact_mod_cast hNpos.ne'
    have hCne : (((Fintype.card α).choose n : ℕ) : ℝ) ≠ 0 := by
      exact_mod_cast (Nat.choose_pos hnN).ne'
    have ha : (((Fintype.card α - 1).choose (n - 1) : ℕ) : ℝ) ≠ 0 := by
      have hle : n - 1 ≤ Fintype.card α - 1 := by omega
      exact_mod_cast (Nat.choose_pos hle).ne'
    rw [← choose_pred_ratio n hn hnN]
    field_simp [hCne, ha]
  have hsum : unifAvg (α := α) n (X A p)
      = (((E.card : ℕ) : ℝ) / ((Fintype.card α).choose n : ℝ)) := by
    unfold unifAvg
    rw [sum_X]
  rw [hsum, hEreal, sub_div, hCratio, hDratio]
  ring

lemma choose_pred_ratio_nat (B s : ℕ) (hs : 1 ≤ s) (hsB : s ≤ B) :
    ((((B - 1).choose (s - 1) : ℕ) : ℝ) / ((B.choose s : ℕ) : ℝ))
      = (s : ℝ) / (B : ℝ) := by
  have hBpos : 0 < B := by omega
  have h := Nat.add_one_mul_choose_eq (B - 1) (s - 1)
  have hBs : (B - 1) + 1 = B := Nat.sub_add_cancel hBpos
  have hss : (s - 1) + 1 = s := Nat.sub_add_cancel hs
  rw [hBs, hss] at h
  have hR : (B : ℝ) * ((B - 1).choose (s - 1) : ℝ)
      = (B.choose s : ℝ) * (s : ℝ) := by exact_mod_cast h
  have hBne : (B : ℝ) ≠ 0 := by exact_mod_cast hBpos.ne'
  have hCne : ((B.choose s : ℕ) : ℝ) ≠ 0 := by
    exact_mod_cast (Nat.choose_pos hsB).ne'
  rw [div_eq_div_iff hCne hBne]
  linarith

def c2 (n : ℕ) : ℝ :=
  (n : ℝ) * ((n : ℝ) - 1) /
    ((Fintype.card α : ℝ) * ((Fintype.card α : ℝ) - 1))

omit [DecidableEq α] in
lemma choose_ratio_two (n : ℕ) (hn : 2 ≤ n) (hnN : n ≤ Fintype.card α) :
    ((((Fintype.card α - 2).choose (n - 2) : ℕ) : ℝ) /
      ((Fintype.card α).choose n : ℝ)) = c2 (α := α) n := by
  have h1 : (((Fintype.card α - 1).choose (n - 1) : ℕ) : ℝ) /
      ((Fintype.card α).choose n : ℝ) = (n : ℝ) / (Fintype.card α : ℝ) := by
    exact choose_pred_ratio_nat (Fintype.card α) n (by omega) hnN
  have hN1 : 0 < Fintype.card α := by omega
  have hN1ne : (Fintype.card α : ℝ) ≠ 0 := by exact_mod_cast hN1.ne'
  have hN2ne : ((Fintype.card α : ℝ) - 1) ≠ 0 := by
    have hN_ne_one : (Fintype.card α : ℝ) ≠ 1 := by
      have hnat : Fintype.card α ≠ 1 := by omega
      exact_mod_cast hnat
    intro hzero
    apply hN_ne_one
    linarith
  have hmid : (((Fintype.card α - 2).choose (n - 2) : ℕ) : ℝ) /
      (((Fintype.card α - 1).choose (n - 1) : ℕ) : ℝ)
      = ((n : ℝ) - 1) / ((Fintype.card α : ℝ) - 1) := by
    have h := choose_pred_ratio_nat (Fintype.card α - 1) (n - 1) (by omega) (by omega)
    have hB : Fintype.card α - 1 - 1 = Fintype.card α - 2 := by omega
    have hs : n - 1 - 1 = n - 2 := by omega
    have hBs : ((Fintype.card α - 1 : ℕ) : ℝ) = (Fintype.card α : ℝ) - 1 := by
      have : 1 ≤ Fintype.card α := by omega
      exact Nat.cast_sub this
    have hss : ((n - 1 : ℕ) : ℝ) = (n : ℝ) - 1 := by
      exact Nat.cast_sub (by omega : 1 ≤ n)
    rw [hB, hs] at h
    -- h has three casts; normalize B-1 and s-1 in RHS
    simpa [hBs, hss] using h
  have ha : (((Fintype.card α - 1).choose (n - 1) : ℕ) : ℝ) ≠ 0 := by
    have hle : n - 1 ≤ Fintype.card α - 1 := by omega
    exact_mod_cast (Nat.choose_pos hle).ne'
  have hprod : (((Fintype.card α - 2).choose (n - 2) : ℕ) : ℝ) /
      ((Fintype.card α).choose n : ℝ)
      = ((((Fintype.card α - 2).choose (n - 2) : ℕ) : ℝ) /
          (((Fintype.card α - 1).choose (n - 1) : ℕ) : ℝ)) *
        ((((Fintype.card α - 1).choose (n - 1) : ℕ) : ℝ) /
          ((Fintype.card α).choose n : ℝ)) := by
    field_simp [ha]
  rw [hprod, hmid, h1]
  unfold c2
  field_simp [hN1ne, hN2ne]

omit [DecidableEq α] in
lemma choose_ratio_two_T (n k : ℕ) (hn : 2 ≤ n) (hnN : n ≤ Fintype.card α) :
    ((((Fintype.card α - 2 - k).choose (n - 2) : ℕ) : ℝ) /
      ((Fintype.card α).choose n : ℝ))
      = c2 (α := α) n * T (Fintype.card α - 2) (n - 2) k := by
  have hbase := choose_ratio_two (α := α) n hn hnN
  have hle : n - 2 ≤ Fintype.card α - 2 := by omega
  have hbase_ne : (((Fintype.card α - 2).choose (n - 2) : ℕ) : ℝ) ≠ 0 := by
    exact_mod_cast (Nat.choose_pos hle).ne'
  rw [← hbase]
  unfold T
  field_simp [hbase_ne]

lemma card_filter_not_and_not_cast {β : Type*} [DecidableEq β] (s : Finset β)
    (P Q : β → Prop) [DecidablePred P] [DecidablePred Q] :
    ((s.filter (fun x => ¬ P x ∧ ¬ Q x)).card : ℝ)
      = (s.card : ℝ) - ((s.filter P).card : ℝ) - ((s.filter Q).card : ℝ)
        + ((s.filter (fun x => P x ∧ Q x)).card : ℝ) := by
  have hpart : ((s.filter (fun x => P x ∨ Q x)).card : ℝ)
      + ((s.filter (fun x => ¬ (P x ∨ Q x))).card : ℝ) = (s.card : ℝ) := by
    exact_mod_cast Finset.card_filter_add_card_filter_not (s := s)
      (p := fun x => P x ∨ Q x)
  have hnot : s.filter (fun x => ¬ (P x ∨ Q x))
      = s.filter (fun x => ¬ P x ∧ ¬ Q x) := by
    ext x; simp [not_or]
  have hunion : s.filter (fun x => P x ∨ Q x) = (s.filter P) ∪ (s.filter Q) := by
    ext x; simp only [Finset.mem_filter, Finset.mem_union]; tauto
  have hinter : (s.filter P) ∩ (s.filter Q) = s.filter (fun x => P x ∧ Q x) := by
    ext x; simp only [Finset.mem_inter, Finset.mem_filter]; tauto
  have hucard : ((s.filter (fun x => P x ∨ Q x)).card : ℝ)
      + ((s.filter (fun x => P x ∧ Q x)).card : ℝ)
      = ((s.filter P).card : ℝ) + ((s.filter Q).card : ℝ) := by
    rw [hunion, ← hinter]
    exact_mod_cast Finset.card_union_add_card_inter (s.filter P) (s.filter Q)
  rw [hnot] at hpart
  linarith

lemma unifAvg_univ_sum (n : ℕ) (f : α → Finset α → ℝ) :
    unifAvg (α := α) n (fun S => ∑ p : α, f p S) = ∑ p : α, unifAvg n (f p) := by
  unfold unifAvg
  rw [Finset.sum_comm]
  simp_rw [Finset.sum_div]

def G (A : α → Finset α) (n : ℕ) (S : Finset α) : ℝ :=
  (1 / (n : ℝ)) * ∑ p : α, X A p S

def e (A : α → Finset α) (n : ℕ) (p : α) : ℝ :=
  ((n : ℝ) / (Fintype.card α : ℝ)) *
    (1 - T (Fintype.card α - 1) (n - 1) (A p).card)

def pairKernel (A : α → Finset α) (n : ℕ) (p q : α) : ℝ :=
  if q ∈ A p then c2 (α := α) n
  else c2 (α := α) n *
    (1 - T (Fintype.card α - 2) (n - 2) (A p).card
       - T (Fintype.card α - 2) (n - 2) (A q).card
       + T (Fintype.card α - 2) (n - 2) (A p ∪ A q).card)

theorem expected_G (A : α → Finset α) (hirr : ∀ p, p ∉ A p)
    (n : ℕ) (hn : 1 ≤ n) (hnN : n ≤ Fintype.card α) :
    unifAvg (α := α) n (fun S => G A n S)
      = (1 / (Fintype.card α : ℝ)) *
          ∑ p : α, (1 - T (Fintype.card α - 1) (n - 1) (A p).card) := by
  have hG : (fun S => G A n S) =
      fun S => (1 / (n : ℝ)) * ∑ p : α, X A p S := by
    funext S; rfl
  rw [hG, unifAvg_smul, unifAvg_univ_sum]
  simp_rw [unifAvg_X A hirr n hn hnN]
  rw [← Finset.mul_sum]
  have hnne : (n : ℝ) ≠ 0 := by exact_mod_cast (show n ≠ 0 by omega)
  have hNne : (Fintype.card α : ℝ) ≠ 0 := by
    exact_mod_cast (show Fintype.card α ≠ 0 by omega)
  field_simp [hnne, hNne]

lemma card_pair_and_disjoint (n : ℕ) (p q : α) (M : Finset α)
    (hpq : p ≠ q) (hdisj : Disjoint ({p, q} : Finset α) M) (hn2 : 2 ≤ n) :
    ((samples α n).filter (fun S => p ∈ S ∧ q ∈ S ∧ Disjoint S M)).card
      = (Fintype.card α - M.card - 2).choose (n - 2) := by
  have hc : ({p, q} : Finset α).card = 2 := by
    simpa [Finset.card_pair_eq_two_iff] using hpq
  have h := card_required_disjoint n {p, q} M hdisj (by omega)
  rw [hc] at h
  have hEq : (samples α n).filter (fun S => ({p, q} : Finset α) ⊆ S ∧ Disjoint S M)
      = (samples α n).filter (fun S => p ∈ S ∧ q ∈ S ∧ Disjoint S M) := by
    ext S
    simp only [Finset.mem_filter]
    constructor
    · rintro ⟨hS, hsub, hd⟩
      exact ⟨hS, hsub (by simp), hsub (by simp), hd⟩
    · rintro ⟨hS, hpS, hqS, hd⟩
      refine ⟨hS, ?_, hd⟩
      intro x hx
      simp only [Finset.mem_insert, Finset.mem_singleton] at hx
      rcases hx with rfl | rfl
      · exact hpS
      · exact hqS
  rw [← hEq, h]

omit [Fintype α] in
lemma X_sq (A : α → Finset α) (p : α) (S : Finset α) :
    X A p S * X A p S = X A p S := by
  unfold X
  split_ifs <;> norm_num

omit [Fintype α] in
lemma X_mul_X_eq (A : α → Finset α) (p q : α) (S : Finset α) :
    X A p S * X A q S =
      if p ∈ S ∧ q ∈ S ∧ ¬ Disjoint S (A p) ∧ ¬ Disjoint S (A q)
        then (1 : ℝ) else 0 := by
  unfold X
  by_cases hp : p ∈ S <;> by_cases hqS : q ∈ S <;>
  by_cases hdp : Disjoint S (A p) <;> by_cases hdq : Disjoint S (A q) <;>
  simp [hp, hqS, hdp, hdq]

lemma unifAvg_X_mul_X (A : α → Finset α) (hirr : ∀ p, p ∉ A p)
    (hsym : ∀ p q, q ∈ A p → p ∈ A q)
    (n : ℕ) (hn2 : 2 ≤ n) (hnN : n ≤ Fintype.card α) {p q : α} (hpq : p ≠ q) :
    unifAvg (α := α) n (fun S => X A p S * X A q S)
      = pairKernel A n p q := by
  by_cases hq : q ∈ A p
  · have hXY : (fun S => X A p S * X A q S)
        = fun S => if p ∈ S ∧ q ∈ S then (1 : ℝ) else 0 := by
      funext S
      by_cases hpS : p ∈ S
      · by_cases hqS : q ∈ S
        · have hnd1 : ¬ Disjoint S (A p) := by
            intro hd
            exact (Finset.disjoint_left.mp hd) hqS hq
          have hpAq : p ∈ A q := hsym p q hq
          have hnd2 : ¬ Disjoint S (A q) := by
            intro hd
            exact (Finset.disjoint_left.mp hd) hpS hpAq
          simp [X, hpS, hqS, hnd1, hnd2]
        · have hXq : X A q S = 0 := by simp [X, hqS]
          simp [hpS, hqS, hXq]
      · have hXp : X A p S = 0 := by simp [X, hpS]
        simp [hpS, hXp]
    have hU : ((samples α n).filter (fun S => p ∈ S ∧ q ∈ S)).card
        = (Fintype.card α - 2).choose (n - 2) := by
      have h := card_pair_and_disjoint (α := α) n p q ∅ hpq (by simp) hn2
      have heq : (samples α n).filter (fun S => p ∈ S ∧ q ∈ S ∧ Disjoint S ∅)
          = (samples α n).filter (fun S => p ∈ S ∧ q ∈ S) := by
        ext S; simp
      rw [← heq, h]; simp
    have hsum : unifAvg (α := α) n (fun S => X A p S * X A q S)
        = ((((samples α n).filter (fun S => p ∈ S ∧ q ∈ S)).card : ℕ) : ℝ) /
            ((Fintype.card α).choose n : ℝ) := by
      unfold unifAvg
      rw [hXY, sum_ite_one]
    rw [hsum, hU]
    rw [choose_ratio_two (α := α) n hn2 hnN]
    simp [pairKernel, hq]
  · -- q is not a neighbour of p; use inclusion-exclusion
    have hpAq_not : p ∉ A q := by
      intro hp
      exact hq (hsym q p hp)
    have hXY : (fun S => X A p S * X A q S)
        = fun S => if p ∈ S ∧ q ∈ S ∧ ¬ Disjoint S (A p) ∧ ¬ Disjoint S (A q)
          then (1 : ℝ) else 0 := by
      funext S; exact X_mul_X_eq A p q S
    let U : Finset (Finset α) := (samples α n).filter (fun S => p ∈ S ∧ q ∈ S)
    let E2 : Finset (Finset α) :=
      U.filter (fun S => ¬ Disjoint S (A p) ∧ ¬ Disjoint S (A q))
    have hE2eq : E2 = (samples α n).filter
        (fun S => p ∈ S ∧ q ∈ S ∧ ¬ Disjoint S (A p) ∧ ¬ Disjoint S (A q)) := by
      ext S
      simp only [E2, U, Finset.mem_filter]
      tauto
    have hsum : unifAvg (α := α) n (fun S => X A p S * X A q S)
        = ((E2.card : ℕ) : ℝ) / ((Fintype.card α).choose n : ℝ) := by
      unfold unifAvg
      rw [hXY, sum_ite_one, ← hE2eq]
    -- counts for the inclusion-exclusion pieces
    have hdisjP : Disjoint ({p, q} : Finset α) (A p) := by
      rw [Finset.disjoint_left]
      intro x hx hxA
      simp only [Finset.mem_insert, Finset.mem_singleton] at hx
      rcases hx with hxp | hxq
      · rw [hxp] at hxA; exact hirr p hxA
      · rw [hxq] at hxA; exact hq hxA
    have hdisjQ : Disjoint ({p, q} : Finset α) (A q) := by
      rw [Finset.disjoint_left]
      intro x hx hxA
      simp only [Finset.mem_insert, Finset.mem_singleton] at hx
      rcases hx with hxp | hxq
      · rw [hxp] at hxA; exact hpAq_not hxA
      · rw [hxq] at hxA; exact hirr q hxA
    have hdisjU : Disjoint ({p, q} : Finset α) (A p ∪ A q) := by
      rw [Finset.disjoint_left]
      intro x hx hxu
      rw [Finset.mem_union] at hxu
      rcases hxu with hxp | hxq
      · exact Finset.disjoint_left.mp hdisjP hx hxp
      · exact Finset.disjoint_left.mp hdisjQ hx hxq
    have hU : U.card = (Fintype.card α - 2).choose (n - 2) := by
      have h := card_pair_and_disjoint (α := α) n p q ∅ hpq (by simp) hn2
      have heq : (samples α n).filter (fun S => p ∈ S ∧ q ∈ S ∧ Disjoint S ∅) = U := by
        ext S; simp [U]
      rw [← heq, h]; simp
    have hP_eq : U.filter (fun S => Disjoint S (A p))
        = (samples α n).filter (fun S => p ∈ S ∧ q ∈ S ∧ Disjoint S (A p)) := by
      ext S; simp only [U, Finset.mem_filter]; tauto
    have hP : (U.filter (fun S => Disjoint S (A p))).card
        = (Fintype.card α - (A p).card - 2).choose (n - 2) := by
      rw [hP_eq]
      exact card_pair_and_disjoint (α := α) n p q (A p) hpq hdisjP hn2
    have hQ_eq : U.filter (fun S => Disjoint S (A q))
        = (samples α n).filter (fun S => p ∈ S ∧ q ∈ S ∧ Disjoint S (A q)) := by
      ext S; simp only [U, Finset.mem_filter]; tauto
    have hQ : (U.filter (fun S => Disjoint S (A q))).card
        = (Fintype.card α - (A q).card - 2).choose (n - 2) := by
      rw [hQ_eq]
      exact card_pair_and_disjoint (α := α) n p q (A q) hpq hdisjQ hn2
    have hPQ_eq : U.filter (fun S => Disjoint S (A p) ∧ Disjoint S (A q))
        = (samples α n).filter
            (fun S => p ∈ S ∧ q ∈ S ∧ Disjoint S (A p ∪ A q)) := by
      ext S
      simp only [U, Finset.mem_filter]
      constructor
      · rintro ⟨⟨hS, hpS, hqS⟩, h1, h2⟩
        refine ⟨hS, hpS, hqS, ?_⟩
        rw [Finset.disjoint_left] at h1 h2 ⊢
        intro x hxS hxu
        rw [Finset.mem_union] at hxu
        rcases hxu with hxp | hxq
        · exact h1 hxS hxp
        · exact h2 hxS hxq
      · rintro ⟨hS, hpS, hqS, h⟩
        refine ⟨⟨hS, hpS, hqS⟩, ?_, ?_⟩
        · rw [Finset.disjoint_left] at h ⊢
          intro x hxS hxp
          exact h hxS (Finset.mem_union.mpr (Or.inl hxp))
        · rw [Finset.disjoint_left] at h ⊢
          intro x hxS hxq
          exact h hxS (Finset.mem_union.mpr (Or.inr hxq))
    have hPQ : (U.filter (fun S => Disjoint S (A p) ∧ Disjoint S (A q))).card
        = (Fintype.card α - (A p ∪ A q).card - 2).choose (n - 2) := by
      rw [hPQ_eq]
      exact card_pair_and_disjoint (α := α) n p q (A p ∪ A q) hpq hdisjU hn2
    have hUc : ((U.card : ℕ) : ℝ) = (((Fintype.card α - 2).choose (n - 2) : ℕ) : ℝ) := by
      exact_mod_cast hU
    have hPc : (((U.filter (fun S => Disjoint S (A p))).card : ℕ) : ℝ)
        = ((((Fintype.card α - (A p).card - 2).choose (n - 2) : ℕ) : ℝ)) := by
      exact_mod_cast hP
    have hQc : (((U.filter (fun S => Disjoint S (A q))).card : ℕ) : ℝ)
        = ((((Fintype.card α - (A q).card - 2).choose (n - 2) : ℕ) : ℝ)) := by
      exact_mod_cast hQ
    have hPQc : (((U.filter (fun S => Disjoint S (A p) ∧ Disjoint S (A q))).card : ℕ) : ℝ)
        = ((((Fintype.card α - (A p ∪ A q).card - 2).choose (n - 2) : ℕ) : ℝ)) := by
      exact_mod_cast hPQ
    have hIE := card_filter_not_and_not_cast U
      (fun S : Finset α => Disjoint S (A p)) (fun S : Finset α => Disjoint S (A q))
    rw [hUc, hPc, hQc, hPQc] at hIE
    -- normalise the top arguments N - m - 2 to N - 2 - m
    have htopP : Fintype.card α - (A p).card - 2
        = Fintype.card α - 2 - (A p).card := by
      have hm : (A p).card ≤ Fintype.card α := Finset.card_le_univ _
      omega
    have htopQ : Fintype.card α - (A q).card - 2
        = Fintype.card α - 2 - (A q).card := by
      have hm : (A q).card ≤ Fintype.card α := Finset.card_le_univ _
      omega
    have htopU : Fintype.card α - (A p ∪ A q).card - 2
        = Fintype.card α - 2 - (A p ∪ A q).card := by
      have hm : (A p ∪ A q).card ≤ Fintype.card α := Finset.card_le_univ _
      omega
    rw [htopP, htopQ, htopU] at hIE
    have hden : ((Fintype.card α).choose n : ℝ) ≠ 0 := by
      exact_mod_cast (Nat.choose_pos hnN).ne'
    have hratA : ((((Fintype.card α - 2).choose (n - 2) : ℕ) : ℝ) /
        ((Fintype.card α).choose n : ℝ)) = c2 (α := α) n :=
      choose_ratio_two (α := α) n hn2 hnN
    have hratP : ((((Fintype.card α - 2 - (A p).card).choose (n - 2) : ℕ) : ℝ) /
        ((Fintype.card α).choose n : ℝ))
        = c2 (α := α) n * T (Fintype.card α - 2) (n - 2) (A p).card :=
      choose_ratio_two_T (α := α) n (A p).card hn2 hnN
    have hratQ : ((((Fintype.card α - 2 - (A q).card).choose (n - 2) : ℕ) : ℝ) /
        ((Fintype.card α).choose n : ℝ))
        = c2 (α := α) n * T (Fintype.card α - 2) (n - 2) (A q).card :=
      choose_ratio_two_T (α := α) n (A q).card hn2 hnN
    have hratU : ((((Fintype.card α - 2 - (A p ∪ A q).card).choose (n - 2) : ℕ) : ℝ) /
        ((Fintype.card α).choose n : ℝ))
        = c2 (α := α) n * T (Fintype.card α - 2) (n - 2) (A p ∪ A q).card :=
      choose_ratio_two_T (α := α) n (A p ∪ A q).card hn2 hnN
    rw [hsum]
    -- hIE : E2.card = A - B - C + D
    rw [hIE]
    have hsplit : 
        (((((Fintype.card α - 2).choose (n - 2) : ℕ) : ℝ)
          - (((Fintype.card α - 2 - (A p).card).choose (n - 2) : ℕ) : ℝ)
          - (((Fintype.card α - 2 - (A q).card).choose (n - 2) : ℕ) : ℝ)
          + (((Fintype.card α - 2 - (A p ∪ A q).card).choose (n - 2) : ℕ) : ℝ))
         / ((Fintype.card α).choose n : ℝ))
        = (((Fintype.card α - 2).choose (n - 2) : ℕ) : ℝ) /
            ((Fintype.card α).choose n : ℝ)
          - ((((Fintype.card α - 2 - (A p).card).choose (n - 2) : ℕ) : ℝ) /
            ((Fintype.card α).choose n : ℝ))
          - ((((Fintype.card α - 2 - (A q).card).choose (n - 2) : ℕ) : ℝ) /
            ((Fintype.card α).choose n : ℝ))
          + ((((Fintype.card α - 2 - (A p ∪ A q).card).choose (n - 2) : ℕ) : ℝ) /
            ((Fintype.card α).choose n : ℝ)) := by
      field_simp [hden]
    rw [hsplit, hratA, hratP, hratQ, hratU]
    simp [pairKernel, hq]
    ring

def variance (n : ℕ) (f : Finset α → ℝ) : ℝ :=
  unifAvg (α := α) n (fun S => (f S) ^ 2) - (unifAvg n f) ^ 2

lemma unifAvg_G_eq (A : α → Finset α) (hirr : ∀ p, p ∉ A p)
    (n : ℕ) (hn : 1 ≤ n) (hnN : n ≤ Fintype.card α) :
    unifAvg (α := α) n (fun S => G A n S)
      = (1 / (n : ℝ)) * ∑ p : α, e A n p := by
  have hG : (fun S => G A n S) =
      fun S => (1 / (n : ℝ)) * ∑ p : α, X A p S := by
    funext S; rfl
  rw [hG, unifAvg_smul, unifAvg_univ_sum]
  simp_rw [unifAvg_X A hirr n hn hnN]
  rfl

lemma sum_sq_decomp (g : α → ℝ) :
    (∑ p : α, g p) ^ 2
      = (∑ p : α, (g p) ^ 2)
        + ∑ p : α, ∑ q ∈ Finset.univ.erase p, g p * g q := by
  rw [sq, Finset.sum_mul_sum]
  have hinner : ∀ p : α,
      (∑ q : α, g p * g q)
        = g p * g p + ∑ q ∈ Finset.univ.erase p, g p * g q := by
    intro p
    rw [← Finset.sum_erase_add (Finset.univ) (fun q => g p * g q) (Finset.mem_univ p)]
    rw [add_comm]
  rw [Finset.sum_congr rfl (fun p _ => hinner p)]
  rw [Finset.sum_add_distrib]
  congr 1
  refine Finset.sum_congr rfl (fun p _ => ?_)
  ring

lemma variance_algebra (n : ℕ) (hn : (n : ℝ) ≠ 0)
    (e : α → ℝ) (f : α → α → ℝ) :
    (1 / (n : ℝ) ^ 2) * ((∑ p : α, e p)
        + ∑ p : α, ∑ q ∈ Finset.univ.erase p, f p q)
      - ((1 / (n : ℝ)) * ∑ p : α, e p) ^ 2
    = (1 / (n : ℝ) ^ 2) * ((∑ p : α, e p * (1 - e p))
        + ∑ p : α, ∑ q ∈ Finset.univ.erase p, (f p q - e p * e q)) := by
  have hsq := sum_sq_decomp (α := α) e
  have h_diag : (∑ p : α, e p * (1 - e p))
      = (∑ p : α, e p) - ∑ p : α, (e p) ^ 2 := by
    have hterm : ∀ p : α, e p * (1 - e p) = e p - (e p) ^ 2 := by
      intro p; ring
    simp_rw [hterm]
    rw [Finset.sum_sub_distrib]
  have h_off : (∑ p : α, ∑ q ∈ Finset.univ.erase p, (f p q - e p * e q))
      = (∑ p : α, ∑ q ∈ Finset.univ.erase p, f p q)
        - (∑ p : α, ∑ q ∈ Finset.univ.erase p, e p * e q) := by
    simp_rw [Finset.sum_sub_distrib]
  rw [h_diag, h_off, mul_pow, hsq]
  have hn2 : (n : ℝ) ^ 2 ≠ 0 := by positivity
  field_simp [hn, hn2]
  ring

lemma unifAvg_G_sq (A : α → Finset α) (hirr : ∀ p, p ∉ A p)
    (hsym : ∀ p q, q ∈ A p → p ∈ A q)
    (n : ℕ) (hn2 : 2 ≤ n) (hnN : n ≤ Fintype.card α) :
    unifAvg (α := α) n (fun S => (G A n S) ^ 2)
      = (1 / (n : ℝ) ^ 2) * ((∑ p : α, e A n p)
          + ∑ p : α, ∑ q ∈ Finset.univ.erase p, pairKernel A n p q) := by
  have hn : 1 ≤ n := by omega
  have hnne : (n : ℝ) ≠ 0 := by exact_mod_cast (show n ≠ 0 by omega)
  have hcoef : (1 / (n : ℝ)) ^ 2 = 1 / (n : ℝ) ^ 2 := by
    field_simp [hnne]
  have hsq : (fun S => (G A n S) ^ 2) =
      fun S => (1 / (n : ℝ) ^ 2) *
        ∑ p : α, ∑ q : α, X A p S * X A q S := by
    funext S
    have hA : (∑ p : α, X A p S) * (∑ q : α, X A q S)
        = ∑ p : α, ∑ q : α, X A p S * X A q S := by
      rw [Finset.sum_mul_sum]
    calc
      (G A n S) ^ 2 = ((1 / (n : ℝ)) * ∑ p : α, X A p S) ^ 2 := rfl
      _ = (1 / (n : ℝ)) ^ 2 *
            ((∑ p : α, X A p S) * (∑ q : α, X A q S)) := by ring
      _ = (1 / (n : ℝ) ^ 2) *
            ((∑ p : α, X A p S) * (∑ q : α, X A q S)) := by rw [hcoef]
      _ = (1 / (n : ℝ) ^ 2) *
            ∑ p : α, ∑ q : α, X A p S * X A q S := by rw [hA]
  rw [hsq, unifAvg_smul, unifAvg_univ_sum]
  simp_rw [unifAvg_univ_sum]
  have hinner : ∀ p : α,
      (∑ q : α, unifAvg (α := α) n (fun S => X A p S * X A q S))
        = e A n p + ∑ q ∈ Finset.univ.erase p, pairKernel A n p q := by
    intro p
    have hdiag : unifAvg (α := α) n (fun S => X A p S * X A p S) = e A n p := by
      have hfun : (fun S => X A p S * X A p S) = X A p := by
        funext S; exact X_sq A p S
      rw [hfun, unifAvg_X A hirr n hn hnN]
      rfl
    have hoff : ∀ q ∈ Finset.univ.erase p,
        unifAvg (α := α) n (fun S => X A p S * X A q S) = pairKernel A n p q := by
      intro q hqmem
      have hqp : q ≠ p := (Finset.mem_erase.mp hqmem).1
      have hpq : p ≠ q := fun h => hqp h.symm
      exact unifAvg_X_mul_X A hirr hsym n hn2 hnN hpq
    have hdecomp :
        (∑ q : α, unifAvg (α := α) n (fun S => X A p S * X A q S))
          = unifAvg (α := α) n (fun S => X A p S * X A p S)
            + ∑ q ∈ Finset.univ.erase p,
                unifAvg (α := α) n (fun S => X A p S * X A q S) := by
      rw [← Finset.sum_erase_add (Finset.univ)
        (fun q => unifAvg (α := α) n (fun S => X A p S * X A q S))
        (Finset.mem_univ p)]
      rw [add_comm]
    rw [hdecomp, hdiag]
    congr 1
    refine Finset.sum_congr rfl (fun q hq => hoff q hq)
  rw [Finset.sum_congr rfl (fun p _ => hinner p)]
  rw [Finset.sum_add_distrib]

theorem variance_G (A : α → Finset α) (hirr : ∀ p, p ∉ A p)
    (hsym : ∀ p q, q ∈ A p → p ∈ A q)
    (n : ℕ) (hn2 : 2 ≤ n) (hnN : n ≤ Fintype.card α) :
    variance (α := α) n (fun S => G A n S)
      = (1 / (n : ℝ) ^ 2) *
          ((∑ p : α, e A n p * (1 - e A n p))
            + ∑ p : α, ∑ q ∈ Finset.univ.erase p,
                (pairKernel A n p q - e A n p * e A n q)) := by
  unfold variance
  rw [unifAvg_G_sq A hirr hsym n hn2 hnN]
  rw [unifAvg_G_eq A hirr n (by omega) hnN]
  exact variance_algebra n (by exact_mod_cast (show n ≠ 0 by omega))
    (e A n) (pairKernel A n)

/-! ## Bivariate cross nearest-neighbour statistic

These results formalize Theorems 3 and 4 of
`vignettes/derivation-bivariate.Rmd`.  The sample space is now a pair of
disjoint subsets `(S_i, S_j)`. -/



/-- Commutation of the two-step binomial count. -/
lemma choose_mul_comm (B a b : ℕ) :
    B.choose a * (B - a).choose b = B.choose b * (B - b).choose a := by
  have h1 := Nat.choose_mul (n := B) (k := a + b) (s := a) (by omega)
  have h2 := Nat.choose_mul (n := B) (k := a + b) (s := b) (by omega)
  simp only [Nat.add_sub_cancel_left, Nat.add_sub_cancel_right] at h1 h2
  rw [Nat.choose_symm_add (a := a) (b := b)] at h1
  exact h1.symm.trans h2

lemma card_samples_disjoint (n : ℕ) (M : Finset α) :
    ((samples α n).filter (fun S => Disjoint S M)).card
      = (Fintype.card α - M.card).choose n := by
  have h := card_required_disjoint (α := α) n ∅ M (by simp) (by simp)
  have hEq : (samples α n).filter (fun S => (∅ : Finset α) ⊆ S ∧ Disjoint S M)
      = (samples α n).filter (fun S => Disjoint S M) := by
    ext S; simp
  rw [← hEq, h]
  simp

def bivSamples (α : Type*) [Fintype α] [DecidableEq α] (ni nj : ℕ) :
    Finset (Finset α × Finset α) :=
  ((samples α ni) ×ˢ (samples α nj)).filter (fun P => Disjoint P.1 P.2)

def bivCount (α : Type*) [Fintype α] [DecidableEq α] (ni nj : ℕ) : ℕ :=
  (Fintype.card α).choose ni * (Fintype.card α - ni).choose nj

def bivAvg (α : Type*) [Fintype α] [DecidableEq α] (ni nj : ℕ)
    (f : Finset α × Finset α → ℝ) : ℝ :=
  (∑ P ∈ bivSamples α ni nj, f P) / (bivCount α ni nj : ℝ)

lemma bivSamples_eq_biUnion_fst (ni nj : ℕ) :
    bivSamples α ni nj =
      (samples α ni).biUnion (fun Si =>
        ((samples α nj).filter (fun Sj => Disjoint Si Sj)).image (fun Sj => (Si, Sj))) := by
  ext ⟨Si, Sj⟩
  simp only [bivSamples, samples, Finset.mem_filter, Finset.mem_product, Finset.mem_biUnion,
    Finset.mem_image, Finset.mem_powersetCard, Finset.subset_univ, true_and]
  constructor
  · rintro ⟨⟨hSi, hSj⟩, hdisj⟩
    exact ⟨Si, hSi, Sj, ⟨hSj, hdisj⟩, rfl⟩
  · rintro ⟨Si', hSi', Sj', ⟨hSj', hdisj⟩, hpair⟩
    simp only [Prod.mk.injEq] at hpair
    rcases hpair with ⟨rfl, rfl⟩
    exact ⟨⟨hSi', hSj'⟩, hdisj⟩

lemma bivSamples_eq_biUnion_snd (ni nj : ℕ) :
    bivSamples α ni nj =
      (samples α nj).biUnion (fun Sj =>
        ((samples α ni).filter (fun Si => Disjoint Si Sj)).image (fun Si => (Si, Sj))) := by
  ext ⟨Si, Sj⟩
  simp only [bivSamples, samples, Finset.mem_filter, Finset.mem_product, Finset.mem_biUnion,
    Finset.mem_image, Finset.mem_powersetCard, Finset.subset_univ, true_and]
  constructor
  · rintro ⟨⟨hSi, hSj⟩, hdisj⟩
    exact ⟨Sj, hSj, Si, ⟨hSi, hdisj⟩, rfl⟩
  · rintro ⟨Sj', hSj', Si', ⟨hSi', hdisj⟩, hpair⟩
    simp only [Prod.mk.injEq] at hpair
    rcases hpair with ⟨rfl, rfl⟩
    exact ⟨⟨hSi', hSj'⟩, hdisj⟩

lemma card_bivSamples (α : Type*) [Fintype α] [DecidableEq α] (ni nj : ℕ) :
    (bivSamples α ni nj).card = bivCount α ni nj := by
  calc
    (bivSamples α ni nj).card
        = ∑ Si ∈ samples α ni,
            (((samples α nj).filter (fun Sj => Disjoint Si Sj)).image (fun Sj => (Si, Sj))).card := by
          rw [bivSamples_eq_biUnion_fst]
          refine Finset.card_biUnion ?_
          intro Si1 _ Si2 _ hne
          change Disjoint _ _
          rw [Finset.disjoint_left]
          intro P hP1 hP2
          simp only [Finset.mem_image] at hP1 hP2
          obtain ⟨Sj1, _, rfl⟩ := hP1
          obtain ⟨Sj2, _, hpair⟩ := hP2
          simp only [Prod.mk.injEq] at hpair
          exact hne hpair.1.symm
    _ = ∑ Si ∈ samples α ni, (Fintype.card α - ni).choose nj := by
          refine Finset.sum_congr rfl (fun Si hSi => ?_)
          have hcardSi : Si.card = ni := by
            have hSi' : Si ∈ Finset.powersetCard ni (Finset.univ : Finset α) := by
              simpa [samples] using hSi
            exact (Finset.mem_powersetCard.mp hSi').2
          have hfilt : ((samples α nj).filter (fun Sj => Disjoint Si Sj)).card
              = (Fintype.card α - Si.card).choose nj := by
            rw [← card_samples_disjoint nj Si]
            congr 1
            ext Sj
            simp [disjoint_comm]
          rw [Finset.card_image_of_injective _ (by
            intro x y h; exact congrArg Prod.snd h)]
          rw [hfilt, hcardSi]
    _ = bivCount α ni nj := by
          rw [Finset.sum_const, nsmul_eq_mul, Nat.cast_id, card_samples]
          rfl

lemma bivAvg_add (ni nj : ℕ) (f g : Finset α × Finset α → ℝ) :
    bivAvg α ni nj (fun P => f P + g P) = bivAvg α ni nj f + bivAvg α ni nj g := by
  unfold bivAvg
  rw [Finset.sum_add_distrib, add_div]

lemma bivAvg_smul (ni nj : ℕ) (c : ℝ) (f : Finset α × Finset α → ℝ) :
    bivAvg α ni nj (fun P => c * f P) = c * bivAvg α ni nj f := by
  unfold bivAvg
  rw [← Finset.mul_sum, mul_div_assoc]

lemma bivAvg_sum {ι : Type*} (ni nj : ℕ) (s : Finset ι)
    (f : ι → Finset α × Finset α → ℝ) :
    bivAvg α ni nj (fun P => ∑ i ∈ s, f i P) = ∑ i ∈ s, bivAvg α ni nj (f i) := by
  unfold bivAvg
  rw [Finset.sum_comm]
  simp_rw [Finset.sum_div]

lemma bivAvg_univ_sum (ni nj : ℕ) (f : α → Finset α × Finset α → ℝ) :
    bivAvg α ni nj (fun P => ∑ p : α, f p P) = ∑ p : α, bivAvg α ni nj (f p) := by
  unfold bivAvg
  rw [Finset.sum_comm]
  simp_rw [Finset.sum_div]

lemma card_biv_contains_disjoint (ni nj : ℕ) (p : α) (M : Finset α)
    (hpM : p ∉ M) (hni : 1 ≤ ni) :
    ((bivSamples α ni nj).filter (fun P => p ∈ P.1 ∧ Disjoint P.2 M)).card
      = (Fintype.card α - M.card - 1).choose nj *
          (Fintype.card α - nj - 1).choose (ni - 1) := by
  let R : Finset (Finset α) :=
    (samples α nj).filter (fun Sj => Disjoint Sj (insert p M))
  have hEq : (bivSamples α ni nj).filter (fun P => p ∈ P.1 ∧ Disjoint P.2 M)
      = R.biUnion (fun Sj =>
          ((samples α ni).filter (fun Si => p ∈ Si ∧ Disjoint Si Sj)).image
            (fun Si => (Si, Sj))) := by
    ext ⟨Si, Sj⟩
    simp only [bivSamples, samples, Finset.mem_filter, Finset.mem_product, Finset.mem_biUnion,
      Finset.mem_image, Finset.mem_powersetCard, Finset.subset_univ, true_and, R]
    constructor
    · rintro ⟨⟨⟨hSi, hSj⟩, hdisjSiSj⟩, hpSi, hdisjSjM⟩
      have hpSj : p ∉ Sj := fun hp => (Finset.disjoint_left.mp hdisjSiSj) hpSi hp
      refine ⟨Sj, ⟨hSj, ?_⟩, Si, ⟨hSi, hpSi, hdisjSiSj⟩, rfl⟩
      rw [Finset.disjoint_left]
      intro x hxSj hx
      rw [Finset.mem_insert] at hx
      rcases hx with rfl | hxM
      · exact hpSj hxSj
      · exact (Finset.disjoint_left.mp hdisjSjM) hxSj hxM
    · rintro ⟨Sj', ⟨hSj', hdisjSj'⟩, Si', ⟨hSi', hpSi', hdisjSi'⟩, hpair⟩
      simp only [Prod.mk.injEq] at hpair
      rcases hpair with ⟨rfl, rfl⟩
      refine ⟨⟨⟨hSi', hSj'⟩, hdisjSi'⟩, hpSi', ?_⟩
      rw [Finset.disjoint_left]
      intro x hxSj hxM
      exact (Finset.disjoint_left.mp hdisjSj') hxSj
        (Finset.mem_insert_of_mem hxM)
  rw [hEq]
  have hdisjBlocks : (R : Set (Finset α)).PairwiseDisjoint
      (fun Sj => ((samples α ni).filter (fun Si => p ∈ Si ∧ Disjoint Si Sj)).image
        (fun Si => (Si, Sj))) := by
    intro Sj1 _ Sj2 _ hne
    change Disjoint _ _
    rw [Finset.disjoint_left]
    intro P hP1 hP2
    simp only [Finset.mem_image] at hP1 hP2
    obtain ⟨Si1, _, rfl⟩ := hP1
    obtain ⟨Si2, _, hpair⟩ := hP2
    simp only [Prod.mk.injEq] at hpair
    exact hne hpair.2.symm
  rw [Finset.card_biUnion hdisjBlocks]
  have hblock : ∀ Sj ∈ R,
      (((samples α ni).filter (fun Si => p ∈ Si ∧ Disjoint Si Sj)).image
        (fun Si => (Si, Sj))).card = (Fintype.card α - nj - 1).choose (ni - 1) := by
    intro Sj hSj
    obtain ⟨hSjmem, hdisjSj⟩ := Finset.mem_filter.mp hSj
    have hcardSj : Sj.card = nj := by
      have hSj' : Sj ∈ Finset.powersetCard nj (Finset.univ : Finset α) := by
        simpa [samples] using hSjmem
      exact (Finset.mem_powersetCard.mp hSj').2
    have hpSj : p ∉ Sj := by
      intro hp
      exact (Finset.disjoint_left.mp hdisjSj) hp (Finset.mem_insert_self p M)
    rw [Finset.card_image_of_injective _ (by
      intro x y h; exact congrArg Prod.fst h)]
    rw [card_contains_disjoint (α := α) ni p Sj hpSj hni, hcardSj]
  calc
    ∑ Sj ∈ R, (((samples α ni).filter (fun Si => p ∈ Si ∧ Disjoint Si Sj)).image
        (fun Si => (Si, Sj))).card
        = ∑ Sj ∈ R, (Fintype.card α - nj - 1).choose (ni - 1) := by
          exact Finset.sum_congr rfl (fun Sj hSj => hblock Sj hSj)
    _ = R.card * (Fintype.card α - nj - 1).choose (ni - 1) := by
          rw [Finset.sum_const, nsmul_eq_mul, Nat.cast_id]
    _ = (Fintype.card α - M.card - 1).choose nj *
          (Fintype.card α - nj - 1).choose (ni - 1) := by
          rw [show R.card = (Fintype.card α - (insert p M).card).choose nj from
            card_samples_disjoint nj (insert p M)]
          have hcardinsert : (insert p M).card = M.card + 1 := by
            exact Finset.card_insert_of_notMem hpM
          have htop : Fintype.card α - (insert p M).card
              = Fintype.card α - M.card - 1 := by
            rw [hcardinsert]; omega
          rw [htop]

def Y (A : α → Finset α) (p : α) (P : Finset α × Finset α) : ℝ :=
  if p ∈ P.1 ∧ ¬ Disjoint P.2 (A p) then 1 else 0

def Gcross (A : α → Finset α) (ni : ℕ) (_nj : ℕ) (P : Finset α × Finset α) : ℝ :=
  (1 / (ni : ℝ)) * ∑ p : α, Y A p P

def eCross (A : α → Finset α) (ni nj : ℕ) (p : α) : ℝ :=
  ((ni : ℝ) / (Fintype.card α : ℝ)) *
    (1 - T (Fintype.card α - 1) nj (A p).card)

def crossPairKernel (A : α → Finset α) (ni nj : ℕ) (p q : α) : ℝ :=
  c2 (α := α) ni *
    (1 - T (Fintype.card α - 2) nj (A p \ {q}).card
       - T (Fintype.card α - 2) nj (A q \ {p}).card
       + T (Fintype.card α - 2) nj ((A p \ {q}) ∪ (A q \ {p})).card)

def crossVariance (ni nj : ℕ) (f : Finset α × Finset α → ℝ) : ℝ :=
  bivAvg α ni nj (fun P => (f P) ^ 2) - (bivAvg α ni nj f) ^ 2

lemma bivAvg_Y (A : α → Finset α) (hirr : ∀ p, p ∉ A p)
    (ni nj : ℕ) (hni : 1 ≤ ni) (hsum : ni + nj ≤ Fintype.card α) (p : α) :
    bivAvg α ni nj (Y A p) = eCross A ni nj p := by
  let C0 := (bivSamples α ni nj).filter (fun P => p ∈ P.1)
  let C1 := (bivSamples α ni nj).filter (fun P => p ∈ P.1 ∧ Disjoint P.2 (A p))
  let E := (bivSamples α ni nj).filter (fun P => p ∈ P.1 ∧ ¬ Disjoint P.2 (A p))
  have hsumY : (∑ P ∈ bivSamples α ni nj, Y A p P) = (E.card : ℝ) := by
    unfold Y
    rw [sum_ite_one]
  have hbiv : bivAvg α ni nj (Y A p) = (E.card : ℝ) / (bivCount α ni nj : ℝ) := by
    unfold bivAvg
    rw [hsumY]
  have hC0card : C0.card = (Fintype.card α - 1).choose nj *
      (Fintype.card α - nj - 1).choose (ni - 1) := by
    have h := card_biv_contains_disjoint (α := α) ni nj p ∅ (by simp) hni
    have hEq0 : C0 = (bivSamples α ni nj).filter (fun P => p ∈ P.1 ∧ Disjoint P.2 ∅) := by
      ext P; simp [C0]
    rw [hEq0, h]
    simp
  have hC1card : C1.card = (Fintype.card α - (A p).card - 1).choose nj *
      (Fintype.card α - nj - 1).choose (ni - 1) := by
    have h := card_biv_contains_disjoint (α := α) ni nj p (A p) (hirr p) hni
    simpa [C1] using h
  have hsplit : C1.card + E.card = C0.card := by
    have h := Finset.card_filter_add_card_filter_not (s := C0)
      (p := fun P : Finset α × Finset α => Disjoint P.2 (A p))
    have hC1f : C0.filter (fun P => Disjoint P.2 (A p)) = C1 := by
      ext P; simp [C0, C1, Finset.filter_filter]
    have hEf : C0.filter (fun P => ¬ Disjoint P.2 (A p)) = E := by
      ext P; simp [C0, E, Finset.filter_filter]
    rw [hC1f, hEf] at h
    exact h
  have hEreal : (E.card : ℝ) = (C0.card : ℝ) - (C1.card : ℝ) := by
    have h' : ((C1.card : ℕ) : ℝ) + (E.card : ℝ) = (C0.card : ℝ) := by
      exact_mod_cast hsplit
    linarith
  rw [hbiv, hEreal, hC0card, hC1card]
  unfold eCross T bivCount
  push_cast
  have hsub_top : Fintype.card α - (A p).card - 1
      = Fintype.card α - 1 - (A p).card := by omega
  rw [hsub_top]
  have hcomm_nat := choose_mul_comm (B := Fintype.card α - 1) (a := nj) (b := ni - 1)
  have htop1 : Fintype.card α - 1 - nj = Fintype.card α - nj - 1 := by omega
  have htop2 : Fintype.card α - 1 - (ni - 1) = Fintype.card α - ni := by omega
  rw [htop1, htop2] at hcomm_nat
  have hcomm : ((Fintype.card α - 1).choose nj : ℝ) *
        ((Fintype.card α - nj - 1).choose (ni - 1) : ℝ)
      = ((Fintype.card α - 1).choose (ni - 1) : ℝ) *
        ((Fintype.card α - ni).choose nj : ℝ) := by
    exact_mod_cast hcomm_nat
  have hCne : ((Fintype.card α).choose ni : ℝ) ≠ 0 := by
    exact_mod_cast (Nat.choose_pos (by omega : ni ≤ Fintype.card α)).ne'
  have hpred := choose_pred_ratio (α := α) ni hni (by omega : ni ≤ Fintype.card α)
  have hCB : ((Fintype.card α - 1).choose nj : ℝ) *
        ((Fintype.card α - nj - 1).choose (ni - 1) : ℝ)
      = (ni : ℝ) / (Fintype.card α : ℝ) *
        (((Fintype.card α).choose ni : ℝ) *
          ((Fintype.card α - ni).choose nj : ℝ)) := by
    rw [hcomm]
    calc
      ((Fintype.card α - 1).choose (ni - 1) : ℝ) *
          ((Fintype.card α - ni).choose nj : ℝ)
          = (((Fintype.card α - 1).choose (ni - 1) : ℝ) /
                ((Fintype.card α).choose ni : ℝ)) *
              (((Fintype.card α).choose ni : ℝ) *
                ((Fintype.card α - ni).choose nj : ℝ)) := by
            field_simp [hCne]
      _ = (ni : ℝ) / (Fintype.card α : ℝ) *
              (((Fintype.card α).choose ni : ℝ) *
                ((Fintype.card α - ni).choose nj : ℝ)) := by
            rw [hpred]
  have hC2ne : ((Fintype.card α - ni).choose nj : ℝ) ≠ 0 := by
    exact_mod_cast (Nat.choose_pos (by omega : nj ≤ Fintype.card α - ni)).ne'
  have hDne : (((Fintype.card α).choose ni : ℝ) *
        ((Fintype.card α - ni).choose nj : ℝ)) ≠ 0 := by
    exact mul_ne_zero hCne hC2ne
  have hCBne : ((Fintype.card α - 1).choose nj : ℝ) ≠ 0 := by
    exact_mod_cast (Nat.choose_pos (by omega : nj ≤ Fintype.card α - 1)).ne'
  have hF : ((Fintype.card α - nj - 1).choose (ni - 1) : ℝ)
      = ((ni : ℝ) / (Fintype.card α : ℝ) *
          (((Fintype.card α).choose ni : ℝ) *
            ((Fintype.card α - ni).choose nj : ℝ))) /
          ((Fintype.card α - 1).choose nj : ℝ) := by
    rw [eq_div_iff hCBne]
    rw [mul_comm]
    exact hCB
  rw [hF]
  field_simp [hCBne, hDne]
lemma card_biv_pair_disjoint (ni nj : ℕ) (p q : α) (M : Finset α)
    (hpq : p ≠ q) (hdisjPQ : Disjoint ({p, q} : Finset α) M) (hni2 : 2 ≤ ni) :
    ((bivSamples α ni nj).filter
        (fun P => p ∈ P.1 ∧ q ∈ P.1 ∧ Disjoint P.2 M)).card
      = (Fintype.card α - M.card - 2).choose nj *
          (Fintype.card α - nj - 2).choose (ni - 2) := by
  let R : Finset (Finset α) :=
    (samples α nj).filter (fun Sj => Disjoint Sj (M ∪ ({p, q} : Finset α)))
  have hEq : (bivSamples α ni nj).filter
        (fun P => p ∈ P.1 ∧ q ∈ P.1 ∧ Disjoint P.2 M)
      = R.biUnion (fun Sj =>
          ((samples α ni).filter (fun Si =>
            p ∈ Si ∧ q ∈ Si ∧ Disjoint Si Sj)).image (fun Si => (Si, Sj))) := by
    ext ⟨Si, Sj⟩
    simp only [bivSamples, samples, Finset.mem_filter, Finset.mem_product,
      Finset.mem_biUnion, Finset.mem_image, Finset.mem_powersetCard,
      Finset.subset_univ, true_and, R]
    constructor
    · rintro ⟨⟨⟨hSi, hSj⟩, hdisjSiSj⟩, hpSi, hqSi, hdisjSjM⟩
      have hpqj : p ∉ Sj := by
        intro hp
        exact (Finset.disjoint_left.mp hdisjSiSj) hpSi hp
      have hqqj : q ∉ Sj := by
        intro hq
        exact (Finset.disjoint_left.mp hdisjSiSj) hqSi hq
      refine ⟨Sj, ⟨hSj, ?_⟩, Si, ⟨hSi, hpSi, hqSi, hdisjSiSj⟩, rfl⟩
      rw [Finset.disjoint_left]
      intro x hxSj hxU
      rw [Finset.mem_union] at hxU
      rcases hxU with hxM | hxPQ
      · exact (Finset.disjoint_left.mp hdisjSjM) hxSj hxM
      · simp only [Finset.mem_insert, Finset.mem_singleton] at hxPQ
        rcases hxPQ with rfl | rfl
        · exact hpqj hxSj
        · exact hqqj hxSj
    · rintro ⟨Sj', ⟨hSj', hdisjSj'⟩, Si', ⟨hSi', hpSi', hqSi', hdisjSi'⟩, hpair⟩
      simp only [Prod.mk.injEq] at hpair
      rcases hpair with ⟨rfl, rfl⟩
      refine ⟨⟨⟨hSi', hSj'⟩, hdisjSi'⟩, hpSi', hqSi', ?_⟩
      rw [Finset.disjoint_left]
      intro x hxSj hxM
      exact (Finset.disjoint_left.mp hdisjSj') hxSj
        (Finset.mem_union.mpr (Or.inl hxM))
  rw [hEq]
  have hdisjBlocks : (R : Set (Finset α)).PairwiseDisjoint
      (fun Sj => ((samples α ni).filter (fun Si =>
        p ∈ Si ∧ q ∈ Si ∧ Disjoint Si Sj)).image (fun Si => (Si, Sj))) := by
    intro Sj1 _ Sj2 _ hne
    change Disjoint _ _
    rw [Finset.disjoint_left]
    intro P hP1 hP2
    simp only [Finset.mem_image] at hP1 hP2
    obtain ⟨Si1, _, rfl⟩ := hP1
    obtain ⟨Si2, _, hpair⟩ := hP2
    simp only [Prod.mk.injEq] at hpair
    exact hne hpair.2.symm
  rw [Finset.card_biUnion hdisjBlocks]
  have hblock : ∀ Sj ∈ R,
      (((samples α ni).filter (fun Si =>
        p ∈ Si ∧ q ∈ Si ∧ Disjoint Si Sj)).image (fun Si => (Si, Sj))).card
        = (Fintype.card α - nj - 2).choose (ni - 2) := by
    intro Sj hSj
    obtain ⟨hSjmem, hdisjSj⟩ := Finset.mem_filter.mp hSj
    have hcardSj : Sj.card = nj := by
      have hSj' : Sj ∈ Finset.powersetCard nj (Finset.univ : Finset α) := by
        simpa [samples] using hSjmem
      exact (Finset.mem_powersetCard.mp hSj').2
    have hdisjPQ_Sj : Disjoint ({p, q} : Finset α) Sj := by
      rw [disjoint_comm]
      rw [Finset.disjoint_left]
      intro x hxSj hxPQ
      exact (Finset.disjoint_left.mp hdisjSj) hxSj
        (Finset.mem_union.mpr (Or.inr hxPQ))
    rw [Finset.card_image_of_injective _ (by
      intro x y h; exact congrArg Prod.fst h)]
    rw [card_pair_and_disjoint (α := α) ni p q Sj hpq hdisjPQ_Sj hni2, hcardSj]
  calc
    ∑ Sj ∈ R, (((samples α ni).filter (fun Si =>
        p ∈ Si ∧ q ∈ Si ∧ Disjoint Si Sj)).image (fun Si => (Si, Sj))).card
        = ∑ Sj ∈ R, (Fintype.card α - nj - 2).choose (ni - 2) := by
          exact Finset.sum_congr rfl (fun Sj hSj => hblock Sj hSj)
    _ = R.card * (Fintype.card α - nj - 2).choose (ni - 2) := by
          rw [Finset.sum_const, nsmul_eq_mul, Nat.cast_id]
    _ = (Fintype.card α - M.card - 2).choose nj *
          (Fintype.card α - nj - 2).choose (ni - 2) := by
          rw [show R.card = (Fintype.card α - (M ∪ ({p, q} : Finset α)).card).choose nj from
            card_samples_disjoint nj (M ∪ ({p, q} : Finset α))]
          have hpM : p ∉ M := by
            intro hp
            exact (Finset.disjoint_left.mp hdisjPQ) (by simp) hp
          have hqM : q ∉ M := by
            intro hq
            exact (Finset.disjoint_left.mp hdisjPQ) (by simp) hq
          have hcardUnion : (M ∪ ({p, q} : Finset α)).card = M.card + 2 := by
            rw [Finset.card_union_of_disjoint (disjoint_comm.mpr hdisjPQ)]
            rw [Finset.card_pair hpq]
          have htop : Fintype.card α - (M ∪ ({p, q} : Finset α)).card
              = Fintype.card α - M.card - 2 := by
            rw [hcardUnion]; omega
          rw [htop]
omit [Fintype α] in
lemma disjoint_sdiff_singleton_iff (s t : Finset α) (x : α) (hx : x ∉ s) :
    Disjoint s (t \ {x}) ↔ Disjoint s t := by
  constructor
  · intro h
    rw [Finset.disjoint_left] at h ⊢
    intro z hzs hzt
    by_cases hzx : z = x
    · subst hzx; exact hx hzs
    · exact h hzs (Finset.mem_sdiff.mpr ⟨hzt, by simpa using hzx⟩)
  · intro h
    rw [Finset.disjoint_left] at h ⊢
    intro z hzs hz
    exact h hzs (Finset.mem_sdiff.mp hz).1

lemma Y_mul_Y_eq_of_mem (A : α → Finset α) (ni nj : ℕ) (p q : α)
    (P : Finset α × Finset α) (hP : P ∈ bivSamples α ni nj) :
    Y A p P * Y A q P =
      if p ∈ P.1 ∧ q ∈ P.1 ∧ ¬ Disjoint P.2 (A p \ {q}) ∧
          ¬ Disjoint P.2 (A q \ {p}) then (1 : ℝ) else 0 := by
  have hdisj : Disjoint P.1 P.2 := (Finset.mem_filter.mp hP).2
  have hp_not : p ∈ P.1 → p ∉ P.2 :=
    fun hp => (Finset.disjoint_left.mp hdisj) hp
  have hq_not : q ∈ P.1 → q ∉ P.2 :=
    fun hq => (Finset.disjoint_left.mp hdisj) hq
  by_cases hp : p ∈ P.1 <;> by_cases hq : q ∈ P.1
  · have hp2 : p ∉ P.2 := hp_not hp
    have hq2 : q ∉ P.2 := hq_not hq
    have e1 : (¬ Disjoint P.2 (A p)) ↔ (¬ Disjoint P.2 (A p \ {q})) := by
      have hiff := disjoint_sdiff_singleton_iff P.2 (A p) q hq2
      constructor
      · intro hnd hd; exact hnd (hiff.mp hd)
      · intro hnd hd; exact hnd (hiff.mpr hd)
    have e2 : (¬ Disjoint P.2 (A q)) ↔ (¬ Disjoint P.2 (A q \ {p})) := by
      have hiff := disjoint_sdiff_singleton_iff P.2 (A q) p hp2
      constructor
      · intro hnd hd; exact hnd (hiff.mp hd)
      · intro hnd hd; exact hnd (hiff.mpr hd)
    by_cases h1 : Disjoint P.2 (A p \ {q}) <;>
      by_cases h2 : Disjoint P.2 (A q \ {p}) <;>
      simp [Y, hp, hq, e1, e2, h1, h2]
  · simp [Y, hp, hq]
  · simp [Y, hp, hq]
  · simp [Y, hp, hq]
omit [Fintype α] in
lemma disjoint_union_iff (s t u : Finset α) :
    Disjoint s (t ∪ u) ↔ Disjoint s t ∧ Disjoint s u := by
  constructor
  · intro h
    constructor
    · rw [Finset.disjoint_left] at h ⊢
      intro x hxs hxt
      exact h hxs (Finset.mem_union.mpr (Or.inl hxt))
    · rw [Finset.disjoint_left] at h ⊢
      intro x hxs hxu
      exact h hxs (Finset.mem_union.mpr (Or.inr hxu))
  · rintro ⟨h1, h2⟩
    rw [Finset.disjoint_left] at h1 h2 ⊢
    intro x hxs hxU
    rw [Finset.mem_union] at hxU
    rcases hxU with hx | hx
    · exact h1 hxs hx
    · exact h2 hxs hx

lemma bivAvg_Y_mul_Y (A : α → Finset α) (hirr : ∀ p, p ∉ A p)
    (ni nj : ℕ) (hni2 : 2 ≤ ni) (hsum : ni + nj ≤ Fintype.card α)
    {p q : α} (hpq : p ≠ q) :
    bivAvg α ni nj (fun P => Y A p P * Y A q P) =
      crossPairKernel A ni nj p q := by
  let U := (bivSamples α ni nj).filter (fun P => p ∈ P.1 ∧ q ∈ P.1)
  let Ep := U.filter (fun P => Disjoint P.2 (A p \ {q}))
  let Eq := U.filter (fun P => Disjoint P.2 (A q \ {p}))
  let Eboth := U.filter (fun P =>
    Disjoint P.2 (A p \ {q}) ∧ Disjoint P.2 (A q \ {p}))
  let Ehit := (bivSamples α ni nj).filter (fun P =>
    p ∈ P.1 ∧ q ∈ P.1 ∧ ¬ Disjoint P.2 (A p \ {q}) ∧
      ¬ Disjoint P.2 (A q \ {p}))
  have hsumYY : (∑ P ∈ bivSamples α ni nj, Y A p P * Y A q P)
      = (Ehit.card : ℝ) := by
    calc
      ∑ P ∈ bivSamples α ni nj, Y A p P * Y A q P
          = ∑ P ∈ bivSamples α ni nj,
              (if p ∈ P.1 ∧ q ∈ P.1 ∧ ¬ Disjoint P.2 (A p \ {q}) ∧
                  ¬ Disjoint P.2 (A q \ {p}) then (1 : ℝ) else 0) := by
            refine Finset.sum_congr rfl (fun P hP => ?_)
            exact Y_mul_Y_eq_of_mem A ni nj p q P hP
      _ = (Ehit.card : ℝ) := by
            rw [sum_ite_one]
  have hbiv : bivAvg α ni nj (fun P => Y A p P * Y A q P)
      = (Ehit.card : ℝ) / (bivCount α ni nj : ℝ) := by
    unfold bivAvg
    rw [hsumYY]
  have hEhit_eq : U.filter (fun P =>
      ¬ Disjoint P.2 (A p \ {q}) ∧ ¬ Disjoint P.2 (A q \ {p})) = Ehit := by
    ext P
    simp [Ehit, U, Finset.filter_filter, and_assoc]
  have hEhit : (Ehit.card : ℝ) = (U.card : ℝ) - (Ep.card : ℝ) -
      (Eq.card : ℝ) + (Eboth.card : ℝ) := by
    have hIE := card_filter_not_and_not_cast U
      (fun P : Finset α × Finset α => Disjoint P.2 (A p \ {q}))
      (fun P : Finset α × Finset α => Disjoint P.2 (A q \ {p}))
    rw [hEhit_eq] at hIE
    simpa [Ep, Eq, Eboth] using hIE
  have hdisjP : Disjoint ({p, q} : Finset α) (A p \ {q}) := by
    rw [Finset.disjoint_left]
    intro x hxPQ hxApq
    obtain ⟨hxAp, hxnotq⟩ := Finset.mem_sdiff.mp hxApq
    simp only [Finset.mem_insert, Finset.mem_singleton] at hxPQ
    rcases hxPQ with hxp | hxq
    · subst x; exact hirr p hxAp
    · subst x; exact hxnotq (by simp)
  have hdisjQ : Disjoint ({p, q} : Finset α) (A q \ {p}) := by
    rw [Finset.disjoint_left]
    intro x hxPQ hxAqp
    obtain ⟨hxAq, hxnotp⟩ := Finset.mem_sdiff.mp hxAqp
    simp only [Finset.mem_insert, Finset.mem_singleton] at hxPQ
    rcases hxPQ with hxp | hxq
    · subst x; exact hxnotp (by simp)
    · subst x; exact hirr q hxAq
  have hdisjU : Disjoint ({p, q} : Finset α)
      ((A p \ {q}) ∪ (A q \ {p})) := by
    rw [Finset.disjoint_left]
    intro x hxPQ hxU
    rw [Finset.mem_union] at hxU
    rcases hxU with hx | hx
    · exact (Finset.disjoint_left.mp hdisjP) hxPQ hx
    · exact (Finset.disjoint_left.mp hdisjQ) hxPQ hx
  have hUeq : U = (bivSamples α ni nj).filter
      (fun P => p ∈ P.1 ∧ q ∈ P.1 ∧ Disjoint P.2 (∅ : Finset α)) := by
    ext P; simp [U]
  have hUcard : U.card = (Fintype.card α - 2).choose nj *
      (Fintype.card α - nj - 2).choose (ni - 2) := by
    have h := card_biv_pair_disjoint (α := α) ni nj p q ∅ hpq (by simp) hni2
    rw [hUeq]
    simpa using h
  have hEpc : Ep = (bivSamples α ni nj).filter
      (fun P => p ∈ P.1 ∧ q ∈ P.1 ∧ Disjoint P.2 (A p \ {q})) := by
    ext P
    simp [Ep, U, Finset.filter_filter]
    tauto
  have hEpcard : Ep.card =
      (Fintype.card α - (A p \ {q}).card - 2).choose nj *
        (Fintype.card α - nj - 2).choose (ni - 2) := by
    have h := card_biv_pair_disjoint (α := α) ni nj p q (A p \ {q}) hpq hdisjP hni2
    rw [hEpc]
    simpa using h
  have hEqc : Eq = (bivSamples α ni nj).filter
      (fun P => p ∈ P.1 ∧ q ∈ P.1 ∧ Disjoint P.2 (A q \ {p})) := by
    ext P
    simp [Eq, U, Finset.filter_filter]
    tauto
  have hEqcard : Eq.card =
      (Fintype.card α - (A q \ {p}).card - 2).choose nj *
        (Fintype.card α - nj - 2).choose (ni - 2) := by
    have h := card_biv_pair_disjoint (α := α) ni nj p q (A q \ {p}) hpq hdisjQ hni2
    rw [hEqc]
    simpa using h
  have hEbothEq : Eboth = (bivSamples α ni nj).filter
      (fun P => p ∈ P.1 ∧ q ∈ P.1 ∧
        Disjoint P.2 ((A p \ {q}) ∪ (A q \ {p}))) := by
    ext P
    simp only [Eboth, U, Finset.mem_filter, Finset.filter_filter]
    rw [disjoint_union_iff]
    tauto
  have hEbothcard : Eboth.card =
      (Fintype.card α - ((A p \ {q}) ∪ (A q \ {p})).card - 2).choose nj *
        (Fintype.card α - nj - 2).choose (ni - 2) := by
    have h := card_biv_pair_disjoint (α := α) ni nj p q
      ((A p \ {q}) ∪ (A q \ {p})) hpq hdisjU hni2
    rw [hEbothEq]
    simpa using h
  rw [hbiv, hEhit, hUcard, hEpcard, hEqcard, hEbothcard]
  unfold crossPairKernel T bivCount
  push_cast
  have htopAp : Fintype.card α - (A p \ {q}).card - 2
      = Fintype.card α - 2 - (A p \ {q}).card := by omega
  have htopAq : Fintype.card α - (A q \ {p}).card - 2
      = Fintype.card α - 2 - (A q \ {p}).card := by omega
  have htopU : Fintype.card α - ((A p \ {q}) ∪ (A q \ {p})).card - 2
      = Fintype.card α - 2 - ((A p \ {q}) ∪ (A q \ {p})).card := by omega
  rw [htopAp, htopAq, htopU]
  have hcomm_nat := choose_mul_comm (B := Fintype.card α - 2) (a := nj) (b := ni - 2)
  have htop1 : Fintype.card α - 2 - nj = Fintype.card α - nj - 2 := by omega
  have htop2 : Fintype.card α - 2 - (ni - 2) = Fintype.card α - ni := by omega
  rw [htop1, htop2] at hcomm_nat
  have hcomm : ((Fintype.card α - 2).choose nj : ℝ) *
        ((Fintype.card α - nj - 2).choose (ni - 2) : ℝ)
      = ((Fintype.card α - 2).choose (ni - 2) : ℝ) *
        ((Fintype.card α - ni).choose nj : ℝ) := by
    exact_mod_cast hcomm_nat
  have hCne : ((Fintype.card α).choose ni : ℝ) ≠ 0 := by
    exact_mod_cast (Nat.choose_pos (by omega : ni ≤ Fintype.card α)).ne'
  have hC2ne : ((Fintype.card α - ni).choose nj : ℝ) ≠ 0 := by
    exact_mod_cast (Nat.choose_pos (by omega : nj ≤ Fintype.card α - ni)).ne'
  have hDne : (((Fintype.card α).choose ni : ℝ) *
        ((Fintype.card α - ni).choose nj : ℝ)) ≠ 0 := by
    exact mul_ne_zero hCne hC2ne
  have hBne : ((Fintype.card α - 2).choose nj : ℝ) ≠ 0 := by
    exact_mod_cast (Nat.choose_pos (by omega : nj ≤ Fintype.card α - 2)).ne'
  have hratio := choose_ratio_two (α := α) ni hni2 (by omega : ni ≤ Fintype.card α)
  have hfactor : ((Fintype.card α - nj - 2).choose (ni - 2) : ℝ) *
        ((Fintype.card α - 2).choose nj : ℝ)
      = c2 (α := α) ni *
        (((Fintype.card α).choose ni : ℝ) *
          ((Fintype.card α - ni).choose nj : ℝ)) := by
    rw [mul_comm]
    rw [hcomm]
    calc
      ((Fintype.card α - 2).choose (ni - 2) : ℝ) *
          ((Fintype.card α - ni).choose nj : ℝ)
          = (((Fintype.card α - 2).choose (ni - 2) : ℝ) /
                ((Fintype.card α).choose ni : ℝ)) *
              (((Fintype.card α).choose ni : ℝ) *
                ((Fintype.card α - ni).choose nj : ℝ)) := by
            field_simp [hCne]
      _ = c2 (α := α) ni *
              (((Fintype.card α).choose ni : ℝ) *
                ((Fintype.card α - ni).choose nj : ℝ)) := by
            rw [hratio]
  have hF : ((Fintype.card α - nj - 2).choose (ni - 2) : ℝ)
      = c2 (α := α) ni *
          (((Fintype.card α).choose ni : ℝ) *
            ((Fintype.card α - ni).choose nj : ℝ)) /
          ((Fintype.card α - 2).choose nj : ℝ) := by
    rw [eq_div_iff hBne]
    exact hfactor
  rw [hF]
  field_simp [hBne, hDne]
omit [Fintype α] in
lemma Y_sq (A : α → Finset α) (p : α) (P : Finset α × Finset α) :
    Y A p P * Y A p P = Y A p P := by
  unfold Y
  split_ifs <;> norm_num

lemma bivAvg_Gcross_eq (A : α → Finset α) (hirr : ∀ p, p ∉ A p)
    (ni nj : ℕ) (hni : 1 ≤ ni) (hsum : ni + nj ≤ Fintype.card α) :
    bivAvg α ni nj (fun P => Gcross A ni nj P)
      = (1 / (ni : ℝ)) * ∑ p : α, eCross A ni nj p := by
  have hG : (fun P => Gcross A ni nj P) =
      fun P => (1 / (ni : ℝ)) * ∑ p : α, Y A p P := by
    funext P; rfl
  rw [hG, bivAvg_smul, bivAvg_univ_sum]
  simp_rw [bivAvg_Y A hirr ni nj hni hsum]

lemma bivAvg_Gcross_sq (A : α → Finset α) (hirr : ∀ p, p ∉ A p)
    (ni nj : ℕ) (hni2 : 2 ≤ ni) (hsum : ni + nj ≤ Fintype.card α) :
    bivAvg α ni nj (fun P => (Gcross A ni nj P) ^ 2)
      = (1 / (ni : ℝ) ^ 2) * ((∑ p : α, eCross A ni nj p)
          + ∑ p : α, ∑ q ∈ Finset.univ.erase p,
              crossPairKernel A ni nj p q) := by
  have hni : 1 ≤ ni := by omega
  have hnne : (ni : ℝ) ≠ 0 := by exact_mod_cast (show ni ≠ 0 by omega)
  have hcoef : (1 / (ni : ℝ)) ^ 2 = 1 / (ni : ℝ) ^ 2 := by
    field_simp [hnne]
  have hsq : (fun P => (Gcross A ni nj P) ^ 2) =
      fun P => (1 / (ni : ℝ) ^ 2) *
        ∑ p : α, ∑ q : α, Y A p P * Y A q P := by
    funext P
    have hA : (∑ p : α, Y A p P) * (∑ q : α, Y A q P)
        = ∑ p : α, ∑ q : α, Y A p P * Y A q P := by
      rw [Finset.sum_mul_sum]
    calc
      (Gcross A ni nj P) ^ 2
          = ((1 / (ni : ℝ)) * ∑ p : α, Y A p P) ^ 2 := rfl
      _ = (1 / (ni : ℝ)) ^ 2 *
            ((∑ p : α, Y A p P) * (∑ q : α, Y A q P)) := by ring
      _ = (1 / (ni : ℝ) ^ 2) *
            ((∑ p : α, Y A p P) * (∑ q : α, Y A q P)) := by rw [hcoef]
      _ = (1 / (ni : ℝ) ^ 2) *
            ∑ p : α, ∑ q : α, Y A p P * Y A q P := by rw [hA]
  rw [hsq, bivAvg_smul, bivAvg_univ_sum]
  simp_rw [bivAvg_univ_sum]
  have hinner : ∀ p : α,
      (∑ q : α, bivAvg α ni nj (fun P => Y A p P * Y A q P))
        = eCross A ni nj p
          + ∑ q ∈ Finset.univ.erase p, crossPairKernel A ni nj p q := by
    intro p
    have hdiag : bivAvg α ni nj (fun P => Y A p P * Y A p P) = eCross A ni nj p := by
      have hfun : (fun P => Y A p P * Y A p P) = Y A p := by
        funext P; exact Y_sq A p P
      rw [hfun, bivAvg_Y A hirr ni nj hni hsum]
    have hoff : ∀ q ∈ Finset.univ.erase p,
        bivAvg α ni nj (fun P => Y A p P * Y A q P) = crossPairKernel A ni nj p q := by
      intro q hqmem
      have hqp : q ≠ p := (Finset.mem_erase.mp hqmem).1
      have hpq : p ≠ q := fun h => hqp h.symm
      exact bivAvg_Y_mul_Y A hirr ni nj hni2 hsum hpq
    have hdecomp :
        (∑ q : α, bivAvg α ni nj (fun P => Y A p P * Y A q P))
          = bivAvg α ni nj (fun P => Y A p P * Y A p P)
            + ∑ q ∈ Finset.univ.erase p,
                bivAvg α ni nj (fun P => Y A p P * Y A q P) := by
      rw [← Finset.sum_erase_add (Finset.univ)
        (fun q => bivAvg α ni nj (fun P => Y A p P * Y A q P))
        (Finset.mem_univ p)]
      rw [add_comm]
    rw [hdecomp, hdiag]
    congr 1
    refine Finset.sum_congr rfl (fun q hq => hoff q hq)
  rw [Finset.sum_congr rfl (fun p _ => hinner p)]
  rw [Finset.sum_add_distrib]

/-- **Theorem 3 (bivariate mean).** -/
theorem expected_Gcross (A : α → Finset α) (hirr : ∀ p, p ∉ A p)
    (ni nj : ℕ) (hni : 1 ≤ ni) (hsum : ni + nj ≤ Fintype.card α) :
    bivAvg α ni nj (fun P => Gcross A ni nj P)
      = (1 / (Fintype.card α : ℝ)) *
          ∑ p : α, (1 - T (Fintype.card α - 1) nj (A p).card) := by
  have hnne : (ni : ℝ) ≠ 0 := by exact_mod_cast (show ni ≠ 0 by omega)
  have hNne : (Fintype.card α : ℝ) ≠ 0 := by
    exact_mod_cast (show Fintype.card α ≠ 0 by omega)
  rw [bivAvg_Gcross_eq A hirr ni nj hni hsum]
  simp_rw [eCross]
  rw [← Finset.mul_sum]
  field_simp [hnne, hNne]

/-- **Theorem 4 (bivariate variance).** -/
theorem variance_Gcross (A : α → Finset α) (hirr : ∀ p, p ∉ A p)
    (ni nj : ℕ) (hni2 : 2 ≤ ni) (hsum : ni + nj ≤ Fintype.card α) :
    crossVariance ni nj (fun P => Gcross A ni nj P)
      = (1 / (ni : ℝ) ^ 2) *
          ((∑ p : α, eCross A ni nj p * (1 - eCross A ni nj p))
            + ∑ p : α, ∑ q ∈ Finset.univ.erase p,
                (crossPairKernel A ni nj p q
                  - eCross A ni nj p * eCross A ni nj q)) := by
  unfold crossVariance
  rw [bivAvg_Gcross_sq A hirr ni nj hni2 hsum]
  rw [bivAvg_Gcross_eq A hirr ni nj (by omega) hsum]
  exact variance_algebra ni (by exact_mod_cast (show ni ≠ 0 by omega))
    (eCross A ni nj) (crossPairKernel A ni nj)


end PermFreeG

end
