import PermFreeG.ReducedSample

open Finset
open scoped BigOperators

/-!
# Exact conditional mean of the bivariate reduced-sample cross G function

This file formalizes Theorem 7 of `vignettes/derivation-rs-cross.Rmd`.

Under the disjoint label-permutation null `(S_i, S_j)` (sizes `n_i`, `n_j`),
`Y = |S_i ∩ U|` and `Z = ∑_{p ∈ U} 1{p ∈ S_i} 1{A_p ∩ S_j ≠ ∅}`.

* `recip_hyper`: Lemma 2 (reciprocal hypergeometric moment), via Vandermonde;
* `sum_bivSamples_snd`: Lemma 1 (drawing `S_j` first), as a reordering of sums;
* `rs_expected_Gcross`: **Theorem 7**, `E[Z / Y | Y > 0] = μ(r)`.

The variance of this statistic has no exact closed form yet and is not
formalized.
-/

noncomputable section

namespace PermFreeG

variable {α : Type*} [Fintype α] [DecidableEq α]

/-! ## Bivariate reduced-sample statistic: auxiliary lemmas -/

/-- **Lemma 2 (reciprocal hypergeometric moment), counting form.**
`∑_K C(R,K) C(B,m-K) / (K+1) = (C(R+B+1,m+1) - C(B,m+1)) / (R+1)`. -/
lemma recip_hyper (R B m : ℕ) :
    ∑ K ∈ Finset.range (m + 1), ((R.choose K : ℝ) * (B.choose (m - K) : ℝ)) / ((K : ℝ) + 1)
      = (((R + B + 1).choose (m + 1) : ℝ) - (B.choose (m + 1) : ℝ)) / ((R : ℝ) + 1) := by
  have hR : (R : ℝ) + 1 ≠ 0 := by positivity
  have hterm : ∀ K ∈ Finset.range (m + 1),
      ((R.choose K : ℝ) * (B.choose (m - K) : ℝ)) / ((K : ℝ) + 1)
        = (((R + 1).choose (K + 1) : ℝ) * (B.choose (m - K) : ℝ)) / ((R : ℝ) + 1) := by
    intro K _
    have h := Nat.add_one_mul_choose_eq R K
    have h' : ((R : ℝ) + 1) * (R.choose K : ℝ) = ((R + 1).choose (K + 1) : ℝ) * ((K : ℝ) + 1) := by
      exact_mod_cast h
    have hK : (K : ℝ) + 1 ≠ 0 := by positivity
    field_simp
    linear_combination (B.choose (m - K) : ℝ) * h'
  rw [Finset.sum_congr rfl hterm, ← Finset.sum_div]
  congr 1
  have hV := Nat.add_choose_eq (R + 1) B (m + 1)
  rw [Finset.Nat.sum_antidiagonal_eq_sum_range_succ (fun i j => (R + 1).choose i * B.choose j),
    Finset.sum_range_succ'] at hV
  have e : R + 1 + B = R + B + 1 := by omega
  rw [e] at hV
  have hV' : (((R + B + 1).choose (m + 1) : ℕ) : ℝ)
      = ∑ K ∈ Finset.range (m + 1), (((R + 1).choose (K + 1) : ℝ) * (B.choose (m - K) : ℝ))
        + (B.choose (m + 1) : ℝ) := by
    rw [hV]; push_cast
    simp
  linarith

/-- Reindexing `k ∈ [1, m+1]` as `K = k - 1 ∈ [0, m]`. -/
lemma sum_Icc_one_eq_range (m : ℕ) (g : ℕ → ℝ) :
    ∑ k ∈ Finset.Icc 1 (m + 1), g k = ∑ K ∈ Finset.range (m + 1), g (K + 1) := by
  apply Finset.sum_nbij' (fun k => k - 1) (fun K => K + 1)
  · intro k hk; simp only [Finset.mem_Icc] at hk; simp only [Finset.mem_range]; omega
  · intro K hK; simp only [Finset.mem_range] at hK; simp only [Finset.mem_Icc]; omega
  · intro k hk; simp only [Finset.mem_Icc] at hk; omega
  · intro K _; simp
  · intro k hk; simp only [Finset.mem_Icc] at hk
    congr 1; omega

/-- Sum over the disjoint pairs, `S_i` outermost. -/
lemma sum_bivSamples_fst (ni nj : ℕ) (F : Finset α × Finset α → ℝ) :
    ∑ P ∈ bivSamples α ni nj, F P
      = ∑ Si ∈ samples α ni, ∑ Sj ∈ (samples α nj).filter (fun Sj => Disjoint Si Sj), F (Si, Sj) := by
  unfold bivSamples
  rw [Finset.sum_filter, Finset.sum_product]
  apply Finset.sum_congr rfl; intro Si _
  rw [Finset.sum_filter]

/-- Sum over the disjoint pairs, `S_j` outermost (the reordering of Lemma 1). -/
lemma sum_bivSamples_snd (ni nj : ℕ) (F : Finset α × Finset α → ℝ) :
    ∑ P ∈ bivSamples α ni nj, F P
      = ∑ Sj ∈ samples α nj, ∑ Si ∈ (samples α ni).filter (fun Si => Disjoint Si Sj), F (Si, Sj) := by
  unfold bivSamples
  rw [Finset.sum_filter, Finset.sum_product_right]
  apply Finset.sum_congr rfl; intro Sj _
  rw [Finset.sum_filter]

/-- The right-hand side of Lemma 2, `(C(R+B+1,m+1) - C(B,m+1)) / (R+1)`. -/
def RH (R B m : ℕ) : ℝ :=
  (((R + B + 1).choose (m + 1) : ℝ) - (B.choose (m + 1) : ℝ)) / ((R : ℝ) + 1)

lemma card_disj_fst (ni nj : ℕ) (Si : Finset α) (hSi : Si ∈ samples α ni) :
    ((samples α nj).filter (fun Sj => Disjoint Si Sj)).card
      = (Fintype.card α - ni).choose nj := by
  have hcard : Si.card = ni := by
    have h' : Si ∈ Finset.powersetCard ni (Finset.univ : Finset α) := by simpa [samples] using hSi
    exact (Finset.mem_powersetCard.mp h').2
  rw [← hcard, ← card_samples_disjoint nj Si]
  congr 1
  apply Finset.filter_congr; intro Sj _; exact disjoint_comm

/-- `∑_{S ∋ p, S ∩ M = ∅} 1 / |S ∩ U|` over uniform `n_i`-subsets: the counting
form of `E[1/(1+K)]` (Lemma 2 applied to the survivors of `S \ {p}`). -/
lemma sum_inv_Y_disj (U M : Finset α) (p : α) (ni : ℕ) (hp : p ∈ U) (hpM : p ∉ M)
    (hni : 1 ≤ ni) :
    ∑ S ∈ samples α ni, (if p ∈ S ∧ Disjoint S M then (1 : ℝ) / (Yrs U S : ℝ) else 0)
      = RH (U.card - (M ∩ U).card - 1) (Fintype.card α - U.card - (M \ U).card) (ni - 1) := by
  rw [← Finset.sum_filter_of_ne (p := fun S => 0 < Yrs U S)]
  · change ∑ S ∈ posSamples U ni, _ = _
    rw [sum_posSamples_fiber]
    have hfib : ∀ k ∈ Finset.Icc 1 ni,
        ∑ S ∈ (samples α ni).filter (fun S => Yrs U S = k),
            (if p ∈ S ∧ Disjoint S M then (1 : ℝ) / (Yrs U S : ℝ) else 0)
          = ((U.card - (M ∩ U).card - 1).choose (k - 1) : ℝ)
              * ((Fintype.card α - U.card - (M \ U).card).choose (ni - k) : ℝ) / (k : ℝ) := by
      intro k hk
      obtain ⟨hk1, hkn⟩ := Finset.mem_Icc.mp hk
      have hcongr : ∀ S ∈ (samples α ni).filter (fun S => Yrs U S = k),
          (if p ∈ S ∧ Disjoint S M then (1 : ℝ) / (Yrs U S : ℝ) else 0)
            = (if p ∈ S ∧ Disjoint S M then (1 : ℝ) / (k : ℝ) else 0) := by
        intro S hS; rw [(Finset.mem_filter.mp hS).2]
      rw [Finset.sum_congr rfl hcongr, ← Finset.sum_filter, Finset.sum_const, nsmul_eq_mul,
        Finset.filter_filter, card_Y_eq_mem_disj U M ni k p hp hpM hk1 hkn]
      push_cast; ring
    rw [Finset.sum_congr rfl hfib]
    obtain ⟨m, rfl⟩ : ∃ m, ni = m + 1 := ⟨ni - 1, by omega⟩
    rw [sum_Icc_one_eq_range m]
    unfold RH
    rw [← recip_hyper]
    apply Finset.sum_congr rfl; intro K _
    have e1 : K + 1 - 1 = K := by omega
    have e2 : m + 1 - (K + 1) = m - K := by omega
    rw [e1, e2, Nat.add_sub_cancel]
    push_cast; ring
  · intro S _ hne
    by_cases h : p ∈ S ∧ Disjoint S M
    · exact Finset.card_pos.mpr ⟨p, Finset.mem_inter.mpr ⟨h.1, hp⟩⟩
    · exact absurd (by simp [h]) hne

/-- First term: `∑_{(S_i,S_j)} 1{p ∈ S_i} / Y`. -/
lemma sum_T1 (U : Finset α) (p : α) (ni nj : ℕ) (hp : p ∈ U) (hni : 1 ≤ ni) :
    ∑ P ∈ bivSamples α ni nj, (if p ∈ P.1 then (1 : ℝ) / ((P.1 ∩ U).card : ℝ) else 0)
      = ((Fintype.card α - ni).choose nj : ℝ) *
          RH (U.card - 1) (Fintype.card α - U.card) (ni - 1) := by
  rw [sum_bivSamples_fst]
  have hrow : ∀ Si ∈ samples α ni,
      ∑ Sj ∈ (samples α nj).filter (fun Sj => Disjoint Si Sj),
          (if p ∈ (Si, Sj).1 then (1 : ℝ) / (((Si, Sj).1 ∩ U).card : ℝ) else 0)
        = ((Fintype.card α - ni).choose nj : ℝ) *
            (if p ∈ Si ∧ Disjoint Si ∅ then (1 : ℝ) / (Yrs U Si : ℝ) else 0) := by
    intro Si hSi
    simp only [Finset.sum_const, nsmul_eq_mul, card_disj_fst ni nj Si hSi]
    simp [Yrs]
  rw [Finset.sum_congr rfl hrow, ← Finset.mul_sum,
    sum_inv_Y_disj U ∅ p ni hp (Finset.notMem_empty p) hni]
  simp

/-- Second term: `∑_{(S_i,S_j)} 1{p ∈ S_i, A_p ∩ S_j = ∅} / Y`, grouped by
`J = |S_j ∩ U|` after drawing `S_j` first (Lemma 1). -/
lemma sum_T2 (A : α → Finset α) (hirr : ∀ p, p ∉ A p) (U : Finset α) (p : α)
    (ni nj : ℕ) (hp : p ∈ U) (hni : 1 ≤ ni) :
    ∑ P ∈ bivSamples α ni nj,
        (if p ∈ P.1 ∧ Disjoint P.2 (A p) then (1 : ℝ) / ((P.1 ∩ U).card : ℝ) else 0)
      = ∑ J ∈ Finset.range (nj + 1),
          ((U.card - 1 - (A p ∩ U).card).choose J : ℝ)
            * ((Fintype.card α - U.card - (A p \ U).card).choose (nj - J) : ℝ)
            * RH (U.card - 1 - J) (Fintype.card α - U.card - (nj - J)) (ni - 1) := by
  set M' := insert p (A p) with hM'
  rw [sum_bivSamples_snd]
  have hrow : ∀ Sj ∈ samples α nj,
      ∑ Si ∈ (samples α ni).filter (fun Si => Disjoint Si Sj),
          (if p ∈ (Si, Sj).1 ∧ Disjoint (Si, Sj).2 (A p)
            then (1 : ℝ) / (((Si, Sj).1 ∩ U).card : ℝ) else 0)
        = if Disjoint Sj M' then
            RH (U.card - (Sj ∩ U).card - 1) (Fintype.card α - U.card - (Sj \ U).card) (ni - 1)
          else 0 := by
    intro Sj _
    split_ifs with hd
    · have hpSj : p ∉ Sj := fun h => Finset.disjoint_left.mp hd h (Finset.mem_insert_self p _)
      have hdA : Disjoint Sj (A p) :=
        Finset.disjoint_of_subset_right (Finset.subset_insert p (A p)) hd
      rw [← sum_inv_Y_disj U Sj p ni hp hpSj hni, Finset.sum_filter]
      apply Finset.sum_congr rfl; intro Si _
      by_cases h1 : p ∈ Si <;> by_cases h2 : Disjoint Si Sj <;> simp [h1, h2, hdA, Yrs]
    · apply Finset.sum_eq_zero
      intro Si hSi
      refine ite_eq_right_iff.mpr ?_
      rintro ⟨hpSi, hdA⟩
      exfalso
      apply hd
      rw [hM', Finset.disjoint_insert_right]
      exact ⟨fun hpSj => Finset.disjoint_left.mp (Finset.mem_filter.mp hSi).2 hpSi hpSj, hdA⟩
  rw [Finset.sum_congr rfl hrow, ← Finset.sum_filter]
  rw [← Finset.sum_fiberwise_of_maps_to (g := Yrs U) (t := Finset.range (nj + 1))]
  · apply Finset.sum_congr rfl
    intro J hJ
    have hJn : J ≤ nj := by simpa [Nat.lt_succ_iff] using hJ
    have hcongr : ∀ Sj ∈ ((samples α nj).filter (fun Sj => Disjoint Sj M')).filter
          (fun Sj => Yrs U Sj = J),
        RH (U.card - (Sj ∩ U).card - 1) (Fintype.card α - U.card - (Sj \ U).card) (ni - 1)
          = RH (U.card - 1 - J) (Fintype.card α - U.card - (nj - J)) (ni - 1) := by
      intro Sj hSj
      obtain ⟨hSj1, hY⟩ := Finset.mem_filter.mp hSj
      have hSjs := (Finset.mem_filter.mp hSj1).1
      have hcard : Sj.card = nj := by
        have h' : Sj ∈ Finset.powersetCard nj (Finset.univ : Finset α) := by
          simpa [samples] using hSjs
        exact (Finset.mem_powersetCard.mp h').2
      have hc := Finset.card_sdiff_add_card_inter Sj U
      unfold Yrs at hY
      have e1 : U.card - (Sj ∩ U).card - 1 = U.card - 1 - J := by omega
      have e2 : (Sj \ U).card = nj - J := by omega
      rw [e1, e2]
    rw [Finset.sum_congr rfl hcongr, Finset.sum_const, nsmul_eq_mul]
    have hcnt : (((samples α nj).filter (fun Sj => Disjoint Sj M')).filter
          (fun Sj => Yrs U Sj = J)).card
        = (U.card - 1 - (A p ∩ U).card).choose J
            * (Fintype.card α - U.card - (A p \ U).card).choose (nj - J) := by
      have h := card_rs U ∅ M' nj J (Finset.empty_subset _) (Finset.disjoint_empty_left _)
        (by simp) hJn
      have hEq : ((samples α nj).filter (fun Sj => Disjoint Sj M')).filter
            (fun Sj => Yrs U Sj = J)
          = (samples α nj).filter (fun S => (S ∩ U).card = J ∧ ∅ ⊆ S ∧ Disjoint S M') := by
        rw [Finset.filter_filter]; apply Finset.filter_congr; intro S _; simp [Yrs]; tauto
      have hMU : M' ∩ U = insert p (A p ∩ U) := by
        ext x; simp only [hM', Finset.mem_inter, Finset.mem_insert]
        constructor
        · rintro ⟨h1 | h1, h2⟩
          · exact Or.inl h1
          · exact Or.inr ⟨h1, h2⟩
        · rintro (h1 | ⟨h1, h2⟩)
          · exact ⟨Or.inl h1, h1 ▸ hp⟩
          · exact ⟨Or.inr h1, h2⟩
      have hMU' : M' \ U = A p \ U := by
        ext x; simp only [hM', Finset.mem_sdiff, Finset.mem_insert]
        constructor
        · rintro ⟨h1 | h1, h2⟩
          · exact absurd (h1 ▸ hp) h2
          · exact ⟨h1, h2⟩
        · rintro ⟨h1, h2⟩; exact ⟨Or.inr h1, h2⟩
      have hpA : p ∉ A p ∩ U := fun h => hirr p (Finset.mem_inter.mp h).1
      rw [hEq, h, card_sdiff_eq, card_compl_sdiff_eq, hMU, hMU',
        Finset.card_insert_of_notMem hpA]
      have e : U.card - ((A p ∩ U).card + 1) = U.card - 1 - (A p ∩ U).card := by omega
      simp [e]
    rw [hcnt]
    push_cast; ring
  · intro Sj hSj
    have hSjs := (Finset.mem_filter.mp hSj).1
    have hcard : Sj.card = nj := by
      have h' : Sj ∈ Finset.powersetCard nj (Finset.univ : Finset α) := by
        simpa [samples] using hSjs
      exact (Finset.mem_powersetCard.mp h').2
    have : Yrs U Sj ≤ nj := by
      unfold Yrs; rw [← hcard]; exact Finset.card_le_card Finset.inter_subset_left
    simpa [Nat.lt_succ_iff] using this

/-! ## Bivariate reduced-sample statistic: definitions and Theorem 7 -/

/-- Reduced-sample cross statistic `Z / Y` with `Y = |S_i ∩ U|` and
`Z = ∑_{p ∈ U} 1{p ∈ S_i} 1{A_p ∩ S_j ≠ ∅}` (`0` when `Y = 0`). -/
def Gcr (A : α → Finset α) (U : Finset α) (P : Finset α × Finset α) : ℝ :=
  (∑ p ∈ U, Y A p P) / ((P.1 ∩ U).card : ℝ)

/-- Disjoint pairs on which the cross estimator is defined (`Y > 0`). -/
def posPairs (U : Finset α) (ni nj : ℕ) : Finset (Finset α × Finset α) :=
  (bivSamples α ni nj).filter (fun P => 0 < (P.1 ∩ U).card)

/-- Conditional average over the disjoint-pair null given `Y > 0`. -/
def condAvgPosCross (U : Finset α) (ni nj : ℕ) (f : Finset α × Finset α → ℝ) : ℝ :=
  (∑ P ∈ posPairs U ni nj, f P) / ((posPairs U ni nj).card : ℝ)

/-- `P(Y > 0) = 1 - C(N - u, n_i) / C(N, n_i)`. -/
def PposCross (U : Finset α) (ni : ℕ) : ℝ :=
  1 - ((Fintype.card α - U.card).choose ni : ℝ) / ((Fintype.card α).choose ni : ℝ)

/-- `f(R, B, m) = (C(R+B+1, m+1) - C(B, m+1)) / ((R+1) C(R+B, m)) = E[1/(1+K)]`. -/
def fHyp (R B m : ℕ) : ℝ :=
  (((R + B + 1).choose (m + 1) : ℝ) - (B.choose (m + 1) : ℝ)) /
    (((R : ℝ) + 1) * ((R + B).choose m : ℝ))

/-- `π_p = C(N - 1 - a_p, n_j) / C(N - 1, n_j)`, `a_p = |A_p|`. -/
def piCross (A : α → Finset α) (nj : ℕ) (p : α) : ℝ :=
  ((Fintype.card α - 1 - (A p).card).choose nj : ℝ) / ((Fintype.card α - 1).choose nj : ℝ)

/-- `h_p(J) = C(u-1-c_p, J) C(N-u-a_p+c_p, n_j-J) / C(N-1-a_p, n_j)`, with
`c_p = |A_p ∩ U|` and `a_p - c_p = |A_p \ U|`. -/
def hCross (A : α → Finset α) (U : Finset α) (nj : ℕ) (p : α) (J : ℕ) : ℝ :=
  ((U.card - 1 - (A p ∩ U).card).choose J : ℝ)
    * ((Fintype.card α - U.card - (A p \ U).card).choose (nj - J) : ℝ)
    / ((Fintype.card α - 1 - (A p).card).choose nj : ℝ)

/-- The closed form of Theorem 7, with `m = n_i - 1` and the inner
`B = N - n_j - u + J` written as `(N - u) - (n_j - J)`. -/
def muCross (A : α → Finset α) (U : Finset α) (ni nj : ℕ) : ℝ :=
  (1 / PposCross U ni) * ((ni : ℝ) / (Fintype.card α : ℝ)) *
    ∑ p ∈ U, (fHyp (U.card - 1) (Fintype.card α - U.card) (ni - 1)
      - piCross A nj p * ∑ J ∈ Finset.range (nj + 1),
          hCross A U nj p J * fHyp (U.card - 1 - J) (Fintype.card α - U.card - (nj - J)) (ni - 1))

lemma fHyp_eq (R B m : ℕ) : fHyp R B m = RH R B m / ((R + B).choose m : ℝ) := by
  unfold fHyp RH; rw [div_div]

omit [DecidableEq α] in
lemma choose_norm_one (ni : ℕ) (hni : 1 ≤ ni) (hN : ni ≤ Fintype.card α) :
    (Fintype.card α : ℝ) * ((Fintype.card α - 1).choose (ni - 1) : ℝ)
      = (ni : ℝ) * ((Fintype.card α).choose ni : ℝ) := by
  have h := Nat.add_one_mul_choose_eq (Fintype.card α - 1) (ni - 1)
  have e1 : Fintype.card α - 1 + 1 = Fintype.card α := by omega
  have e2 : ni - 1 + 1 = ni := by omega
  rw [e1, e2] at h
  have h' : (Fintype.card α : ℝ) * ((Fintype.card α - 1).choose (ni - 1) : ℝ)
      = ((Fintype.card α).choose ni : ℝ) * (ni : ℝ) := by exact_mod_cast h
  linarith

omit [DecidableEq α] in
lemma choose_norm_two (ni nj : ℕ) (hni : 1 ≤ ni) (hN : ni + nj ≤ Fintype.card α) :
    (Fintype.card α : ℝ) * ((Fintype.card α - 1).choose nj : ℝ)
        * ((Fintype.card α - 1 - nj).choose (ni - 1) : ℝ)
      = (ni : ℝ) * ((Fintype.card α).choose ni : ℝ)
          * ((Fintype.card α - ni).choose nj : ℝ) := by
  set N := Fintype.card α with hN'
  -- N C(N-1, nj) = (N - nj) C(N, nj)
  have h1 := Nat.choose_mul_succ_eq (N - 1) nj
  have e1 : N - 1 + 1 = N := by omega
  rw [e1] at h1
  -- (N - nj) C(N - nj - 1, ni - 1) = ni C(N - nj, ni)
  have h2 := Nat.add_one_mul_choose_eq (N - nj - 1) (ni - 1)
  have e2 : N - nj - 1 + 1 = N - nj := by omega
  have e3 : ni - 1 + 1 = ni := by omega
  rw [e2, e3] at h2
  have h3 := choose_mul_comm N nj ni
  have e4 : N - 1 - nj = N - nj - 1 := by omega
  rw [e4]
  have h1' : ((N - 1).choose nj : ℝ) * (N : ℝ) = (N.choose nj : ℝ) * ((N - nj : ℕ) : ℝ) := by
    exact_mod_cast h1
  have h2' : ((N - nj : ℕ) : ℝ) * ((N - nj - 1).choose (ni - 1) : ℝ)
      = ((N - nj).choose ni : ℝ) * (ni : ℝ) := by exact_mod_cast h2
  have h3' : (N.choose nj : ℝ) * ((N - nj).choose ni : ℝ)
      = (N.choose ni : ℝ) * ((N - ni).choose nj : ℝ) := by exact_mod_cast h3
  linear_combination ((N - nj - 1).choose (ni - 1) : ℝ) * h1'
    + (N.choose nj : ℝ) * h2' + (ni : ℝ) * h3'

/-- `P(Y > 0)` for the disjoint-pair null. -/
lemma card_posPairs_div (U : Finset α) (ni nj : ℕ) (hN : ni + nj ≤ Fintype.card α) :
    ((posPairs U ni nj).card : ℝ) / (bivCount α ni nj : ℝ) = PposCross U ni := by
  have hsplit := Finset.card_filter_add_card_filter_not (s := bivSamples α ni nj)
    (p := fun P => 0 < (P.1 ∩ U).card)
  have hzero : (((bivSamples α ni nj).filter (fun P => ¬ 0 < (P.1 ∩ U).card)).card : ℝ)
      = ((Fintype.card α - U.card).choose ni : ℝ) * ((Fintype.card α - ni).choose nj : ℝ) := by
    rw [← sum_ite_one, sum_bivSamples_fst]
    have hrow : ∀ Si ∈ samples α ni,
        ∑ Sj ∈ (samples α nj).filter (fun Sj => Disjoint Si Sj),
            (if ¬ 0 < ((Si, Sj).1 ∩ U).card then (1 : ℝ) else 0)
          = ((Fintype.card α - ni).choose nj : ℝ) * (if Yrs U Si = 0 then (1 : ℝ) else 0) := by
      intro Si hSi
      simp [Yrs, card_disj_fst ni nj Si hSi]
    rw [Finset.sum_congr rfl hrow, ← Finset.mul_sum, sum_ite_one,
      card_Y_eq U ni 0 (Nat.zero_le _)]
    simp; ring
  rw [card_bivSamples] at hsplit
  have hs' : ((posPairs U ni nj).card : ℝ)
      + (((bivSamples α ni nj).filter (fun P => ¬ 0 < (P.1 ∩ U).card)).card : ℝ)
      = (bivCount α ni nj : ℝ) := by exact_mod_cast hsplit
  rw [hzero] at hs'
  have hC1 : ((Fintype.card α).choose ni : ℝ) ≠ 0 := by
    exact_mod_cast (Nat.choose_pos (by omega)).ne'
  have hC2 : ((Fintype.card α - ni).choose nj : ℝ) ≠ 0 := by
    exact_mod_cast (Nat.choose_pos (by omega)).ne'
  have hbc : (bivCount α ni nj : ℝ)
      = ((Fintype.card α).choose ni : ℝ) * ((Fintype.card α - ni).choose nj : ℝ) := by
    unfold bivCount; push_cast; ring
  unfold PposCross
  rw [hbc] at hs' ⊢
  field_simp
  linarith

lemma first_term_norm (U : Finset α) (p : α) (ni nj : ℕ) (hp : p ∈ U) (hni : 1 ≤ ni)
    (hN : ni + nj ≤ Fintype.card α) :
    ((Fintype.card α - ni).choose nj : ℝ) * RH (U.card - 1) (Fintype.card α - U.card) (ni - 1)
        / (bivCount α ni nj : ℝ)
      = ((ni : ℝ) / (Fintype.card α : ℝ)) * fHyp (U.card - 1) (Fintype.card α - U.card) (ni - 1) := by
  have hu : 1 ≤ U.card := Finset.card_pos.mpr ⟨p, hp⟩
  have huN : U.card ≤ Fintype.card α := Finset.card_le_univ U
  have e : U.card - 1 + (Fintype.card α - U.card) = Fintype.card α - 1 := by omega
  have hC1 : ((Fintype.card α).choose ni : ℝ) ≠ 0 := by
    exact_mod_cast (Nat.choose_pos (by omega)).ne'
  have hC2 : ((Fintype.card α - ni).choose nj : ℝ) ≠ 0 := by
    exact_mod_cast (Nat.choose_pos (by omega)).ne'
  have hC3 : ((Fintype.card α - 1).choose (ni - 1) : ℝ) ≠ 0 := by
    exact_mod_cast (Nat.choose_pos (by omega)).ne'
  have hNne : (Fintype.card α : ℝ) ≠ 0 := by exact_mod_cast (show Fintype.card α ≠ 0 by omega)
  have hn := choose_norm_one (α := α) ni hni (by omega)
  rw [fHyp_eq, e]
  unfold bivCount
  push_cast
  field_simp
  linear_combination RH (U.card - 1) (Fintype.card α - U.card) (ni - 1) * hn

lemma second_term_norm (A : α → Finset α) (hirr : ∀ p, p ∉ A p) (U : Finset α) (p : α)
    (ni nj J : ℕ) (hp : p ∈ U) (hni : 1 ≤ ni) (hN : ni + nj ≤ Fintype.card α) (hJn : J ≤ nj) :
    ((U.card - 1 - (A p ∩ U).card).choose J : ℝ)
        * ((Fintype.card α - U.card - (A p \ U).card).choose (nj - J) : ℝ)
        * RH (U.card - 1 - J) (Fintype.card α - U.card - (nj - J)) (ni - 1)
        / (bivCount α ni nj : ℝ)
      = ((ni : ℝ) / (Fintype.card α : ℝ)) * piCross A nj p *
          (hCross A U nj p J * fHyp (U.card - 1 - J) (Fintype.card α - U.card - (nj - J)) (ni - 1)) := by
  by_cases h0 : (U.card - 1 - (A p ∩ U).card).choose J = 0 ∨
      (Fintype.card α - U.card - (A p \ U).card).choose (nj - J) = 0
  · rcases h0 with h0 | h0 <;> simp [hCross, h0]
  · push Not at h0
    obtain ⟨h1, h2⟩ := h0
    have hJ : J ≤ U.card - 1 - (A p ∩ U).card := by
      by_contra h; exact h1 (Nat.choose_eq_zero_of_lt (by omega))
    have hJ2 : nj - J ≤ Fintype.card α - U.card - (A p \ U).card := by
      by_contra h; exact h2 (Nat.choose_eq_zero_of_lt (by omega))
    have ha := Finset.card_sdiff_add_card_inter (A p) U
    have hc : (A p ∩ U).card ≤ U.card - 1 := by
      have hsub : A p ∩ U ⊆ U.erase p := by
        intro x hx
        obtain ⟨hx1, hx2⟩ := Finset.mem_inter.mp hx
        exact Finset.mem_erase.mpr ⟨fun h => hirr p (h ▸ hx1), hx2⟩
      have := Finset.card_le_card hsub
      rwa [Finset.card_erase_of_mem hp] at this
    have hc' : (A p \ U).card ≤ Fintype.card α - U.card := by
      have hsub : A p \ U ⊆ Finset.univ \ U := by
        intro x hx
        simp only [Finset.mem_sdiff, Finset.mem_univ, true_and] at hx ⊢; exact hx.2
      have := Finset.card_le_card hsub
      rwa [card_univ_sdiff] at this
    have hu : 1 ≤ U.card := Finset.card_pos.mpr ⟨p, hp⟩
    have huN : U.card ≤ Fintype.card α := Finset.card_le_univ U
    have e : U.card - 1 - J + (Fintype.card α - U.card - (nj - J))
        = Fintype.card α - 1 - nj := by omega
    have hCa : ((Fintype.card α - 1 - (A p).card).choose nj : ℝ) ≠ 0 := by
      exact_mod_cast (Nat.choose_pos (by omega)).ne'
    have hC1 : ((Fintype.card α).choose ni : ℝ) ≠ 0 := by
      exact_mod_cast (Nat.choose_pos (by omega)).ne'
    have hC2 : ((Fintype.card α - ni).choose nj : ℝ) ≠ 0 := by
      exact_mod_cast (Nat.choose_pos (by omega)).ne'
    have hC3 : ((Fintype.card α - 1).choose nj : ℝ) ≠ 0 := by
      exact_mod_cast (Nat.choose_pos (by omega)).ne'
    have hC4 : ((Fintype.card α - 1 - nj).choose (ni - 1) : ℝ) ≠ 0 := by
      exact_mod_cast (Nat.choose_pos (by omega)).ne'
    have hNne : (Fintype.card α : ℝ) ≠ 0 := by
      exact_mod_cast (show Fintype.card α ≠ 0 by omega)
    have hn := choose_norm_two (α := α) ni nj hni hN
    rw [fHyp_eq, e]
    unfold piCross hCross bivCount
    push_cast
    field_simp
    linear_combination RH (U.card - 1 - J) (Fintype.card α - U.card - (nj - J)) (ni - 1) * hn

/-- **Theorem 7 (exact conditional mean of the reduced-sample cross G).** -/
theorem rs_expected_Gcross (A : α → Finset α) (hirr : ∀ p, p ∉ A p) (U : Finset α)
    (ni nj : ℕ) (hni : 1 ≤ ni) (hN : ni + nj ≤ Fintype.card α) :
    condAvgPosCross U ni nj (Gcr A U) = muCross A U ni nj := by
  have hbc : (bivCount α ni nj : ℝ) ≠ 0 := by
    unfold bivCount; push_cast
    have hC1 : ((Fintype.card α).choose ni : ℝ) ≠ 0 := by
      exact_mod_cast (Nat.choose_pos (by omega)).ne'
    have hC2 : ((Fintype.card α - ni).choose nj : ℝ) ≠ 0 := by
      exact_mod_cast (Nat.choose_pos (by omega)).ne'
    exact mul_ne_zero hC1 hC2
  have hpt : ∀ p : α, ∀ P : Finset α × Finset α, Y A p P / ((P.1 ∩ U).card : ℝ)
      = (if p ∈ P.1 then (1 : ℝ) / ((P.1 ∩ U).card : ℝ) else 0)
        - (if p ∈ P.1 ∧ Disjoint P.2 (A p) then (1 : ℝ) / ((P.1 ∩ U).card : ℝ) else 0) := by
    intro p P; unfold Y
    by_cases h1 : p ∈ P.1 <;> by_cases h2 : Disjoint P.2 (A p) <;> simp [h1, h2]
  have hsum : ∑ P ∈ posPairs U ni nj, Gcr A U P
      = ∑ p ∈ U, (((Fintype.card α - ni).choose nj : ℝ)
            * RH (U.card - 1) (Fintype.card α - U.card) (ni - 1)
          - ∑ J ∈ Finset.range (nj + 1),
              ((U.card - 1 - (A p ∩ U).card).choose J : ℝ)
                * ((Fintype.card α - U.card - (A p \ U).card).choose (nj - J) : ℝ)
                * RH (U.card - 1 - J) (Fintype.card α - U.card - (nj - J)) (ni - 1)) := by
    unfold posPairs
    rw [Finset.sum_filter_of_ne]
    · unfold Gcr
      simp_rw [Finset.sum_div]
      rw [Finset.sum_comm]
      apply Finset.sum_congr rfl; intro p hp
      simp_rw [hpt p]
      rw [Finset.sum_sub_distrib, sum_T1 U p ni nj hp hni, sum_T2 A hirr U p ni nj hp hni]
    · intro P _ hne
      by_contra h
      apply hne
      have : (P.1 ∩ U).card = 0 := by omega
      simp [Gcr, this]
  unfold condAvgPosCross
  rw [← div_div_div_cancel_right₀ hbc, card_posPairs_div U ni nj hN, hsum, Finset.sum_div]
  have hterm : ∀ p ∈ U,
      (((Fintype.card α - ni).choose nj : ℝ)
            * RH (U.card - 1) (Fintype.card α - U.card) (ni - 1)
          - ∑ J ∈ Finset.range (nj + 1),
              ((U.card - 1 - (A p ∩ U).card).choose J : ℝ)
                * ((Fintype.card α - U.card - (A p \ U).card).choose (nj - J) : ℝ)
                * RH (U.card - 1 - J) (Fintype.card α - U.card - (nj - J)) (ni - 1))
          / (bivCount α ni nj : ℝ)
        = ((ni : ℝ) / (Fintype.card α : ℝ)) *
            (fHyp (U.card - 1) (Fintype.card α - U.card) (ni - 1)
              - piCross A nj p * ∑ J ∈ Finset.range (nj + 1),
                  hCross A U nj p J *
                    fHyp (U.card - 1 - J) (Fintype.card α - U.card - (nj - J)) (ni - 1)) := by
    intro p hp
    rw [sub_div, first_term_norm U p ni nj hp hni hN, Finset.sum_div]
    rw [Finset.sum_congr rfl (fun J hJ => second_term_norm A hirr U p ni nj J hp hni hN
      (by simpa [Nat.lt_succ_iff] using hJ)), ← Finset.mul_sum]
    ring
  rw [Finset.sum_congr rfl hterm, ← Finset.mul_sum]
  unfold muCross
  ring

end PermFreeG