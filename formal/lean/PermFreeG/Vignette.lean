import PermFreeG.ReducedSampleCross

open Finset
open scoped BigOperators

/-!
# Theorems 5--7 in the notation of the vignettes

The proofs in `ReducedSample.lean` and `ReducedSampleCross.lean` use forms that are
convenient in Lean (`|A_p ∩ U|`, half an ordered-pair sum, set differences).  This
module restates the three reduced-sample theorems with every quantity written
exactly as in `vignettes/derivation-rs.Rmd` and `vignettes/derivation-rs-cross.Rmd`,
and proves each restatement from the corresponding theorem.

* `rs_expected_G_vignette`: **Theorem 5**, with `a_p = |A_p ∩ (U \ {p})|` and
  `c_p = |A_p ∩ Uᶜ|`;
* `rs_second_moment_G_vignette`, `rs_variance_G_vignette`: **Theorem 6**, with
  additionally `X_pq = |(A_p ∪ A_q) ∩ (U \ {p, q})|`, `Y_pq = |(A_p ∪ A_q) ∩ Uᶜ|`
  and `W(k)` a sum over pairs `p < q` (any linear order on the locations);
* `rs_expected_Gcross_vignette`: **Theorem 7**, with `a_p = |A_p|`,
  `c_p = |A_p ∩ U|`, the censored non-neighbour count `N - u - a_p + c_p` and the
  inner `B = N - n_j - u + J`.

Natural-number subtraction truncates at `0`, so the two Theorem 7 expressions are
written with the additions first: `N - u + c_p - a_p` and `N + J - n_j - u`.  The
first is always the true count.  The second equals the integer `N - n_j - u + J`
whenever the weight `h_p(J)` is nonzero; when it is not, the term is `0` whatever
`B` is (`muV_eq`).
-/

noncomputable section

namespace PermFreeG

/-! ## Theorem 5 -/

section Mean

variable {α : Type*} [Fintype α] [DecidableEq α]

/-- `a_p = |A_p ∩ (U \ {p})|`, the surviving neighbours of `p`. -/
def aV (A : α → Finset α) (U : Finset α) (p : α) : ℕ := (A p ∩ (U \ {p})).card

/-- `c_p = |A_p ∩ Uᶜ|`, the censored neighbours of `p`. -/
def cV (A : α → Finset α) (U : Finset α) (p : α) : ℕ := (A p ∩ Uᶜ).card

/-- `V_p(k) = T_{s_u-1,k-1}(a_p) T_{C,n-k}(c_p)` (Lemma 4). -/
def VV (A : α → Finset α) (U : Finset α) (n : ℕ) (p : α) (k : ℕ) : ℝ :=
  T (U.card - 1) (k - 1) (aV A U p) * T (Fintype.card α - U.card) (n - k) (cV A U p)

/-- `D(k) = (k / s_u) ∑_{p ∈ U} (1 - V_p(k))` (Lemma 5). -/
def DV (A : α → Finset α) (U : Finset α) (n k : ℕ) : ℝ :=
  (k : ℝ) / (U.card : ℝ) * ∑ p ∈ U, (1 - VV A U n p k)

/-- `S_1 = ∑_{k ≥ 1} P_k D(k) / k` (`P_k = 0` for `k > n`). -/
def S1V (A : α → Finset α) (U : Finset α) (n : ℕ) : ℝ :=
  ∑ k ∈ Finset.Icc 1 n, Pk U n k * DV A U n k / (k : ℝ)

omit [Fintype α] in
lemma aV_eq (A : α → Finset α) (hirr : ∀ p, p ∉ A p) (U : Finset α) (p : α) :
    aV A U p = (A p ∩ U).card := by
  unfold aV; congr 1; ext q
  simp only [Finset.mem_inter, Finset.mem_sdiff, Finset.mem_singleton]
  constructor
  · rintro ⟨h1, h2, _⟩; exact ⟨h1, h2⟩
  · rintro ⟨h1, h2⟩
    exact ⟨h1, h2, fun h => by subst h; exact hirr _ h1⟩

lemma cV_eq (A : α → Finset α) (U : Finset α) (p : α) : cV A U p = (A p \ U).card := by
  unfold cV; rw [Finset.sdiff_eq_inter_compl]

lemma VV_eq (A : α → Finset α) (hirr : ∀ p, p ∉ A p) (U : Finset α) (n : ℕ) (p : α)
    (k : ℕ) : VV A U n p k = Vrs A U n p k := by
  unfold VV Vrs; rw [aV_eq A hirr, cV_eq]

lemma DV_eq (A : α → Finset α) (hirr : ∀ p, p ∉ A p) (U : Finset α) (n k : ℕ) :
    DV A U n k = Drs A U n k := by
  unfold DV Drs; simp_rw [VV_eq A hirr]

lemma S1V_eq (A : α → Finset α) (hirr : ∀ p, p ∉ A p) (U : Finset α) (n : ℕ) :
    S1V A U n = S1rs A U n := by
  unfold S1V S1rs; simp_rw [DV_eq A hirr]

/-- **Theorem 5, vignette notation:** `E[G_rs | Y > 0] = S_1 / P_pos`. -/
theorem rs_expected_G_vignette (A : α → Finset α) (hirr : ∀ p, p ∉ A p) (U : Finset α)
    (n : ℕ) (hnN : n ≤ Fintype.card α) :
    condAvgPos U n (Grs A U) = S1V A U n / Ppos U n := by
  rw [S1V_eq A hirr]; exact rs_expected_G A hirr U n hnN

end Mean

/-! ## Theorem 6 -/

section Variance

variable {α : Type*} [Fintype α] [LinearOrder α]

/-- `X_pq = |(A_p ∪ A_q) ∩ (U \ {p, q})|`. -/
def XV (A : α → Finset α) (U : Finset α) (p q : α) : ℕ := ((A p ∪ A q) ∩ (U \ {p, q})).card

/-- `Y_pq = |(A_p ∪ A_q) ∩ Uᶜ|`. -/
def YV (A : α → Finset α) (U : Finset α) (p q : α) : ℕ := ((A p ∪ A q) ∩ Uᶜ).card

/-- `f_p(k) = T_{s_u-2,k-2}(a_p) T_{C,n-k}(c_p)` (Lemma 6). -/
def fV (A : α → Finset α) (U : Finset α) (n : ℕ) (p : α) (k : ℕ) : ℝ :=
  T (U.card - 2) (k - 2) (aV A U p) * T (Fintype.card α - U.card) (n - k) (cV A U p)

/-- `g_pq(k) = T_{s_u-2,k-2}(X_pq) T_{C,n-k}(Y_pq)` (Lemma 6). -/
def gV (A : α → Finset α) (U : Finset α) (n : ℕ) (p q : α) (k : ℕ) : ℝ :=
  T (U.card - 2) (k - 2) (XV A U p q) * T (Fintype.card α - U.card) (n - k) (YV A U p q)

/-- `A(k) = ∑_{p ∈ U} (s_u - 1 - a_p) f_p(k)` (Lemma 7). -/
def AV (A : α → Finset α) (U : Finset α) (n k : ℕ) : ℝ :=
  ∑ p ∈ U, ((U.card : ℝ) - 1 - (aV A U p : ℝ)) * fV A U n p k

/-- `W(k) = ∑_{p < q, non-neighbours} g_pq(k)` over surviving pairs (Lemma 7). -/
def WV (A : α → Finset α) (U : Finset α) (n k : ℕ) : ℝ :=
  ∑ p ∈ U, ∑ q ∈ U.filter (fun q => p < q ∧ q ∉ A p), gV A U n p q k

/-- `S_{2a} = ∑_{k ≥ 1} P_k D(k) / k²`. -/
def S2aV (A : α → Finset α) (U : Finset α) (n : ℕ) : ℝ :=
  ∑ k ∈ Finset.Icc 1 n, Pk U n k * DV A U n k / (k : ℝ) ^ 2

/-- `S_{2b} = ∑_{k ≥ 1} P_k (k-1)/k A(k)`. -/
def S2bV (A : α → Finset α) (U : Finset α) (n : ℕ) : ℝ :=
  ∑ k ∈ Finset.Icc 1 n, Pk U n k * (((k : ℝ) - 1) / (k : ℝ)) * AV A U n k

/-- `W_tot = ∑_{k ≥ 1} P_k (k-1)/k W(k)`. -/
def WtotV (A : α → Finset α) (U : Finset α) (n : ℕ) : ℝ :=
  ∑ k ∈ Finset.Icc 1 n, Pk U n k * (((k : ℝ) - 1) / (k : ℝ)) * WV A U n k

/-- `S_2 = S_{2a} + (P_pos - E_1) - 2 S_{2b}/(s_u(s_u-1)) + 2 W_tot/(s_u(s_u-1))`. -/
def S2V (A : α → Finset α) (U : Finset α) (n : ℕ) : ℝ :=
  S2aV A U n + (Ppos U n - E1rs U n)
    - 2 * S2bV A U n / ((U.card : ℝ) * ((U.card : ℝ) - 1))
    + 2 * WtotV A U n / ((U.card : ℝ) * ((U.card : ℝ) - 1))

omit [Fintype α] in
/-- A sum over pairs `p < q` of a symmetric kernel on a symmetric relation is half
the sum over ordered pairs `q ≠ p`. -/
lemma sum_lt_eq_half (U : Finset α) (P : α → α → Prop) [DecidableRel P]
    (hP : ∀ p q, P p q → P q p) (g : α → α → ℝ) (hg : ∀ p q, P p q → g p q = g q p) :
    ∑ p ∈ U, ∑ q ∈ U.filter (fun q => p < q ∧ P p q), g p q
      = (1 / 2) * ∑ p ∈ U, ∑ q ∈ U.filter (fun q => q ≠ p ∧ P p q), g p q := by
  have hswap : ∑ p ∈ U, ∑ q ∈ U.filter (fun q => q < p ∧ P p q), g p q
      = ∑ p ∈ U, ∑ q ∈ U.filter (fun q => p < q ∧ P p q), g p q := by
    simp only [Finset.sum_filter]
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl; intro p _; apply Finset.sum_congr rfl; intro q _
    split_ifs with h1 h2 h2
    · exact hg _ _ h1.2
    · exact absurd ⟨h1.1, hP _ _ h1.2⟩ h2
    · exact absurd ⟨h2.1, hP _ _ h2.2⟩ h1
    · rfl
  have hsplit : ∀ p ∈ U, ∑ q ∈ U.filter (fun q => q ≠ p ∧ P p q), g p q
      = ∑ q ∈ U.filter (fun q => p < q ∧ P p q), g p q
        + ∑ q ∈ U.filter (fun q => q < p ∧ P p q), g p q := by
    intro p _
    simp only [Finset.sum_filter, ← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl; intro q _
    rcases lt_trichotomy p q with h | h | h
    · simp [h, h.ne', lt_asymm h]
    · subst h; simp
    · simp [h, h.ne, lt_asymm h]
  rw [Finset.sum_congr rfl hsplit, Finset.sum_add_distrib, hswap]; ring

omit [Fintype α] in
lemma XV_eq (A : α → Finset α) (hirr : ∀ p, p ∉ A p) (hsym : ∀ p q, q ∈ A p → p ∈ A q)
    (U : Finset α) (p q : α) (hq : q ∉ A p) :
    XV A U p q = ((A p ∪ A q) ∩ U).card := by
  unfold XV; congr 1; ext x
  simp only [Finset.mem_inter, Finset.mem_union, Finset.mem_sdiff, Finset.mem_insert,
    Finset.mem_singleton]
  constructor
  · rintro ⟨h1, h2, _⟩; exact ⟨h1, h2⟩
  · rintro ⟨h1, h2⟩
    refine ⟨h1, h2, ?_⟩
    rintro (h | h) <;> subst h
    · rcases h1 with h | h
      · exact hirr _ h
      · exact hq (hsym _ _ h)
    · rcases h1 with h | h
      · exact hq h
      · exact hirr _ h

lemma YV_eq (A : α → Finset α) (U : Finset α) (p q : α) :
    YV A U p q = ((A p ∪ A q) \ U).card := by
  unfold YV; rw [Finset.sdiff_eq_inter_compl]

lemma fV_eq (A : α → Finset α) (hirr : ∀ p, p ∉ A p) (U : Finset α) (n : ℕ) (p : α)
    (k : ℕ) : fV A U n p k = fRs A U n p k := by
  unfold fV fRs; rw [aV_eq A hirr, cV_eq]

lemma gV_eq (A : α → Finset α) (hirr : ∀ p, p ∉ A p) (hsym : ∀ p q, q ∈ A p → p ∈ A q)
    (U : Finset α) (n : ℕ) (p q : α) (k : ℕ) (hq : q ∉ A p) :
    gV A U n p q k = gRs A U n p q k := by
  unfold gV gRs; rw [XV_eq A hirr hsym U p q hq, YV_eq]

lemma AV_eq (A : α → Finset α) (hirr : ∀ p, p ∉ A p) (U : Finset α) (n k : ℕ) :
    AV A U n k = Ark A U n k := by
  unfold AV Ark; simp_rw [aV_eq A hirr, fV_eq A hirr]

lemma WV_eq (A : α → Finset α) (hirr : ∀ p, p ∉ A p) (hsym : ∀ p q, q ∈ A p → p ∈ A q)
    (U : Finset α) (n k : ℕ) : WV A U n k = Wrk A U n k := by
  have hcongr : WV A U n k
      = ∑ p ∈ U, ∑ q ∈ U.filter (fun q => p < q ∧ q ∉ A p), gRs A U n p q k := by
    unfold WV
    apply Finset.sum_congr rfl; intro p _
    apply Finset.sum_congr rfl; intro q hq
    exact gV_eq A hirr hsym U n p q k (Finset.mem_filter.mp hq).2.2
  rw [hcongr, Wrk]
  exact sum_lt_eq_half U (fun p q => q ∉ A p) (fun p q h h' => h (hsym _ _ h'))
    (fun p q => gRs A U n p q k) (fun p q _ => by unfold gRs; rw [Finset.union_comm])

lemma S2V_eq (A : α → Finset α) (hirr : ∀ p, p ∉ A p) (hsym : ∀ p q, q ∈ A p → p ∈ A q)
    (U : Finset α) (n : ℕ) : S2V A U n = S2rs A U n := by
  unfold S2V S2rs S2aV S2a S2bV S2b WtotV Wtot
  simp_rw [DV_eq A hirr, AV_eq A hirr, WV_eq A hirr hsym]

/-- **Theorem 6, second moment, vignette notation:** `E[G_rs² | Y > 0] = S_2 / P_pos`. -/
theorem rs_second_moment_G_vignette (A : α → Finset α) (hirr : ∀ p, p ∉ A p)
    (hsym : ∀ p q, q ∈ A p → p ∈ A q) (U : Finset α)
    (n : ℕ) (hnN : n ≤ Fintype.card α) :
    condAvgPos U n (fun S => Grs A U S ^ 2) = S2V A U n / Ppos U n := by
  rw [S2V_eq A hirr hsym]; exact rs_second_moment_G A hirr hsym U n hnN

/-- **Theorem 6, vignette notation:**
`Var(G_rs | Y > 0) = S_2 / P_pos - (S_1 / P_pos)²`. -/
theorem rs_variance_G_vignette (A : α → Finset α) (hirr : ∀ p, p ∉ A p)
    (hsym : ∀ p q, q ∈ A p → p ∈ A q) (U : Finset α)
    (n : ℕ) (hnN : n ≤ Fintype.card α) :
    condVarPos U n (Grs A U) = S2V A U n / Ppos U n - (S1V A U n / Ppos U n) ^ 2 := by
  rw [S2V_eq A hirr hsym, S1V_eq A hirr]; exact rs_variance_G A hirr hsym U n hnN

end Variance

/-! ## Theorem 7 -/

section CrossMean

variable {α : Type*} [Fintype α] [DecidableEq α]

/-- `h_p(J) = C(u-1-c_p, J) C(N-u-a_p+c_p, n_j-J) / C(N-1-a_p, n_j)` with
`a_p = |A_p|` and `c_p = |A_p ∩ U|`; `N - u - a_p + c_p` is written
`N - u + c_p - a_p` so that no intermediate value is truncated. -/
def hV (A : α → Finset α) (U : Finset α) (nj : ℕ) (p : α) (J : ℕ) : ℝ :=
  ((U.card - 1 - (A p ∩ U).card).choose J : ℝ)
    * ((Fintype.card α - U.card + (A p ∩ U).card - (A p).card).choose (nj - J) : ℝ)
    / ((Fintype.card α - 1 - (A p).card).choose nj : ℝ)

/-- The closed form of Theorem 7 as printed, with `m = n_i - 1` and
`B = N - n_j - u + J` written `N + J - n_j - u`. -/
def muV (A : α → Finset α) (U : Finset α) (ni nj : ℕ) : ℝ :=
  (1 / PposCross U ni) * ((ni : ℝ) / (Fintype.card α : ℝ)) *
    ∑ p ∈ U, (fHyp (U.card - 1) (Fintype.card α - U.card) (ni - 1)
      - piCross A nj p * ∑ J ∈ Finset.range (nj + 1),
          hV A U nj p J * fHyp (U.card - 1 - J) (Fintype.card α + J - nj - U.card) (ni - 1))

/-- The printed form agrees with `muCross`: the censored count is the same number,
and the two forms of `B` agree on every `J` whose weight `h_p(J)` is nonzero. -/
lemma muV_eq (A : α → Finset α) (U : Finset α) (ni nj : ℕ) :
    muV A U ni nj = muCross A U ni nj := by
  have hu : U.card ≤ Fintype.card α := Finset.card_le_univ U
  have key : ∀ p ∈ U,
      ∑ J ∈ Finset.range (nj + 1),
          hV A U nj p J * fHyp (U.card - 1 - J) (Fintype.card α + J - nj - U.card) (ni - 1)
        = ∑ J ∈ Finset.range (nj + 1),
          hCross A U nj p J
            * fHyp (U.card - 1 - J) (Fintype.card α - U.card - (nj - J)) (ni - 1) := by
    intro p _
    apply Finset.sum_congr rfl; intro J hJ
    have hJn : J ≤ nj := Nat.lt_succ_iff.mp (Finset.mem_range.mp hJ)
    have ha : (A p).card = (A p ∩ U).card + (A p \ U).card := by
      have := Finset.card_sdiff_add_card_inter (A p) U; omega
    have hcens : Fintype.card α - U.card + (A p ∩ U).card - (A p).card
        = Fintype.card α - U.card - (A p \ U).card := by omega
    unfold hV hCross
    rw [hcens]
    by_cases hB : nj - J ≤ Fintype.card α - U.card - (A p \ U).card
    · have hBeq : Fintype.card α + J - nj - U.card = Fintype.card α - U.card - (nj - J) := by
        omega
      rw [hBeq]
    · have h0 : (Fintype.card α - U.card - (A p \ U).card).choose (nj - J) = 0 :=
        Nat.choose_eq_zero_of_lt (by omega)
      simp [h0]
  unfold muV muCross
  rw [Finset.sum_congr rfl (fun p hp => by rw [key p hp])]

/-- **Theorem 7, vignette notation:** `E[Z / Y | Y > 0] = μ(r)`. -/
theorem rs_expected_Gcross_vignette (A : α → Finset α) (hirr : ∀ p, p ∉ A p)
    (U : Finset α) (ni nj : ℕ) (hni : 1 ≤ ni) (hN : ni + nj ≤ Fintype.card α) :
    condAvgPosCross U ni nj (Gcr A U) = muV A U ni nj := by
  rw [muV_eq]; exact rs_expected_Gcross A hirr U ni nj hni hN

end CrossMean

end PermFreeG
