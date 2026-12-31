import Pepin.Correctness

/-!
# The bucket sizes `pepin_correct` assumes exist

From one uniform number `u` in `(0, 1)`, take as the bucket size at each set and level the
`u`-quantile of the Poisson law it should have. Each size then has exactly that law, and since
the Poisson quantile grows with the mean, the sizes shrink as the level goes up. So the
hypotheses of `pepin_correct` can be met, and `pepin_correct_quantile` is the theorem for
these sizes.
-/

namespace Pepin

open Real Finset MeasureTheory Arlib.Probability

/-- `Pr[X < k]` for `X ~ Poisson(μ)`. -/
noncomputable def cdfLt (μ : ℝ) (k : ℕ) : ℝ := ∑ i ∈ range k, poissonPMF μ i

lemma cdfLt_succ (μ : ℝ) (k : ℕ) : cdfLt μ (k + 1) = cdfLt μ k + poissonPMF μ k :=
  sum_range_succ _ _

lemma cdfLt_mono {μ : ℝ} (hμ : 0 ≤ μ) : Monotone (cdfLt μ) :=
  monotone_nat_of_le_succ fun k => by rw [cdfLt_succ]; linarith [poissonPMF_nonneg hμ k]

lemma cdfLt_le_one {μ : ℝ} (hμ : 0 ≤ μ) (k : ℕ) : cdfLt μ k ≤ 1 := by
  rw [← tsum_poissonPMF μ]
  exact sum_le_tsum _ (fun i _ => poissonPMF_nonneg hμ i) (summable_poissonPMF μ)

lemma exists_lt_cdfLt (μ : ℝ) {u : ℝ} (hu : u < 1) : ∃ k, u < cdfLt μ k :=
  ((hasSum_poissonPMF μ).tendsto_sum_nat.eventually (lt_mem_nhds hu)).exists

lemma cdfLt_add_eq {μ ν : ℝ} (k : ℕ) :
    cdfLt (μ + ν) k = ∑ a ∈ range k, poissonPMF μ a * cdfLt ν (k - a) := by
  induction k with
  | zero => simp [cdfLt]
  | succ k ih =>
    rw [cdfLt_succ, ih, ← poissonPMF_conv, sum_range_succ, sum_range_succ (fun a => _ * _)]
    have : ∀ a ∈ range k, poissonPMF μ a * cdfLt ν (k + 1 - a) =
        poissonPMF μ a * cdfLt ν (k - a) + poissonPMF μ a * poissonPMF ν (k - a) := by
      intro a ha
      rw [show k + 1 - a = k - a + 1 by simp only [mem_range] at ha; omega, cdfLt_succ]
      ring
    rw [sum_congr rfl this, sum_add_distrib]
    simp [cdfLt]
    ring

/-- A larger mean makes `X < k` less likely. -/
lemma cdfLt_anti {μ ν : ℝ} (hμ : 0 ≤ μ) (hν : 0 ≤ ν) (k : ℕ) :
    cdfLt (μ + ν) k ≤ cdfLt μ k := by
  rw [cdfLt_add_eq, cdfLt]
  exact sum_le_sum fun a _ =>
    mul_le_of_le_one_right (poissonPMF_nonneg hμ a) (cdfLt_le_one hν _)

/-- The `u`-quantile of `Poisson(μ)`. -/
noncomputable def quantile (μ u : ℝ) : ℕ := sInf {k | u ≤ cdfLt μ (k + 1)}

lemma quantile_mem {μ u : ℝ} (hμ : 0 ≤ μ) (hu1 : u < 1) :
    u ≤ cdfLt μ (quantile μ u + 1) := by
  obtain ⟨k, hk⟩ := exists_lt_cdfLt μ hu1
  have hne : {k | u ≤ cdfLt μ (k + 1)}.Nonempty :=
    ⟨k, hk.le.trans (cdfLt_mono hμ (Nat.le_succ k))⟩
  exact Nat.sInf_mem hne

lemma quantile_eq_iff {μ u : ℝ} (hμ : 0 ≤ μ) (hu0 : 0 < u) (hu1 : u < 1) (k : ℕ) :
    quantile μ u = k ↔ cdfLt μ k < u ∧ u ≤ cdfLt μ (k + 1) := by
  constructor
  · rintro rfl
    refine ⟨?_, quantile_mem hμ hu1⟩
    rcases Nat.eq_zero_or_pos (quantile μ u) with h | h
    · rw [h]; simpa [cdfLt] using hu0
    · by_contra hc
      push_neg at hc
      have hmem : quantile μ u - 1 ∈ {k | u ≤ cdfLt μ (k + 1)} := by
        show u ≤ cdfLt μ (quantile μ u - 1 + 1)
        rwa [Nat.sub_add_cancel h]
      have := Nat.sInf_le hmem
      unfold quantile at h this
      omega
  · rintro ⟨h1, h2⟩
    apply le_antisymm (Nat.sInf_le h2)
    show k ≤ quantile μ u
    by_contra hlt
    push_neg at hlt
    have := quantile_mem hμ hu1
    have := cdfLt_mono hμ (show quantile μ u + 1 ≤ k by omega)
    linarith

/-- The quantile grows with the mean. -/
lemma quantile_mono {μ ν u : ℝ} (hμ : 0 ≤ μ) (hμν : μ ≤ ν) (hu1 : u < 1) :
    quantile μ u ≤ quantile ν u := by
  apply Nat.sInf_le
  show u ≤ cdfLt μ (quantile ν u + 1)
  have h := cdfLt_anti hμ (sub_nonneg.mpr hμν) (quantile ν u + 1)
  rw [add_sub_cancel] at h
  exact (quantile_mem (hμ.trans hμν) hu1).trans h

/-- `u` moved into `(0, 1)`, which changes nothing on `(0, 1)`. -/
noncomputable def clampU (u : ℝ) : ℝ := if u ∈ Set.Ioo 0 1 then u else 1 / 2

lemma clampU_mem (u : ℝ) : clampU u ∈ Set.Ioo (0 : ℝ) 1 := by
  unfold clampU
  split_ifs with h
  · exact h
  · constructor <;> norm_num

variable {Ω : Type*} [DecidableEq Ω]

/-- The bucket size after set `i` at level `j`, from the uniform number `u`. -/
noncomputable def quantileSz (S : ℕ → Finset Ω) (c : ℝ) (u : ℝ) (i j : ℕ) : ℕ :=
  quantile ((seen S i).card * rate c j) (clampU u)

/-- The uniform law on `(0, 1)`. -/
noncomputable def unif : Measure ℝ := volume.restrict (Set.Ioo 0 1)

instance : IsProbabilityMeasure unif :=
  ⟨by simp [unif, Measure.restrict_apply MeasurableSet.univ, Real.volume_Ioo]⟩

lemma quantileSz_anti (S : ℕ → Finset Ω) {c : ℝ} (hc : 0 < c) (u : ℝ) (i : ℕ) :
    Antitone (quantileSz S c u i) := by
  intro j j' hjj'
  have hr : rate c j' ≤ rate c j := by
    unfold rate
    exact div_le_div_of_nonneg_left hc.le (by positivity)
      (pow_le_pow_right₀ (by norm_num) hjj')
  exact quantile_mono (mul_nonneg (Nat.cast_nonneg _) (by unfold rate; positivity))
    (mul_le_mul_of_nonneg_left hr (Nat.cast_nonneg _)) (clampU_mem u).2

lemma volume_Ioc_inter {a b : ℝ} (ha : 0 ≤ a) (hb : b ≤ 1) :
    volume (Set.Ioc a b ∩ Set.Ioo 0 1) = ENNReal.ofReal (b - a) := by
  apply le_antisymm
  · rw [← Real.volume_Ioc]; exact measure_mono Set.inter_subset_left
  · rw [← Real.volume_Ioo]
    apply measure_mono
    intro x ⟨h1, h2⟩
    exact ⟨⟨h1, h2.le⟩, ⟨by linarith, by linarith⟩⟩

lemma quantileSz_law (S : ℕ → Finset Ω) {c : ℝ} (hc : 0 < c) (i j k : ℕ) :
    unif {u | quantileSz S c u i j = k} =
      ENNReal.ofReal (poissonPMF ((seen S i).card * rate c j) k) := by
  set μ := ((seen S i).card : ℝ) * rate c j
  have hμ : 0 ≤ μ := mul_nonneg (Nat.cast_nonneg _) (by unfold rate; positivity)
  have hset : {u | quantileSz S c u i j = k} ∩ Set.Ioo 0 1 =
      Set.Ioc (cdfLt μ k) (cdfLt μ (k + 1)) ∩ Set.Ioo 0 1 := by
    ext u
    simp only [Set.mem_inter_iff, Set.mem_setOf_eq, Set.mem_Ioc]
    constructor
    · rintro ⟨h, hu⟩
      have hcl : clampU u = u := by simp [clampU, hu]
      simp only [quantileSz, hcl] at h
      exact ⟨(quantile_eq_iff hμ hu.1 hu.2 k).mp h, hu⟩
    · rintro ⟨h, hu⟩
      have hcl : clampU u = u := by simp [clampU, hu]
      simp only [quantileSz, hcl]
      exact ⟨(quantile_eq_iff hμ hu.1 hu.2 k).mpr h, hu⟩
  rw [unif, Measure.restrict_apply' measurableSet_Ioo, hset,
    volume_Ioc_inter (show 0 ≤ cdfLt μ k from sum_nonneg fun i _ => poissonPMF_nonneg hμ i)
      (cdfLt_le_one hμ _), cdfLt_succ]
  congr 1
  ring

/-- `pepin_correct` for the bucket sizes above. -/
theorem pepin_correct_quantile (S : ℕ → Finset Ω) {ε δ c : ℝ} (T : ℕ)
    (hε0 : 0 < ε) (hε1 : ε ≤ 1) (hδ0 : 0 < δ) (hδ1 : δ ≤ 1) (hc : accThr ε δ / 4 ≤ c) :
    unif {u | estimate ε δ c S (quantileSz S c u) T ∉
      Set.Icc ((1 - ε) * (seen S T).card) ((1 + ε) * (seen S T).card)} ≤ ENNReal.ofReal δ := by
  have hA : 0 < accThr ε δ := by
    have : 1 < 8 / δ := by rw [lt_div_iff₀ hδ0]; linarith
    have := Real.log_pos this
    unfold accThr; positivity
  have hcpos : 0 < c := by linarith
  exact pepin_correct unif S T (quantileSz S c) hε0 hε1 hδ0 hδ1 hc
    (quantileSz_anti S hcpos) (fun i _ j k => quantileSz_law S hcpos i j k)

end Pepin
