import Arlib.Probability.Poisson
import Mathlib

/-! The three Poisson tail bounds the correctness proof uses. -/

namespace Pepin

open Real Arlib.Probability

lemma two_mul_div_le_log_one_add {x : ℝ} (hx : 0 ≤ x) : 2 * x / (2 + x) ≤ log (1 + x) := by
  let f : ℝ → ℝ := fun y => log (1 + y) - 2 * y / (2 + y)
  have hcont : ContinuousOn f (Set.Ici 0) := by
    apply ContinuousOn.sub
    · exact ContinuousOn.log (continuousOn_const.add continuousOn_id)
        (fun y hy => by simp only [Set.mem_Ici] at hy; linarith)
    · exact ContinuousOn.div (continuousOn_const.mul continuousOn_id)
        (continuousOn_const.add continuousOn_id)
        (fun y hy => by simp only [Set.mem_Ici] at hy; linarith)
  have hderiv : ∀ y ∈ interior (Set.Ici (0 : ℝ)),
      HasDerivWithinAt f (1 / (1 + y) - (2 * 1 * (2 + y) - 2 * y * 1) / (2 + y) ^ 2)
        (interior (Set.Ici 0)) y := by
    intro y hy
    rw [interior_Ici, Set.mem_Ioi] at hy
    apply HasDerivAt.hasDerivWithinAt
    apply HasDerivAt.sub
    · have := ((hasDerivAt_id y).const_add 1).log (by simp; linarith)
      simpa using this
    · have h1 : HasDerivAt (fun y : ℝ => 2 * y) (2 * 1) y := (hasDerivAt_id y).const_mul 2
      have h2 : HasDerivAt (fun y : ℝ => 2 + y) 1 y := (hasDerivAt_id y).const_add 2
      exact h1.div h2 (by linarith)
  have hnonneg : ∀ y ∈ interior (Set.Ici (0 : ℝ)),
      0 ≤ 1 / (1 + y) - (2 * 1 * (2 + y) - 2 * y * 1) / (2 + y) ^ 2 := by
    intro y hy
    rw [interior_Ici, Set.mem_Ioi] at hy
    have h1 : 0 < 1 + y := by linarith
    have h2 : 0 < (2 + y) ^ 2 := by positivity
    rw [div_sub_div _ _ h1.ne' h2.ne', le_div_iff₀ (mul_pos h1 h2)]
    nlinarith [sq_nonneg y]
  have hmono : MonotoneOn f (Set.Ici 0) :=
    monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ici 0) hcont hderiv hnonneg
  have := hmono (Set.mem_Ici.mpr le_rfl) (Set.mem_Ici.mpr hx) hx
  simp only [f, add_zero, log_one, mul_zero, zero_div, sub_zero] at this
  linarith

/-- Upper deviation: `Pr[X > (1+ε)μ] ≤ exp(-ε²μ/3)`. -/
lemma tail_upper {μ ε : ℝ} (hμ : 0 ≤ μ) (hε0 : 0 < ε) (hε1 : ε ≤ 1) :
    ∑' k : ℕ, (if (1 + ε) * μ < (k : ℝ) then poissonPMF μ k else 0)
      ≤ exp (-(ε ^ 2 * μ / 3)) := by
  have hle : ∑' k : ℕ, (if (1 + ε) * μ < (k : ℝ) then poissonPMF μ k else 0)
      ≤ ∑' k : ℕ, (if μ + ε * μ ≤ (k : ℝ) then poissonPMF μ k else 0) := by
    refine tsum_le_tsum (fun k => ?_) (summable_ite_poissonPMF hμ _)
      (summable_ite_poissonPMF hμ _)
    by_cases h : (1 + ε) * μ < (k : ℝ)
    · have : μ + ε * μ ≤ (k : ℝ) := by linarith
      simp [h, this]
    · simp only [h, if_false]
      split_ifs <;> simp [poissonPMF_nonneg hμ]
  refine hle.trans ((poisson_upper_tail_tilt (a := ε * μ) (s := log (1 + ε)) hμ
    (Real.log_pos (by linarith))).trans ?_)
  rw [exp_log (by linarith)]
  apply exp_le_exp.mpr
  have hlog := two_mul_div_le_log_one_add hε0.le
  have hkey : ε + ε ^ 2 / 3 ≤ (1 + ε) * log (1 + ε) := by
    have h2 : ε + ε ^ 2 / 3 ≤ (1 + ε) * (2 * ε / (2 + ε)) := by
      rw [← mul_div_assoc, le_div_iff₀ (by linarith)]
      nlinarith [sq_nonneg ε]
    exact h2.trans (mul_le_mul_of_nonneg_left hlog (by linarith))
  nlinarith [mul_le_mul_of_nonneg_left hkey hμ]

/-- Lower deviation: `Pr[X < (1-ε)μ] ≤ exp(-ε²μ/2)`. -/
lemma tail_lower {μ ε : ℝ} (hμ : 0 ≤ μ) (hε0 : 0 < ε) (hε1 : ε ≤ 1) :
    ∑' k : ℕ, (if (k : ℝ) < (1 - ε) * μ then poissonPMF μ k else 0)
      ≤ exp (-(ε ^ 2 * μ / 2)) := by
  rcases hμ.eq_or_lt with h0 | hpos
  · subst h0
    have : ∀ k : ℕ, (if (k : ℝ) < (1 - ε) * 0 then poissonPMF 0 k else 0) = 0 := by
      intro k
      have : ¬ (k : ℝ) < (1 - ε) * 0 := by simp
      simp [this]
    simp only [this, tsum_zero]
    exact (exp_pos _).le
  have hle : ∑' k : ℕ, (if (k : ℝ) < (1 - ε) * μ then poissonPMF μ k else 0)
      ≤ ∑' k : ℕ, (if (k : ℝ) ≤ μ - ε * μ then poissonPMF μ k else 0) := by
    refine tsum_le_tsum (fun k => ?_) (summable_ite_poissonPMF hμ _)
      (summable_ite_poissonPMF hμ _)
    by_cases h : (k : ℝ) < (1 - ε) * μ
    · have : (k : ℝ) ≤ μ - ε * μ := by linarith
      simp [h, this]
    · simp only [h, if_false]
      split_ifs <;> simp [poissonPMF_nonneg hμ]
  refine hle.trans ((poisson_tail_lower hpos (by positivity) (by nlinarith)).trans (le_of_eq ?_))
  congr 1
  field_simp
  ring

/-- Overflow: `Pr[X ≥ th] ≤ exp(μ - th·log 2)`. -/
lemma tail_ge {μ : ℝ} (hμ : 0 ≤ μ) (th : ℝ) :
    ∑' k : ℕ, (if th ≤ (k : ℝ) then poissonPMF μ k else 0) ≤ exp (μ - th * log 2) := by
  have h := poisson_upper_tail_tilt (a := th - μ) hμ (Real.log_pos one_lt_two)
  simp only [add_sub_cancel, exp_log two_pos] at h
  refine h.trans (le_of_eq ?_)
  congr 1
  ring

end Pepin
