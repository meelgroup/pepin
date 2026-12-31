import Pepin.Algorithm
import Pepin.Tails

/-!
# Pepin's estimate is an (ε, δ)-approximation after any number of sets

`pepin_correct`: for any stream `S`, any number of sets `T + 1`, and any random bucket sizes
`sz` with the law the algorithm gives them (Poisson, with mean the number of points seen times
the rate, and fewer copies at higher levels), the estimate after `S T` is within `1 ± ε` of
`|S 0 ∪ … ∪ S T|` except with probability at most `δ`. Nothing depends on how many sets come
after `S T`, so the estimate can be read after any set. `Pepin.Sampler` applies it to the
sampler as Pepin runs it.
-/

namespace Pepin

open Real Finset MeasureTheory Arlib.Probability

variable {Ω : Type*} [DecidableEq Ω]

lemma card_le_card_seen (S : ℕ → Finset Ω) {i T : ℕ} (h : i ≤ T) :
    (S i).card ≤ (seen S T).card :=
  card_le_card (subset_biUnion_of_mem S (mem_range.mpr (by omega)))

lemma seen_mono (S : ℕ → Finset Ω) {i T : ℕ} (h : i ≤ T) : seen S i ⊆ seen S T :=
  biUnion_subset_biUnion_of_subset_left _ (range_subset.mpr (by omega))

lemma accThr_le_thr (ε δ : ℝ) (i : ℕ) : accThr ε δ ≤ thr ε δ i :=
  (le_max_left _ _).trans (Nat.le_ceil _)

lemma step_le_thr (ε δ : ℝ) (i : ℕ) :
    6 * log (2 * ((i : ℝ) + 1) * ((i : ℝ) + 2) / δ) ≤ thr ε δ i :=
  (le_max_right _ _).trans (Nat.le_ceil _)

lemma rate_pos {c : ℝ} (hc : 0 < c) (j : ℕ) : 0 < rate c j := by
  unfold rate; positivity

lemma rate_succ (c : ℝ) (j : ℕ) : rate c (j + 1) = rate c j / 2 := by
  unfold rate; rw [pow_succ]; field_simp

lemma rate_add (c : ℝ) (j k : ℕ) : rate c j = 2 ^ k * rate c (j + k) := by
  unfold rate; rw [pow_add]; field_simp; ring

omit [DecidableEq Ω] in
/-- If the level ends up above `m`, while processing some set the bucket would have held at
least the threshold at level `m`, given that the expected number of new samples at level `m`
was never above it. -/
lemma overflow_of_level_gt (ε δ c : ℝ) (S : ℕ → Finset Ω) (sz : ℕ → ℕ → ℕ) (T m : ℕ)
    (hquick : ∀ i ≤ T, ((S i).card : ℝ) * rate c m ≤ thr ε δ i)
    (h : m < level ε δ c S sz (T + 1)) : ∃ i ≤ T, thr ε δ i ≤ sz i m := by
  by_contra hall
  push_neg at hall
  have hle : ∀ i ≤ T + 1, level ε δ c S sz i ≤ m := by
    intro i
    induction i with
    | zero => intro _; simp [level]
    | succ i ih =>
      intro hi
      have hmem : m ∈ {j | level ε δ c S sz i ≤ j ∧ ((S i).card : ℝ) * rate c j ≤ thr ε δ i ∧
          sz i j < thr ε δ i} := ⟨ih (by omega), hquick i (by omega), hall i (by omega)⟩
      simp only [level, nextLevel]
      exact Nat.sInf_le hmem
  exact absurd (hle (T + 1) le_rfl) (not_le.mpr h)

lemma prob_le_tsum {Ω' : Type*} [MeasurableSpace Ω'] (P : Measure Ω') (X : Ω' → ℕ) {μ : ℝ}
    (hμ : 0 ≤ μ) (hX : ∀ k, P {ω | X ω = k} = ENNReal.ofReal (poissonPMF μ k))
    (Q : ℕ → Prop) [DecidablePred Q] :
    P {ω | Q (X ω)} ≤ ENNReal.ofReal (∑' k, if Q k then poissonPMF μ k else 0) := by
  have hset : {ω | Q (X ω)} = ⋃ k, {ω | X ω = k ∧ Q k} := by
    ext ω; simp
  rw [hset, ENNReal.ofReal_tsum_of_nonneg
    (fun k => by split_ifs <;> simp [poissonPMF_nonneg hμ]) (summable_ite_poissonPMF hμ Q)]
  refine (measure_iUnion_le _).trans (le_of_eq (tsum_congr fun k => ?_))
  by_cases hk : Q k
  · simp [hk, hX]
  · simp [hk]

lemma geom_le {x : ℝ} (hx0 : 0 ≤ x) (hx : x ≤ 1 / 8) (N : ℕ) :
    ∑ k ∈ range N, x ^ k ≤ 8 / 7 := by
  have h := geom_sum_mul x N
  have hxN : 0 ≤ x ^ N := pow_nonneg hx0 N
  have h1 : (∑ k ∈ range N, x ^ k) * (1 - x) ≤ 1 := by nlinarith
  have h2 : 0 ≤ ∑ k ∈ range N, x ^ k := sum_nonneg fun k _ => pow_nonneg hx0 k
  nlinarith

lemma sum_inv_mul_eq (N : ℕ) :
    ∑ i ∈ range N, 1 / (((i : ℝ) + 1) * ((i : ℝ) + 2)) = 1 - 1 / ((N : ℝ) + 1) := by
  induction N with
  | zero => simp
  | succ N ih =>
    rw [sum_range_succ, ih]
    push_cast
    field_simp
    ring

/-- A Poisson count leaves `[(1-ε)μ, (1+ε)μ]` with probability at most `2 exp(-ε²μ/3)`. -/
lemma prob_dev_le {Ω' : Type*} [MeasurableSpace Ω'] (P : Measure Ω') (X : Ω' → ℕ) {μ ε : ℝ}
    (hμ : 0 ≤ μ) (hε0 : 0 < ε) (hε1 : ε ≤ 1)
    (hX : ∀ k, P {ω | X ω = k} = ENNReal.ofReal (poissonPMF μ k)) :
    P {ω | (X ω : ℝ) ∉ Set.Icc ((1 - ε) * μ) ((1 + ε) * μ)} ≤
      ENNReal.ofReal (2 * exp (-(ε ^ 2 * μ / 3))) := by
  refine (prob_le_tsum P X hμ hX (fun k => (k : ℝ) ∉ Set.Icc ((1 - ε) * μ) ((1 + ε) * μ))).trans ?_
  apply ENNReal.ofReal_le_ofReal
  have hsplit : ∀ k : ℕ,
      (if (k : ℝ) ∉ Set.Icc ((1 - ε) * μ) ((1 + ε) * μ) then poissonPMF μ k else 0) ≤
      (if (k : ℝ) < (1 - ε) * μ then poissonPMF μ k else 0) +
      (if (1 + ε) * μ < (k : ℝ) then poissonPMF μ k else 0) := by
    intro k
    have hp := poissonPMF_nonneg hμ k
    by_cases h1 : (k : ℝ) < (1 - ε) * μ
    · have : (k : ℝ) ∉ Set.Icc ((1 - ε) * μ) ((1 + ε) * μ) := fun h => by
        rw [Set.mem_Icc] at h; linarith
      simp only [this, h1, if_true, not_false_eq_true]
      split_ifs <;> linarith
    · by_cases h2 : (1 + ε) * μ < (k : ℝ)
      · have : (k : ℝ) ∉ Set.Icc ((1 - ε) * μ) ((1 + ε) * μ) := fun h => by
          rw [Set.mem_Icc] at h; linarith
        simp only [this, h1, h2, if_true, if_false, not_false_eq_true]
        linarith
      · have : (k : ℝ) ∈ Set.Icc ((1 - ε) * μ) ((1 + ε) * μ) := by
          rw [Set.mem_Icc]; constructor <;> linarith
        simp [this, h1, h2]
  calc (∑' k : ℕ, if (k : ℝ) ∉ Set.Icc ((1 - ε) * μ) ((1 + ε) * μ)
          then poissonPMF μ k else 0)
      ≤ ∑' k : ℕ, ((if (k : ℝ) < (1 - ε) * μ then poissonPMF μ k else 0) +
          (if (1 + ε) * μ < (k : ℝ) then poissonPMF μ k else 0)) :=
        tsum_le_tsum hsplit (summable_ite_poissonPMF hμ _)
          ((summable_ite_poissonPMF hμ _).add (summable_ite_poissonPMF hμ _))
    _ = (∑' k : ℕ, if (k : ℝ) < (1 - ε) * μ then poissonPMF μ k else 0) +
          ∑' k : ℕ, if (1 + ε) * μ < (k : ℝ) then poissonPMF μ k else 0 :=
        tsum_add (summable_ite_poissonPMF hμ _) (summable_ite_poissonPMF hμ _)
    _ ≤ exp (-(ε ^ 2 * μ / 2)) + exp (-(ε ^ 2 * μ / 3)) :=
        add_le_add (tail_lower hμ hε0 hε1) (tail_upper hμ hε0 hε1)
    _ ≤ 2 * exp (-(ε ^ 2 * μ / 3)) := by
        have : exp (-(ε ^ 2 * μ / 2)) ≤ exp (-(ε ^ 2 * μ / 3)) :=
          exp_le_exp.mpr (by nlinarith [mul_nonneg (sq_nonneg ε) hμ])
        linarith

/-- The bucket of set `i` overflows at a level where it expects under half the threshold
with probability at most `δ / (2(i+1)(i+2))`. -/
lemma prob_overflow_le {Ω' : Type*} [MeasurableSpace Ω'] (P : Measure Ω') (X : Ω' → ℕ)
    {μ δ : ℝ} (hμ : 0 ≤ μ) (hδ0 : 0 < δ) (th i : ℕ)
    (hX : ∀ k, P {ω | X ω = k} = ENNReal.ofReal (poissonPMF μ k))
    (hμle : μ < (th : ℝ) / 2)
    (hstep : 6 * log (2 * ((i : ℝ) + 1) * ((i : ℝ) + 2) / δ) ≤ th) :
    P {ω | (th : ℝ) ≤ X ω} ≤ ENNReal.ofReal (δ / 2 * (1 / (((i : ℝ) + 1) * ((i : ℝ) + 2)))) := by
  refine (prob_le_tsum P X hμ hX (fun k => (th : ℝ) ≤ k)).trans ?_
  apply ENNReal.ofReal_le_ofReal
  refine (tail_ge hμ _).trans ?_
  have hlog2 : (2 : ℝ) / 3 < log 2 := by
    have := Real.log_two_gt_d9; norm_num at this ⊢; linarith
  have hthr0 : (0 : ℝ) ≤ th := Nat.cast_nonneg _
  calc exp (μ - (th : ℝ) * log 2)
      ≤ exp (-log (2 * ((i : ℝ) + 1) * ((i : ℝ) + 2) / δ)) := by
        apply exp_le_exp.mpr
        nlinarith [mul_le_mul_of_nonneg_left hlog2.le hthr0]
    _ = δ / 2 * (1 / (((i : ℝ) + 1) * ((i : ℝ) + 2))) := by
        rw [exp_neg, exp_log (by positivity)]
        field_simp
        left; ring

/-- The deviation bounds of the levels below `m + 1` add up to at most `δ/2`, when the
expected bucket at level `m` is at least `A/4`. -/
lemma dev_sum_le {ε δ A c : ℝ} {n m : ℕ} (hδ0 : 0 < δ) (hδ1 : δ ≤ 1) (hr : ∀ j, 0 < rate c j)
    (hx : exp (-(ε ^ 2 * (A / 4) / 3)) = δ / 8) (hA : 0 < A)
    (hlow : A / 4 ≤ (n : ℝ) * rate c m) :
    ∑ j ∈ range (m + 1), 2 * exp (-(ε ^ 2 * ((n : ℝ) * rate c j) / 3)) ≤ δ / 2 := by
  have hterm : ∀ j ∈ range (m + 1),
      2 * exp (-(ε ^ 2 * ((n : ℝ) * rate c j) / 3)) ≤ 2 * (δ / 8) ^ (m + 1 - 1 - j + 1) := by
    intro j hj
    have hjm : j ≤ m := by simp only [mem_range] at hj; omega
    have hrj : (n : ℝ) * rate c j = 2 ^ (m - j) * ((n : ℝ) * rate c m) := by
      rw [rate_add c j (m - j), Nat.add_sub_cancel' hjm]; ring
    have h2 : ((m - j + 1 : ℕ) : ℝ) ≤ 2 ^ (m - j) := by
      have := @Nat.lt_two_pow_self (m - j)
      exact_mod_cast this
    have h3 : ((m - j + 1 : ℕ) : ℝ) * (A / 4) ≤ 2 ^ (m - j) * ((n : ℝ) * rate c m) :=
      mul_le_mul h2 hlow (by positivity) (by have := hr m; positivity)
    rw [← hx, ← Real.exp_nat_mul, show m + 1 - 1 - j + 1 = m - j + 1 by omega]
    gcongr
    rw [hrj]
    nlinarith [mul_le_mul_of_nonneg_left h3 (sq_nonneg ε)]
  have hgeom := geom_le (x := δ / 8) (by positivity) (by linarith) (m + 1)
  calc ∑ j ∈ range (m + 1), 2 * exp (-(ε ^ 2 * ((n : ℝ) * rate c j) / 3))
      ≤ ∑ j ∈ range (m + 1), 2 * (δ / 8) ^ (m + 1 - 1 - j + 1) := sum_le_sum hterm
    _ = ∑ k ∈ range (m + 1), 2 * (δ / 8) ^ (k + 1) :=
        sum_range_reflect (fun k => 2 * (δ / 8) ^ (k + 1)) (m + 1)
    _ = δ / 4 * ∑ k ∈ range (m + 1), (δ / 8) ^ k := by
        rw [mul_sum]; exact sum_congr rfl fun k _ => by ring
    _ ≤ δ / 4 * (8 / 7) := mul_le_mul_of_nonneg_left hgeom (by positivity)
    _ ≤ δ / 2 := by nlinarith

theorem pepin_correct {Ω' : Type*} [MeasurableSpace Ω'] (P : Measure Ω')
    (S : ℕ → Finset Ω) {ε δ c : ℝ} (T : ℕ) (sz : Ω' → ℕ → ℕ → ℕ)
    (hε0 : 0 < ε) (hε1 : ε ≤ 1) (hδ0 : 0 < δ) (hδ1 : δ ≤ 1)
    (hc : accThr ε δ / 4 ≤ c)
    (hanti : ∀ ω i, Antitone (sz ω i))
    (hpois : ∀ i ≤ T, ∀ j k,
      P {ω | sz ω i j = k} = ENNReal.ofReal (poissonPMF ((seen S i).card * rate c j) k)) :
    P {ω | estimate ε δ c S (sz ω) T ∉
      Set.Icc ((1 - ε) * (seen S T).card) ((1 + ε) * (seen S T).card)} ≤ ENNReal.ofReal δ := by
  set A := accThr ε δ with hA
  set n : ℕ := (seen S T).card with hn
  have hApos : 0 < A := by
    have : 1 < 8 / δ := by rw [lt_div_iff₀ hδ0]; linarith
    have := Real.log_pos this
    rw [hA, accThr]; positivity
  have hcpos : 0 < c := by linarith
  have hr := rate_pos hcpos
  rcases Nat.eq_zero_or_pos n with h0 | hnpos
  · -- nothing seen: the bucket is empty, and so is every level above
    have hsub : {ω | estimate ε δ c S (sz ω) T ∉
        Set.Icc ((1 - ε) * (n : ℝ)) ((1 + ε) * (n : ℝ))} ⊆ {ω | sz ω T 0 ≠ 0} := by
      intro ω hω
      simp only [Set.mem_setOf_eq] at hω ⊢
      intro hz
      apply hω
      have : sz ω T (level ε δ c S (sz ω) (T + 1)) = 0 :=
        Nat.eq_zero_of_le_zero (hz ▸ hanti ω T (Nat.zero_le _))
      simp [estimate, this, h0]
    refine (measure_mono hsub).trans ?_
    refine (prob_le_tsum P (fun ω => sz ω T 0) (mul_nonneg (Nat.cast_nonneg _) (hr 0).le)
      (hpois T le_rfl 0) (· ≠ 0)).trans ?_
    have hz : ((n : ℕ) : ℝ) * rate c 0 = 0 := by rw [h0]; simp
    rw [hz]
    have : ∀ k : ℕ, (if k ≠ 0 then poissonPMF 0 k else 0) = 0 := by
      intro k; by_cases hk : k = 0 <;> simp [hk, poissonPMF]
    simp only [this, tsum_zero, ENNReal.ofReal_zero]
    exact zero_le _
  have hnR : (1 : ℝ) ≤ n := by exact_mod_cast hnpos
  have hex : ∃ j, (n : ℝ) * rate c j < A / 4 := by
    obtain ⟨j, hj⟩ : ∃ j : ℕ, 4 * (n : ℝ) * c / A < 2 ^ j :=
      pow_unbounded_of_one_lt _ (by norm_num)
    refine ⟨j, ?_⟩
    rw [div_lt_iff₀ hApos] at hj
    rw [rate, mul_div_assoc', div_lt_iff₀ (by positivity)]
    nlinarith
  set e := Nat.find hex with he
  have he_spec : (n : ℝ) * rate c e < A / 4 := Nat.find_spec hex
  have he0 : 0 < e := by
    rcases Nat.eq_zero_or_pos e with h | h
    · exfalso
      rw [h] at he_spec
      simp only [rate, pow_zero, div_one] at he_spec
      nlinarith
    · exact h
  set m := e - 1 with hm
  have hme : e = m + 1 := by omega
  have hlow : A / 4 ≤ (n : ℝ) * rate c m := by
    have := Nat.find_min hex (show m < e by omega)
    push_neg at this
    exact this
  have hhigh : (n : ℝ) * rate c m < A / 2 := by
    have : rate c e = rate c m / 2 := by rw [hme]; exact rate_succ c m
    rw [this] at he_spec
    linarith
  let Dev : ℕ → Set Ω' := fun j => {ω | (sz ω T j : ℝ) ∉
    Set.Icc ((1 - ε) * ((n : ℝ) * rate c j)) ((1 + ε) * ((n : ℝ) * rate c j))}
  let Big : ℕ → Set Ω' := fun i => {ω | (thr ε δ i : ℝ) ≤ sz ω i m}
  have hsub : {ω | estimate ε δ c S (sz ω) T ∉
      Set.Icc ((1 - ε) * (n : ℝ)) ((1 + ε) * (n : ℝ))} ⊆
      (⋃ j ∈ range e, Dev j) ∪ (⋃ i ∈ range (T + 1), Big i) := by
    intro ω hω
    simp only [Set.mem_setOf_eq] at hω
    by_cases hLe : e ≤ level ε δ c S (sz ω) (T + 1)
    · right
      have hquick : ∀ i ≤ T, ((S i).card : ℝ) * rate c m ≤ thr ε δ i := by
        intro i hi
        have h1 : ((S i).card : ℝ) ≤ n := by exact_mod_cast card_le_card_seen S hi
        have h2 := accThr_le_thr ε δ i
        nlinarith [hr m]
      obtain ⟨i, hi, hbig⟩ := overflow_of_level_gt ε δ c S (sz ω) T m hquick (by omega)
      simp only [Set.mem_iUnion, mem_range]
      exact ⟨i, by omega, by simp only [Big, Set.mem_setOf_eq]; exact_mod_cast hbig⟩
    · left
      push_neg at hLe
      simp only [Set.mem_iUnion, mem_range]
      refine ⟨_, hLe, ?_⟩
      have hrL := hr (level ε δ c S (sz ω) (T + 1))
      simp only [Dev, Set.mem_setOf_eq, Set.mem_Icc, not_and_or, not_le]
      simp only [estimate, Set.mem_Icc, not_and_or, not_le] at hω
      rcases hω with h | h
      · left; rw [div_lt_iff₀ hrL] at h; linarith
      · right; rw [lt_div_iff₀ hrL] at h; linarith
  have hDev : ∀ j ∈ range e,
      P (Dev j) ≤ ENNReal.ofReal (2 * exp (-(ε ^ 2 * ((n : ℝ) * rate c j) / 3))) := by
    intro j hj
    exact prob_dev_le P (fun ω => sz ω T j) (by have := hr j; positivity) hε0 hε1
      (hpois T le_rfl j)
  have hx : exp (-(ε ^ 2 * (A / 4) / 3)) = δ / 8 := by
    have : ε ^ 2 * (A / 4) / 3 = log (8 / δ) := by
      rw [hA, accThr]; field_simp; ring
    rw [this, exp_neg, exp_log (by positivity)]
    field_simp
  have hDevSum : ∑ j ∈ range e, 2 * exp (-(ε ^ 2 * ((n : ℝ) * rate c j) / 3)) ≤ δ / 2 := by
    rw [hme]; exact dev_sum_le hδ0 hδ1 hr hx hApos hlow
  have hBig : ∀ i ∈ range (T + 1),
      P (Big i) ≤ ENNReal.ofReal (δ / 2 * (1 / (((i : ℝ) + 1) * ((i : ℝ) + 2)))) := by
    intro i hi
    have hiT : i ≤ T := by simp only [mem_range] at hi; omega
    have hμle : ((seen S i).card : ℝ) * rate c m < (thr ε δ i : ℝ) / 2 := by
      have h1 : ((seen S i).card : ℝ) ≤ n := by exact_mod_cast card_le_card (seen_mono S hiT)
      have := accThr_le_thr ε δ i
      nlinarith [hr m]
    exact prob_overflow_le P (fun ω => sz ω i m) (by have := hr m; positivity) hδ0 _ i
      (hpois i hiT m) hμle (step_le_thr ε δ i)
  have hBigSum : ∑ i ∈ range (T + 1), δ / 2 * (1 / (((i : ℝ) + 1) * ((i : ℝ) + 2))) ≤ δ / 2 := by
    rw [← mul_sum, sum_inv_mul_eq]
    have : 0 ≤ 1 / (((T + 1 : ℕ) : ℝ) + 1) := by positivity
    nlinarith
  calc P {ω | estimate ε δ c S (sz ω) T ∉ Set.Icc ((1 - ε) * (n : ℝ)) ((1 + ε) * (n : ℝ))}
      ≤ P ((⋃ j ∈ range e, Dev j) ∪ (⋃ i ∈ range (T + 1), Big i)) := measure_mono hsub
    _ ≤ P (⋃ j ∈ range e, Dev j) + P (⋃ i ∈ range (T + 1), Big i) := measure_union_le _ _
    _ ≤ (∑ j ∈ range e, P (Dev j)) + ∑ i ∈ range (T + 1), P (Big i) :=
        add_le_add (measure_biUnion_finset_le _ _) (measure_biUnion_finset_le _ _)
    _ ≤ (∑ j ∈ range e, ENNReal.ofReal (2 * exp (-(ε ^ 2 * ((n : ℝ) * rate c j) / 3)))) +
          ∑ i ∈ range (T + 1), ENNReal.ofReal (δ / 2 * (1 / (((i : ℝ) + 1) * ((i : ℝ) + 2)))) :=
        add_le_add (sum_le_sum hDev) (sum_le_sum hBig)
    _ = ENNReal.ofReal (∑ j ∈ range e, 2 * exp (-(ε ^ 2 * ((n : ℝ) * rate c j) / 3))) +
          ENNReal.ofReal (∑ i ∈ range (T + 1), δ / 2 * (1 / (((i : ℝ) + 1) * ((i : ℝ) + 2)))) := by
        rw [ENNReal.ofReal_sum_of_nonneg (fun j _ => by positivity),
          ENNReal.ofReal_sum_of_nonneg (fun i _ => by positivity)]
    _ ≤ ENNReal.ofReal (δ / 2) + ENNReal.ofReal (δ / 2) :=
        add_le_add (ENNReal.ofReal_le_ofReal hDevSum) (ENNReal.ofReal_le_ofReal hBigSum)
    _ = ENNReal.ofReal δ := by
        rw [← ENNReal.ofReal_add (by positivity) (by positivity)]
        ring_nf

end Pepin
