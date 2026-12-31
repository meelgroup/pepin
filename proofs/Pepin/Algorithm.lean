import Mathlib

/-!
# Pepin, as run on a stream of sets

The sets `S 0, S 1, …` arrive one at a time. Pepin keeps a bucket, a multiset of points, and
a level `j`. At level `j` the bucket holds every point of the sets seen so far with an
independent `Poisson(rate c j)` number of copies, where `rate c j = c / 2^j`: processing a
set removes its points from the bucket and adds a `Poisson(|S i| · rate c j)` number of
uniform samples of it, and going up one level keeps each copy with probability `1/2`.

Everything the algorithm decides depends only on how many copies the bucket would hold at
each level, `sz i j` after processing `S i`. So the run is defined here from those numbers.
Going up a level happens while the expected number of new samples is above the threshold
(cheap, done before sampling) or while the bucket would hold at least the threshold:
`nextLevel` is the smallest level at which neither happens.

The estimate after any number of sets is the bucket size divided by the rate.
-/

namespace Pepin

open Real Finset

variable {Ω : Type*} [DecidableEq Ω]

/-- The points of `S 0, …, S i`. -/
def seen (S : ℕ → Finset Ω) (i : ℕ) : Finset Ω := (range (i + 1)).biUnion S

/-- The part of the threshold that gives the accuracy. -/
noncomputable def accThr (ε δ : ℝ) : ℝ := 12 * log (8 / δ) / ε ^ 2

/-- The threshold used while processing set `i` (counted from 0). -/
noncomputable def thr (ε δ : ℝ) (i : ℕ) : ℕ :=
  ⌈max (accThr ε δ) (6 * log (2 * ((i : ℝ) + 1) * ((i : ℝ) + 2) / δ))⌉₊

/-- Expected number of copies of a point at level `j`. -/
noncomputable def rate (c : ℝ) (j : ℕ) : ℝ := c / 2 ^ j

/-- The level after processing a set of `t` points, starting from level `j0`. -/
noncomputable def nextLevel (c : ℝ) (th t : ℕ) (sz : ℕ → ℕ) (j0 : ℕ) : ℕ :=
  sInf {j | j0 ≤ j ∧ (t : ℝ) * rate c j ≤ th ∧ sz j < th}

/-- The level after processing `S 0, …, S (i-1)`. -/
noncomputable def level (ε δ c : ℝ) (S : ℕ → Finset Ω) (sz : ℕ → ℕ → ℕ) : ℕ → ℕ
  | 0 => 0
  | i + 1 => nextLevel c (thr ε δ i) (S i).card (sz i) (level ε δ c S sz i)

/-- The estimate of `|S 0 ∪ … ∪ S T|` after processing `S T`. -/
noncomputable def estimate (ε δ c : ℝ) (S : ℕ → Finset Ω) (sz : ℕ → ℕ → ℕ) (T : ℕ) : ℝ :=
  sz T (level ε δ c S sz (T + 1)) / rate c (level ε δ c S sz (T + 1))

/-- `nextLevel` is what the two loops of the implementation compute: if the bucket would
eventually be empty, it is the smallest level at or above `j0` where neither loop goes on. -/
lemma nextLevel_spec {c : ℝ} {th t : ℕ} (hth : 0 < th) {sz : ℕ → ℕ}
    (hsz : ∃ j, sz j = 0) (hanti : Antitone sz) (j0 : ℕ) :
    let L := nextLevel c th t sz j0
    j0 ≤ L ∧ (t : ℝ) * rate c L ≤ th ∧ sz L < th ∧
      ∀ j, j0 ≤ j → j < L → ¬ ((t : ℝ) * rate c j ≤ th ∧ sz j < th) := by
  intro L
  have hne : {j | j0 ≤ j ∧ (t : ℝ) * rate c j ≤ th ∧ sz j < th}.Nonempty := by
    obtain ⟨j1, hj1⟩ := hsz
    obtain ⟨j2, hj2⟩ : ∃ j2 : ℕ, (t : ℝ) * c / th < 2 ^ j2 :=
      pow_unbounded_of_one_lt _ (by norm_num)
    refine ⟨max j0 (max j1 j2), le_max_left _ _, ?_, ?_⟩
    · have h2 : (2 : ℝ) ^ j2 ≤ 2 ^ max j0 (max j1 j2) :=
        pow_le_pow_right₀ (by norm_num) (le_trans (le_max_right _ _) (le_max_right _ _))
      have hthR : (0 : ℝ) < th := by exact_mod_cast hth
      rw [rate, mul_div_assoc', div_le_iff₀ (by positivity)]
      rw [div_lt_iff₀ hthR] at hj2
      nlinarith
    · have := hanti (le_trans (le_max_left j1 j2) (le_max_right j0 _))
      omega
  obtain ⟨h1, h2, h3⟩ := Nat.sInf_mem hne
  refine ⟨h1, h2, h3, fun j hj hjL hc' => ?_⟩
  have hmem : j ∈ {j | j0 ≤ j ∧ (t : ℝ) * rate c j ≤ th ∧ sz j < th} := ⟨hj, hc'⟩
  exact absurd (Nat.sInf_le hmem) (not_le.mpr hjL)

end Pepin
