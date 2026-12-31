import Pepin.Correctness
import Pepin.PoissonProcess

/-!
# Pepin's sampler, and why it meets the assumptions of `pepin_correct`

`realRun` is the sampler of `src/pepin-int.cpp` as a probabilistic program. The bucket is a
multiset of copies `(point, level)`; a copy is kept while the current level is at most its
level, which is drawn once when the copy is made. For set `S i`, `realStep`:
1. drops the copies of points of `S i`;
2. goes up to the first level `j1` where the expected number of new copies, `|S i|·c/2^j1`,
   is at most the threshold, dropping the copies whose level ran out;
3. draws `Poisson(|S i|·c/2^j1)` new copies, each at a uniform point of `S i`, with level
   `j1 + Geometric(1/2)` (`levelDraw`);
4. goes up while the bucket and the new copies together hold at least the threshold;
5. adds the new copies that are still kept.

`realRun_eq` shows that this run is a fixed function of independent draws `fullDraw k`,
one per set, made at level 0 (the virtual draws, `joint`). The bucket sizes of the virtual
draws are Poisson and shrink with the level, so `pepin_correct` applies to them, and
`pepin_sampler_correct` is the (ε, δ) guarantee for `realRun` itself.
-/

set_option linter.unusedSectionVars false

namespace Pepin

open PMF NNReal ENNReal Finset

noncomputable section

/-- `Geometric(1/2)` from 0: `k` with probability `2^-(k+1)`. -/
def geom : PMF ℕ :=
  ⟨fun k => 2⁻¹ ^ (k + 1), by
    rw [ENNReal.summable.hasSum_iff, ENNReal.tsum_geometric_add_one, ENNReal.one_sub_inv_two,
      inv_inv, ENNReal.inv_mul_cancel two_ne_zero ENNReal.two_ne_top]⟩

lemma geom_apply (k : ℕ) : geom k = 2⁻¹ ^ (k + 1) := rfl

lemma half_le_one : (2⁻¹ : ℝ≥0) ≤ 1 := by norm_num

lemma coe_half : ((2⁻¹ : ℝ≥0) : ℝ≥0∞) = 2⁻¹ := by
  rw [ENNReal.coe_inv two_ne_zero]; rfl

lemma map_succ_apply (p : PMF ℕ) (k : ℕ) : p.map (· + 1) (k + 1) = p k := by
  rw [PMF.map_apply]
  refine (tsum_eq_single k fun a ha => if_neg (by omega)).trans (if_pos rfl)

lemma map_succ_apply_zero (p : PMF ℕ) : p.map (· + 1) 0 = 0 := by
  rw [PMF.map_apply]
  exact ENNReal.tsum_eq_zero.mpr fun a => if_neg (by omega)

/-- A geometric level is 0 with probability `1/2`, otherwise one more than a geometric. -/
lemma geom_split : geom = (PMF.bernoulli _ (coe_le_one' half_le_one)).bind
    fun b => if b then geom.map (· + 1) else PMF.pure 0 := by
  ext k
  rw [PMF.bind_apply, tsum_bool]
  simp only [PMF.bernoulli_apply, cond_false, cond_true, Bool.false_eq_true, if_false, if_true,
    coe_half, ENNReal.one_sub_inv_two]
  rcases k with _ | k
  · rw [map_succ_apply_zero, PMF.pure_apply, if_pos rfl, geom_apply]; simp
  · rw [map_succ_apply, PMF.pure_apply, if_neg (by omega), geom_apply, geom_apply]
    simp [pow_succ]
    ring

variable {Ω : Type*} [DecidableEq Ω]

/-- A copy for the set `S`, made at level `j`: a uniform point of `S`, level `j + geom`. -/
def mk (S : Finset Ω) (h : S.Nonempty) (j : ℕ) : PMF (Ω × ℕ) :=
  (PMF.uniformOfFinset S h).bind fun x => geom.map fun k => (x, k + j)

omit [DecidableEq Ω] in
lemma mem_support_mk {S : Finset Ω} {h : S.Nonempty} {j : ℕ} {m : Ω × ℕ}
    (hm : m ∈ (mk S h j).support) : m.1 ∈ S ∧ j ≤ m.2 := by
  simp only [mk, PMF.mem_support_bind_iff, PMF.mem_support_map_iff,
    PMF.mem_support_uniformOfFinset_iff] at hm
  obtain ⟨x, hx, k, _, rfl⟩ := hm
  exact ⟨hx, by simp⟩

omit [DecidableEq Ω] in
lemma mk_split (S : Finset Ω) (h : S.Nonempty) (j : ℕ) :
    mk S h j = (PMF.bernoulli _ (coe_le_one' half_le_one)).bind fun b =>
      if b then mk S h (j + 1) else (PMF.uniformOfFinset S h).map fun x => (x, j) := by
  have hg : ∀ x : Ω, geom.map (fun k => (x, k + j)) =
      (PMF.bernoulli _ (coe_le_one' half_le_one)).bind fun b =>
        if b then geom.map (fun k => (x, k + (j + 1))) else PMF.pure (x, j) := by
    intro x
    conv_lhs => rw [geom_split]
    rw [PMF.map_bind]
    congr 1
    funext b
    cases b
    · simp [PMF.pure_map]
    · simp only [if_true, PMF.map_comp]
      congr 1
      funext k
      simp only [Function.comp, Prod.mk.injEq, true_and]
      ring
  rw [mk]
  simp_rw [hg]
  rw [PMF.bind_comm]
  congr 1
  funext b
  cases b
  · simp only [Bool.false_eq_true, if_false]
    rw [← PMF.bind_pure_comp]
    rfl
  · rfl

omit [DecidableEq Ω] in
/-- Keeping the copies of level at least `j + d` of a process made at level `j`. -/
lemma process_level (μ : ℝ≥0) (S : Finset Ω) (h : S.Nonempty) (j d : ℕ) :
    (process μ (mk S h j)).map (Multiset.filter fun m => j + d ≤ m.2) =
      process (μ * 2⁻¹ ^ d) (mk S h (j + d)) := by
  induction d with
  | zero =>
    simp only [add_zero, pow_zero, mul_one]
    exact process_filter_all μ _ _ fun m hm => (mem_support_mk hm).2
  | succ d ih =>
    have hcomp : (Multiset.filter fun m : Ω × ℕ => j + (d + 1) ≤ m.2) =
        (Multiset.filter fun m : Ω × ℕ => j + (d + 1) ≤ m.2) ∘
          (Multiset.filter fun m : Ω × ℕ => j + d ≤ m.2) := by
      funext s
      simp only [Function.comp, Multiset.filter_filter]
      exact Multiset.filter_congr fun m _ => by constructor <;> intro h <;> omega
    rw [hcomp, ← PMF.map_comp, ih,
      process_filter _ _ _ _ _ half_le_one _ (mk_split S h (j + d))
        (fun m hm => by have := (mem_support_mk hm).2; omega)
        (fun m hm => by
          simp only [PMF.mem_support_map_iff] at hm
          obtain ⟨x, _, rfl⟩ := hm
          simp)]
    rw [pow_succ, mul_assoc, show j + d + 1 = j + (d + 1) by omega]

omit [DecidableEq Ω] in
lemma card_div_le_one {S R : Finset Ω} (hRS : R ⊆ S) : (R.card / S.card : ℝ≥0) ≤ 1 :=
  div_le_one_of_le₀ (by exact_mod_cast card_le_card hRS) (by positivity)

lemma uniform_split (S R : Finset Ω) (h : S.Nonempty) (hR : R.Nonempty) (hRS : R ⊆ S)
    (hSR : (S \ R).Nonempty) :
    PMF.uniformOfFinset S h = (PMF.bernoulli ((R.card / S.card : ℝ≥0) : ℝ≥0∞)
      (coe_le_one' (card_div_le_one hRS))).bind
        fun b => if b then PMF.uniformOfFinset R hR else PMF.uniformOfFinset (S \ R) hSR := by
  have hs0 : (S.card : ℝ≥0∞) ≠ 0 := by simpa using h.card_pos.ne'
  have hr0 : (R.card : ℝ≥0∞) ≠ 0 := by simpa using hR.card_pos.ne'
  have hsr0 : ((S \ R).card : ℝ≥0∞) ≠ 0 := by simpa using hSR.card_pos.ne'
  have hcard : ((S \ R).card : ℝ≥0∞) = S.card - R.card := by
    rw [card_sdiff hRS, ENNReal.natCast_sub]
  have hrs : (R.card : ℝ≥0∞) ≤ S.card := by exact_mod_cast card_le_card hRS
  have hcoe : (((R.card / S.card : ℝ≥0)) : ℝ≥0∞) = R.card / S.card := by
    rw [ENNReal.coe_div (by simpa using h.card_pos.ne')]; simp
  ext x
  rw [PMF.bind_apply, tsum_bool]
  simp only [PMF.bernoulli_apply, cond_false, cond_true, Bool.false_eq_true, if_false, if_true,
    PMF.uniformOfFinset_apply, hcoe, mem_sdiff]
  by_cases hxR : x ∈ R
  · have hxS := hRS hxR
    simp only [hxS, hxR, if_true, not_true, and_false, if_false, mul_zero, zero_add]
    rw [div_eq_mul_inv, mul_comm (R.card : ℝ≥0∞), mul_assoc,
      ENNReal.mul_inv_cancel hr0 (ENNReal.natCast_ne_top _), mul_one]
  · by_cases hxS : x ∈ S
    · simp only [hxS, hxR, if_true, if_false, not_false_eq_true, and_self, mul_zero, add_zero]
      have h1 : 1 - (R.card : ℝ≥0∞) / S.card = (S.card - R.card) / S.card := by
        rw [ENNReal.sub_div (fun _ _ => hs0), ENNReal.div_self hs0 (ENNReal.natCast_ne_top _)]
      rw [hcard, h1, div_eq_mul_inv,
        mul_comm (_ - _), mul_assoc, ← hcard,
        ENNReal.mul_inv_cancel hsr0 (ENNReal.natCast_ne_top _), mul_one]
    · simp [hxS, hxR]

/-- Keeping the copies at the points of `R`. -/
lemma process_points (μ : ℝ≥0) (S R : Finset Ω) (h : S.Nonempty) (hRS : R ⊆ S) (j : ℕ) :
    (process μ (mk S h j)).map (Multiset.filter fun m => m.1 ∈ R) =
      if hR : R.Nonempty then process (μ * (R.card / S.card)) (mk R hR j) else PMF.pure 0 := by
  by_cases hR : R.Nonempty
  · rw [dif_pos hR]
    by_cases hSR : (S \ R).Nonempty
    · refine process_filter _ _ _ (mk (S \ R) hSR j) _ (card_div_le_one hRS) _ ?_
        (fun m hm => (mem_support_mk hm).1)
        (fun m hm => (mem_sdiff.mp (mem_support_mk hm).1).2)
      rw [mk, uniform_split S R h hR hRS hSR, PMF.bind_bind]
      congr 1
      funext b
      cases b <;> rfl
    · have hRS' : R = S := by
        apply le_antisymm hRS
        intro x hx
        by_contra hxR
        exact hSR ⟨x, mem_sdiff.mpr ⟨hx, hxR⟩⟩
      subst hRS'
      rw [div_self (by simpa using h.card_pos.ne'), mul_one]
      exact process_filter_all μ _ _ fun m hm => (mem_support_mk hm).1
  · rw [dif_neg hR]
    rw [not_nonempty_iff_eq_empty] at hR
    subst hR
    exact process_filter_none μ _ _ fun m _ => by simp

variable (S : ℕ → Finset Ω) (c : ℝ≥0)

/-- All copies made for set `k`, at every level: `Poisson(|S k|·c)` of them, levels from 0. -/
def fullDraw (k : ℕ) : PMF (Multiset (Ω × ℕ)) :=
  if h : (S k).Nonempty then process ((S k).card * c) (mk (S k) h 0) else PMF.pure 0

/-- What Pepin draws for set `k` at level `j`. -/
def levelDraw (k j : ℕ) : PMF (Multiset (Ω × ℕ)) :=
  if h : (S k).Nonempty then process ((S k).card * c * 2⁻¹ ^ j) (mk (S k) h j)
  else PMF.pure 0

lemma fullDraw_filter (k j : ℕ) :
    (fullDraw S c k).map (Multiset.filter fun m => j ≤ m.2) = levelDraw S c k j := by
  unfold fullDraw levelDraw
  split_ifs with h
  · have : (Multiset.filter fun m : Ω × ℕ => j ≤ m.2) =
        Multiset.filter fun m : Ω × ℕ => 0 + j ≤ m.2 := by
      funext V; exact Multiset.filter_congr fun m _ => by simp
    rw [this, process_level, zero_add]
  · simp [PMF.pure_map]

lemma mem_support_fullDraw {k : ℕ} {V : Multiset (Ω × ℕ)} (hV : V ∈ (fullDraw S c k).support) :
    ∀ m ∈ V, m.1 ∈ S k := by
  unfold fullDraw at hV
  split_ifs at hV with h
  · exact fun m hm => (mem_support_mk (mem_of_mem_support_process _ V hV m hm)).1
  · simp only [PMF.mem_support_pure_iff] at hV
    subst hV
    simp

/-- One virtual draw per set. -/
abbrev Draws (Ω : Type*) := ℕ → Multiset (Ω × ℕ)

/-- The independent draws for the sets `S 0, …, S (n-1)`. -/
def joint : ℕ → PMF (Draws Ω)
  | 0 => PMF.pure fun _ => 0
  | n + 1 => (joint n).bind fun Vs => (fullDraw S c n).map fun V => Function.update Vs n V

/-- The points of the sets after `S k` and before `S n`. -/
def later (k n : ℕ) : Finset Ω := (Ioo k n).biUnion S

/-- The virtual bucket after `S 0, …, S (n-1)`, at every level: for each point seen, the
copies made by the last set that contains it. -/
def vbucket (n : ℕ) (Vs : Draws Ω) : Multiset (Ω × ℕ) :=
  ∑ k ∈ range n, (Vs k).filter fun m => m.1 ∈ S k \ later S k n

/-- The size of the virtual bucket after `S i` at level `j`. -/
def szV (Vs : Draws Ω) (i j : ℕ) : ℕ :=
  Multiset.card ((vbucket S (i + 1) Vs).filter fun m => j ≤ m.2)

variable (ε δ : ℝ)

/-- The state after `S 0, …, S (n-1)` that the virtual draws determine. -/
def vstate (n : ℕ) (Vs : Draws Ω) : Multiset (Ω × ℕ) × ℕ :=
  let L := level ε δ c S (szV S Vs) n
  ((vbucket S n Vs).filter fun m => L ≤ m.2, L)

/-- The first level at or above `j0` where `t` points expect at most `th` new copies. -/
def quickLevel (th t j0 : ℕ) : ℕ := sInf {j | j0 ≤ j ∧ (t : ℝ) * rate c j ≤ th}

/-- The first level at or above `j1` where `Y` keeps fewer than `th` copies. -/
def stopLevel (th : ℕ) (Y : Multiset (Ω × ℕ)) (j1 : ℕ) : ℕ :=
  sInf {j | j1 ≤ j ∧ Multiset.card (Y.filter fun m => j ≤ m.2) < th}

/-- Everything after the draw, in processing `S i` from the state `s`. -/
def afterDraw (i : ℕ) (s : Multiset (Ω × ℕ) × ℕ) (D : Multiset (Ω × ℕ)) :
    Multiset (Ω × ℕ) × ℕ :=
  let j1 := quickLevel c (thr ε δ i) (S i).card s.2
  let Y := s.1.filter (fun m => m.1 ∉ S i ∧ j1 ≤ m.2) + D
  let j2 := stopLevel (thr ε δ i) Y j1
  (Y.filter fun m => j2 ≤ m.2, j2)

/-- Pepin processing `S i`. -/
def realStep (i : ℕ) (s : Multiset (Ω × ℕ) × ℕ) : PMF (Multiset (Ω × ℕ) × ℕ) :=
  (levelDraw S c i (quickLevel c (thr ε δ i) (S i).card s.2)).map (afterDraw S c ε δ i s)

/-- Pepin's state after `S 0, …, S (n-1)`. -/
def realRun : ℕ → PMF (Multiset (Ω × ℕ) × ℕ)
  | 0 => PMF.pure (0, 0)
  | n + 1 => (realRun n).bind (realStep S c ε δ n)

/-- Pepin's estimate: the bucket size divided by the rate of the current level. -/
def realEstimate (s : Multiset (Ω × ℕ) × ℕ) : ℝ := Multiset.card s.1 / rate c s.2


/-! ## The virtual bucket sizes are Poisson -/

lemma card_filter_sum {ι : Type*} [DecidableEq ι] (s : Finset ι) (F : ι → Multiset (Ω × ℕ))
    (P : Ω × ℕ → Prop) [DecidablePred P] :
    Multiset.card ((∑ k ∈ s, F k).filter P) = ∑ k ∈ s, Multiset.card ((F k).filter P) := by
  induction s using Finset.induction_on with
  | empty => simp
  | insert hk ih => rw [sum_insert hk, sum_insert hk, Multiset.filter_add, Multiset.card_add, ih]

lemma filter_sum {ι : Type*} [DecidableEq ι] (s : Finset ι) (F : ι → Multiset (Ω × ℕ))
    (P : Ω × ℕ → Prop) [DecidablePred P] :
    (∑ k ∈ s, F k).filter P = ∑ k ∈ s, (F k).filter P := by
  induction s using Finset.induction_on with
  | empty => simp
  | insert hk ih => rw [sum_insert hk, sum_insert hk, Multiset.filter_add, ih]

lemma szV_eq (Vs : Draws Ω) (i j : ℕ) :
    szV S Vs i j = ∑ k ∈ range (i + 1),
      Multiset.card ((Vs k).filter fun m => m.1 ∈ S k \ later S k (i + 1) ∧ j ≤ m.2) := by
  rw [szV, vbucket, card_filter_sum]
  exact sum_congr rfl fun k _ => by
    rw [Multiset.filter_filter]
    congr 1
    exact Multiset.filter_congr fun _ _ => and_comm

lemma szV_anti (Vs : Draws Ω) (i : ℕ) : Antitone (szV S Vs i) := by
  intro j j' hjj'
  exact Multiset.card_le_card (Multiset.monotone_filter_right _ fun m h => le_trans hjj' h)

lemma joint_map_congr {α : Type*} (f : Draws Ω → α) (n : ℕ)
    (hf : ∀ Vs Vs' : Draws Ω, (∀ k < n, Vs k = Vs' k) → f Vs = f Vs') (m : ℕ) (hm : n ≤ m) :
    (joint S c m).map f = (joint S c n).map f := by
  induction m, hm using Nat.le_induction with
  | base => rfl
  | succ m hnm ih =>
    rw [joint, PMF.map_bind]
    have : ∀ Vs : Draws Ω, ((fullDraw S c m).map fun V => Function.update Vs m V).map f =
        PMF.pure (f Vs) := by
      intro Vs
      rw [PMF.map_comp]
      have : (f ∘ fun V => Function.update Vs m V) = Function.const _ (f Vs) := by
        funext V
        exact hf _ _ fun k hk => Function.update_of_ne (by omega) _ _
      rw [this, PMF.map_const]
    simp_rw [this]
    change (joint S c m).bind (PMF.pure ∘ f) = _
    rw [PMF.bind_pure_comp, ih]

lemma joint_map_sum (f : ℕ → Multiset (Ω × ℕ) → ℕ) (ν : ℕ → ℝ≥0)
    (hf : ∀ k, (fullDraw S c k).map (f k) = pois (ν k)) (n : ℕ) :
    (joint S c n).map (fun Vs => ∑ k ∈ range n, f k (Vs k)) = pois (∑ k ∈ range n, ν k) := by
  induction n with
  | zero => simp [joint, PMF.pure_map, pois_zero]
  | succ n ih =>
    rw [joint, PMF.map_bind]
    have hsum : ∀ (Vs : Draws Ω) (V : Multiset (Ω × ℕ)),
        ∑ k ∈ range (n + 1), f k (Function.update Vs n V k) =
          (∑ k ∈ range n, f k (Vs k)) + f n V := by
      intro Vs V
      rw [sum_range_succ, Function.update_self]
      congr 1
      exact sum_congr rfl fun k hk => by
        rw [Function.update_of_ne (by simp at hk; omega)]
    have : ∀ Vs : Draws Ω, ((fullDraw S c n).map fun V => Function.update Vs n V).map
        (fun Vs => ∑ k ∈ range (n + 1), f k (Vs k)) =
          (pois (ν n)).map ((∑ k ∈ range n, f k (Vs k)) + ·) := by
      intro Vs
      rw [PMF.map_comp, ← hf n, PMF.map_comp]
      congr 1
      funext V
      exact hsum Vs V
    simp_rw [this]
    rw [show (joint S c n).bind (fun Vs => (pois (ν n)).map ((∑ k ∈ range n, f k (Vs k)) + ·)) =
        ((joint S c n).map fun Vs => ∑ k ∈ range n, f k (Vs k)).bind
          (fun a => (pois (ν n)).map (a + ·)) by rw [PMF.bind_map]; rfl,
      ih, pois_add, sum_range_succ]

lemma fullDraw_card_law (k j : ℕ) (R : Finset Ω) (hR : R ⊆ S k) :
    (fullDraw S c k).map (fun V => Multiset.card (V.filter fun m => m.1 ∈ R ∧ j ≤ m.2)) =
      pois (R.card * c * 2⁻¹ ^ j) := by
  have hcomp : (fun V : Multiset (Ω × ℕ) => Multiset.card (V.filter fun m => m.1 ∈ R ∧ j ≤ m.2)) =
      Multiset.card ∘ (Multiset.filter fun m : Ω × ℕ => m.1 ∈ R) ∘
        (Multiset.filter fun m : Ω × ℕ => j ≤ m.2) := by
    funext V
    simp only [Function.comp, Multiset.filter_filter]
  rw [hcomp, ← PMF.map_comp, ← PMF.map_comp, fullDraw_filter]
  unfold levelDraw
  split_ifs with h
  · rw [process_points _ _ _ h hR]
    split_ifs with hRn
    · rw [process_map_card]
      congr 1
      have : ((S k).card : ℝ≥0) ≠ 0 := by simpa using h.card_pos.ne'
      field_simp
      ring
    · rw [not_nonempty_iff_eq_empty] at hRn
      subst hRn
      simp [PMF.pure_map, pois_zero]
  · rw [not_nonempty_iff_eq_empty] at h
    have : R = ∅ := subset_empty.mp (h ▸ hR)
    subst this
    simp [PMF.pure_map, pois_zero]

lemma card_seen_eq (n : ℕ) :
    ∑ k ∈ range n, (S k \ later S k n).card = ((range n).biUnion S).card := by
  rw [← card_biUnion ?_]
  · congr 1
    ext x
    simp only [mem_biUnion, mem_range, mem_sdiff]
    constructor
    · rintro ⟨k, hk, hx, _⟩
      exact ⟨k, hk, hx⟩
    · rintro ⟨k, hk, hx⟩
      set F := (range n).filter (fun k => x ∈ S k)
      have hF : F.Nonempty := ⟨k, by simp [F, hk, hx]⟩
      have hK : F.max' hF ∈ F := max'_mem F hF
      simp only [F, mem_filter, mem_range] at hK
      refine ⟨F.max' hF, hK.1, hK.2, ?_⟩
      simp only [later, mem_biUnion, mem_Ioo, not_exists, not_and]
      intro a h1 hxa
      have : a ≤ F.max' hF := le_max' F a (by simp [F, h1.2, hxa])
      omega
  · intro k hk k' hk' hne
    rw [disjoint_left]
    intro x hx hx'
    rw [mem_sdiff] at hx hx'
    rcases lt_or_gt_of_ne hne with h | h
    · exact hx.2 (mem_biUnion.mpr ⟨k', mem_Ioo.mpr ⟨h, by simpa using hk'⟩, hx'.1⟩)
    · exact hx'.2 (mem_biUnion.mpr ⟨k, mem_Ioo.mpr ⟨h, by simpa using hk⟩, hx.1⟩)

lemma szV_law (T i : ℕ) (hi : i ≤ T) (j : ℕ) :
    (joint S c (T + 1)).map (fun Vs => szV S Vs i j) =
      pois ((seen S i).card * c * 2⁻¹ ^ j) := by
  have hfun : (fun Vs : Draws Ω => szV S Vs i j) = fun Vs => ∑ k ∈ range (i + 1),
      Multiset.card ((Vs k).filter fun m => m.1 ∈ S k \ later S k (i + 1) ∧ j ≤ m.2) := by
    funext Vs; exact szV_eq S Vs i j
  rw [hfun, joint_map_congr S c _ (i + 1) (fun Vs Vs' h => sum_congr rfl fun k hk => by
      rw [h k (by simpa using hk)]) (T + 1) (by omega),
    joint_map_sum S c _ (fun k => (S k \ later S k (i + 1)).card * c * 2⁻¹ ^ j)
      (fun k => fullDraw_card_law S c k j _ sdiff_subset)]
  congr 1
  rw [← sum_mul, ← sum_mul]
  congr 2
  rw [seen]
  exact_mod_cast card_seen_eq S (i + 1)

/-! ## Pepin's run is a function of the virtual draws -/

lemma level_congr {sz sz' : ℕ → ℕ → ℕ} (n : ℕ) (h : ∀ i < n, sz i = sz' i) :
    level ε δ c S sz n = level ε δ c S sz' n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [level]
    rw [ih fun i hi => h i (by omega), h n (by omega)]

lemma rate_anti {c : ℝ} (hc : 0 ≤ c) {j j' : ℕ} (h : j ≤ j') : rate c j' ≤ rate c j := by
  unfold rate
  exact div_le_div_of_nonneg_left hc (by positivity) (pow_le_pow_right₀ (by norm_num) h)

lemma quickLevel_spec {th t j0 : ℕ} (hth : 0 < th) (j : ℕ) :
    (j0 ≤ j ∧ (t : ℝ) * rate c j ≤ th) ↔ quickLevel c th t j0 ≤ j := by
  have hne : {j | j0 ≤ j ∧ (t : ℝ) * rate c j ≤ th}.Nonempty := by
    obtain ⟨j2, hj2⟩ : ∃ j2 : ℕ, (t : ℝ) * c / th < 2 ^ j2 :=
      pow_unbounded_of_one_lt _ (by norm_num)
    refine ⟨max j0 j2, le_max_left _ _, ?_⟩
    have h2 : (2 : ℝ) ^ j2 ≤ 2 ^ max j0 j2 := pow_le_pow_right₀ (by norm_num) (le_max_right _ _)
    have hthR : (0 : ℝ) < th := by exact_mod_cast hth
    rw [rate, mul_div_assoc', div_le_iff₀ (by positivity)]
    rw [div_lt_iff₀ hthR] at hj2
    nlinarith
  have hmem := Nat.sInf_mem hne
  constructor
  · intro hj; exact Nat.sInf_le hj
  · intro hj
    refine ⟨hmem.1.trans hj, le_trans ?_ hmem.2⟩
    exact mul_le_mul_of_nonneg_left (rate_anti (NNReal.coe_nonneg c) hj) (Nat.cast_nonneg t)

lemma stopLevel_spec {th : ℕ} (hth : 0 < th) (Y : Multiset (Ω × ℕ)) (j1 : ℕ) :
    j1 ≤ stopLevel th Y j1 ∧
      Multiset.card (Y.filter fun m => stopLevel th Y j1 ≤ m.2) < th := by
  have hne : {j | j1 ≤ j ∧ Multiset.card (Y.filter fun m => j ≤ m.2) < th}.Nonempty := by
    refine ⟨max j1 ((Y.map Prod.snd).sup + 1), le_max_left _ _, ?_⟩
    rw [Multiset.filter_eq_nil.mpr fun m hm => ?_]
    · simpa using hth
    · have := Multiset.le_sup (Multiset.mem_map_of_mem Prod.snd hm)
      omega
  exact Nat.sInf_mem hne

lemma later_self_succ (n : ℕ) : later S n (n + 1) = ∅ := by
  rw [later]
  apply eq_empty_of_forall_not_mem
  intro x hx
  simp only [mem_biUnion, mem_Ioo] at hx
  obtain ⟨a, ⟨h1, h2⟩, _⟩ := hx
  omega

lemma later_succ {k n : ℕ} (hk : k < n) : later S k (n + 1) = later S k n ∪ S n := by
  ext x
  simp only [later, mem_biUnion, mem_Ioo, mem_union]
  constructor
  · rintro ⟨a, ⟨h1, h2⟩, hx⟩
    rcases Nat.lt_succ_iff_lt_or_eq.mp h2 with h2 | rfl
    · exact Or.inl ⟨a, ⟨h1, h2⟩, hx⟩
    · exact Or.inr hx
  · rintro (⟨a, ⟨h1, h2⟩, hx⟩ | hx)
    · exact ⟨a, ⟨h1, by omega⟩, hx⟩
    · exact ⟨n, ⟨hk, by omega⟩, hx⟩

lemma vbucket_succ (n : ℕ) (Vs : Draws Ω) (V : Multiset (Ω × ℕ)) (hV : ∀ m ∈ V, m.1 ∈ S n) :
    vbucket S (n + 1) (Function.update Vs n V) =
      (vbucket S n Vs).filter (fun m => m.1 ∉ S n) + V := by
  rw [vbucket, vbucket, sum_range_succ, Function.update_self, later_self_succ, sdiff_empty,
    Multiset.filter_eq_self.mpr hV, filter_sum]
  congr 1
  refine sum_congr rfl fun k hk => ?_
  have hk' : k < n := by simpa using hk
  rw [Function.update_of_ne (by omega), Multiset.filter_filter, later_succ S hk']
  exact Multiset.filter_congr fun m _ => by simp [mem_sdiff, mem_union]; tauto

lemma szV_update_lt (n : ℕ) (Vs : Draws Ω) (V : Multiset (Ω × ℕ)) (i : ℕ) (hi : i < n) :
    szV S (Function.update Vs n V) i = szV S Vs i := by
  funext j
  unfold szV vbucket
  rw [sum_congr rfl fun k hk => by
    rw [Function.update_of_ne (show k ≠ n by simp at hk; omega)]]

lemma vstate_succ (n : ℕ) (hth : 0 < thr ε δ n) (Vs : Draws Ω) (V : Multiset (Ω × ℕ))
    (hV : ∀ m ∈ V, m.1 ∈ S n) :
    vstate S c ε δ (n + 1) (Function.update Vs n V) =
      afterDraw S c ε δ n (vstate S c ε δ n Vs)
        (V.filter fun m => quickLevel c (thr ε δ n) (S n).card (vstate S c ε δ n Vs).2 ≤ m.2) := by
  set Vs' := Function.update Vs n V
  set L0 := level ε δ c S (szV S Vs) n
  have hL0 : level ε δ c S (szV S Vs') n = L0 :=
    level_congr S c ε δ n fun i hi => szV_update_lt S n Vs V i hi
  set th := thr ε δ n
  set j1 := quickLevel c th (S n).card L0
  have hj1 : L0 ≤ j1 := ((quickLevel_spec c hth j1).mpr le_rfl).1
  set B := vbucket S n Vs
  set Y := (B.filter fun m => L0 ≤ m.2).filter (fun m => m.1 ∉ S n ∧ j1 ≤ m.2) +
    V.filter fun m => j1 ≤ m.2
  have hW : vbucket S (n + 1) Vs' = B.filter (fun m => m.1 ∉ S n) + V := vbucket_succ S n Vs V hV
  have hWY : ∀ j, j1 ≤ j → (vbucket S (n + 1) Vs').filter (fun m => j ≤ m.2) =
      Y.filter fun m => j ≤ m.2 := by
    intro j hj
    rw [hW]
    simp only [Y, Multiset.filter_add, Multiset.filter_filter]
    congr 1 <;> refine Multiset.filter_congr fun m _ => ?_
    · by_cases h1 : m.1 ∈ S n <;> by_cases h2 : j ≤ m.2 <;> simp [h1, h2] <;> omega
    · by_cases h2 : j ≤ m.2 <;> simp [h2] <;> omega
  have hlev : level ε δ c S (szV S Vs') (n + 1) = stopLevel th Y j1 := by
    simp only [level]
    rw [hL0]
    unfold nextLevel stopLevel
    congr 1
    ext j
    simp only [Set.mem_setOf_eq]
    constructor
    · rintro ⟨h1, h2, h3⟩
      have hj : j1 ≤ j := (quickLevel_spec c hth j).mp ⟨h1, h2⟩
      refine ⟨hj, ?_⟩
      simpa [szV, hWY j hj] using h3
    · rintro ⟨hj, h3⟩
      obtain ⟨h1, h2⟩ := (quickLevel_spec c hth j).mpr hj
      refine ⟨h1, h2, ?_⟩
      simpa [szV, hWY j hj] using h3
  have hstop := (stopLevel_spec hth Y j1).1
  simp only [vstate, afterDraw]
  rw [hlev]
  exact Prod.ext (hWY _ hstop) rfl

/-- Pepin's run has the law of the state that the independent virtual draws determine. -/
theorem realRun_eq (hth : ∀ i, 0 < thr ε δ i) (n : ℕ) :
    (joint S c n).map (vstate S c ε δ n) = realRun S c ε δ n := by
  induction n with
  | zero =>
    simp only [joint, realRun, PMF.pure_map]
    congr 1
  | succ n ih =>
    rw [joint, PMF.map_bind, realRun, ← ih, PMF.bind_map]
    congr 1
    funext Vs
    have h1 : ((fullDraw S c n).map fun V => Function.update Vs n V).map
        (vstate S c ε δ (n + 1)) =
        ((fullDraw S c n).map (Multiset.filter fun m =>
          quickLevel c (thr ε δ n) (S n).card (vstate S c ε δ n Vs).2 ≤ m.2)).map
            (afterDraw S c ε δ n (vstate S c ε δ n Vs)) := by
      rw [PMF.map_comp, PMF.map_comp]
      exact map_congr_support _ fun V hV =>
        vstate_succ S c ε δ n (hth n) Vs V (mem_support_fullDraw S c hV)
    simp only [Function.comp_apply]
    rw [h1, fullDraw_filter]
    rfl

/-! ## The guarantee for Pepin's sampler -/

instance : MeasurableSpace (Draws Ω) := ⊤

/-- After any number of sets `T + 1`, Pepin's estimate is within `1 ± ε` of
`|S 0 ∪ … ∪ S T|`, except with probability at most `δ`. -/
theorem pepin_sampler_correct (S : ℕ → Finset Ω) {ε δ : ℝ} (c : ℝ≥0) (T : ℕ)
    (hε0 : 0 < ε) (hε1 : ε ≤ 1) (hδ0 : 0 < δ) (hδ1 : δ ≤ 1) (hc : accThr ε δ / 4 ≤ c) :
    (realRun S c ε δ (T + 1)).toOuterMeasure {s | realEstimate c s ∉
      Set.Icc ((1 - ε) * (seen S T).card) ((1 + ε) * (seen S T).card)} ≤ ENNReal.ofReal δ := by
  have hA : 0 < accThr ε δ := by
    have : 1 < 8 / δ := by rw [lt_div_iff₀ hδ0]; linarith
    have := Real.log_pos this
    unfold accThr; positivity
  have hth : ∀ i, 0 < thr ε δ i := fun i => by
    have := accThr_le_thr ε δ i
    exact_mod_cast hA.trans_le this
  rw [← realRun_eq S c ε δ hth, PMF.toOuterMeasure_map_apply,
    ← PMF.toMeasure_apply_eq_toOuterMeasure_apply _ _ (MeasurableSpace.measurableSet_top)]
  refine pepin_correct (joint S c (T + 1)).toMeasure S T (szV S) hε0 hε1 hδ0 hδ1 hc
    (fun Vs i => szV_anti S Vs i) (fun i hi j k => ?_)
  have hpre : {ω : Draws Ω | szV S ω i j = k} = (fun Vs => szV S Vs i j) ⁻¹' {k} := rfl
  rw [hpre, ← PMF.toMeasure_map_apply _ _ _ measurable_from_top (measurableSet_singleton k),
    PMF.toMeasure_apply_singleton _ _ (measurableSet_singleton k), szV_law S c T i hi j,
    poissonPMF_eq]
  congr 2
  simp only [rate, NNReal.coe_mul, NNReal.coe_natCast, NNReal.coe_pow, NNReal.coe_inv,
    NNReal.coe_ofNat, inv_pow]
  ring

end

end Pepin
