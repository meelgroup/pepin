import Mathlib
import Arlib.Probability.Poisson

/-!
# Poisson processes on a mark space, as probability mass functions

`process μ q` draws a `Poisson(μ)` number of independent marks from `q`. Keeping the marks
that satisfy a predicate gives again such a process (`process_filter`), with the mean scaled
by the probability of the predicate, and the number of marks is `Poisson(μ)`
(`process_map_card`). Independent Poisson counts add (`pois_add`).
-/

namespace Pepin

open PMF NNReal ENNReal

noncomputable section

variable {M : Type*}

/-- `n` independent draws from `q`. -/
def iid (q : PMF M) : ℕ → PMF (Multiset M)
  | 0 => PMF.pure 0
  | n + 1 => (iid q n).bind fun s => q.map fun m => m ::ₘ s

lemma coe_le_one' {a : ℝ≥0} (ha : a ≤ 1) : (a : ℝ≥0∞) ≤ 1 := by exact_mod_cast ha

/-- `Binomial(n, a)`, one coin at a time. -/
def binom (a : ℝ≥0) (ha : a ≤ 1) : ℕ → PMF ℕ
  | 0 => PMF.pure 0
  | n + 1 => (binom a ha n).bind fun k =>
      (PMF.bernoulli a (coe_le_one' ha)).map fun b => if b then k + 1 else k

abbrev pois (μ : ℝ≥0) : PMF ℕ := ProbabilityTheory.poissonPMF μ

/-- A `Poisson(μ)` number of independent marks from `q`. -/
def process (μ : ℝ≥0) (q : PMF M) : PMF (Multiset M) := (pois μ).bind (iid q)

lemma bind_congr_support {α β : Type*} (p : PMF α) {f g : α → PMF β}
    (h : ∀ a ∈ p.support, f a = g a) : p.bind f = p.bind g := by
  ext b
  simp only [PMF.bind_apply]
  refine tsum_congr fun a => ?_
  by_cases ha : a ∈ p.support
  · rw [h a ha]
  · rw [PMF.mem_support_iff, not_not] at ha
    simp [ha]

lemma map_congr_support {α β : Type*} (p : PMF α) {f g : α → β}
    (h : ∀ a ∈ p.support, f a = g a) : p.map f = p.map g := by
  simp only [← PMF.bind_pure_comp]
  exact bind_congr_support p fun a ha => by simp [h a ha]

lemma mem_of_mem_support_iid (q : PMF M) (n : ℕ) :
    ∀ s ∈ (iid q n).support, ∀ m ∈ s, m ∈ q.support := by
  induction n with
  | zero =>
    intro s hs m hm
    simp only [iid, PMF.mem_support_pure_iff] at hs
    subst hs
    simp at hm
  | succ n ih =>
    intro s hs m hm
    simp only [iid, PMF.mem_support_bind_iff, PMF.mem_support_map_iff] at hs
    obtain ⟨t, ht, m', hm', rfl⟩ := hs
    rcases Multiset.mem_cons.mp hm with rfl | hm
    · exact hm'
    · exact ih t ht m hm

lemma mem_of_mem_support_process {μ : ℝ≥0} (q : PMF M) :
    ∀ s ∈ (process μ q).support, ∀ m ∈ s, m ∈ q.support := by
  intro s hs
  simp only [process, PMF.mem_support_bind_iff] at hs
  obtain ⟨n, _, hn⟩ := hs
  exact mem_of_mem_support_iid q n s hn

lemma iid_map_card (q : PMF M) (n : ℕ) : (iid q n).map Multiset.card = PMF.pure n := by
  induction n with
  | zero => simp [iid, PMF.pure_map]
  | succ n ih =>
    have h1 : ∀ s : Multiset M, (q.map fun m => m ::ₘ s).map Multiset.card =
        PMF.pure (Multiset.card s + 1) := by
      intro s
      rw [PMF.map_comp]
      have : (Multiset.card ∘ fun m => m ::ₘ s) = Function.const M (Multiset.card s + 1) := by
        funext m; simp
      rw [this, PMF.map_const]
    rw [iid, PMF.map_bind]
    simp_rw [h1]
    have h2 : ((iid q n).bind fun s => PMF.pure (Multiset.card s + 1)) =
        ((iid q n).map Multiset.card).bind fun k => PMF.pure (k + 1) := by
      rw [PMF.bind_map]; rfl
    rw [h2, ih, PMF.pure_bind]

lemma process_map_card (μ : ℝ≥0) (q : PMF M) : (process μ q).map Multiset.card = pois μ := by
  rw [process, PMF.map_bind]
  simp_rw [iid_map_card]
  exact PMF.bind_pure _

/-- If every mark satisfies `p`, keeping those that do changes nothing. -/
lemma process_filter_all (μ : ℝ≥0) (q : PMF M) (p : M → Prop) [DecidablePred p]
    (h : ∀ m ∈ q.support, p m) : (process μ q).map (Multiset.filter p) = process μ q := by
  rw [map_congr_support (process μ q) (f := Multiset.filter p) (g := id) fun s hs =>
    Multiset.filter_eq_self.mpr fun m hm => h m (mem_of_mem_support_process q s hs m hm),
    PMF.map_id]

lemma process_filter_none (μ : ℝ≥0) (q : PMF M) (p : M → Prop) [DecidablePred p]
    (h : ∀ m ∈ q.support, ¬ p m) : (process μ q).map (Multiset.filter p) = PMF.pure 0 := by
  rw [map_congr_support (process μ q) (f := Multiset.filter p) (g := Function.const _ 0)
    fun s hs => Multiset.filter_eq_nil.mpr fun m hm => h m (mem_of_mem_support_process q s hs m hm),
    PMF.map_const]

lemma split_iid (q q₁ q₀ : PMF M) (a : ℝ≥0) (ha : a ≤ 1) (p : M → Prop) [DecidablePred p]
    (hq : q = (PMF.bernoulli a (coe_le_one' ha)).bind fun b => if b then q₁ else q₀)
    (h₁ : ∀ m ∈ q₁.support, p m) (h₀ : ∀ m ∈ q₀.support, ¬ p m) (n : ℕ) :
    (iid q n).map (Multiset.filter p) = (binom a ha n).bind (iid q₁) := by
  induction n with
  | zero => simp [iid, binom, PMF.pure_map, PMF.pure_bind]
  | succ n ih =>
    set B := PMF.bernoulli (a : ℝ≥0∞) (coe_le_one' ha)
    set K : Multiset M → PMF (Multiset M) := fun t =>
      B.bind fun b => if b then q₁.map (· ::ₘ t) else PMF.pure t
    have hstep : ∀ s : Multiset M,
        (q.map fun m => m ::ₘ s).map (Multiset.filter p) = K (s.filter p) := by
      intro s
      rw [PMF.map_comp, hq, PMF.map_bind]
      congr 1
      funext b
      cases b
      · simp only [Bool.false_eq_true, if_false]
        rw [map_congr_support q₀ (g := Function.const M (s.filter p)) fun m hm => by
          simp [Multiset.filter_cons_of_neg _ (h₀ m hm)], PMF.map_const]
      · simp only [if_true]
        exact map_congr_support q₁ fun m hm => by
          simp [Multiset.filter_cons_of_pos _ (h₁ m hm)]
    have hK : ∀ k, (iid q₁ k).bind K = B.bind fun b => iid q₁ (if b then k + 1 else k) := by
      intro k
      simp only [K]
      rw [PMF.bind_comm]
      congr 1
      funext b
      cases b
      · simp [PMF.bind_pure]
      · simp [iid]
    calc (iid q (n + 1)).map (Multiset.filter p)
        = (iid q n).bind (fun s => K (s.filter p)) := by
          rw [iid, PMF.map_bind]; simp_rw [hstep]
      _ = ((iid q n).map (Multiset.filter p)).bind K := by rw [PMF.bind_map]; rfl
      _ = (binom a ha n).bind (fun k => (iid q₁ k).bind K) := by rw [ih, PMF.bind_bind]
      _ = (binom a ha (n + 1)).bind (iid q₁) := by
          simp_rw [hK]
          rw [binom, PMF.bind_bind]
          congr 1
          funext k
          rw [PMF.bind_map]
          rfl

/-- The binomial probabilities, as reals. -/
def binomR (a : ℝ) (n k : ℕ) : ℝ := n.choose k * a ^ k * (1 - a) ^ (n - k)

lemma binomR_nonneg {a : ℝ} (ha0 : 0 ≤ a) (ha1 : a ≤ 1) (n k : ℕ) : 0 ≤ binomR a n k := by
  unfold binomR
  have : 0 ≤ 1 - a := by linarith
  positivity

lemma binomR_succ_zero (a : ℝ) (n : ℕ) : binomR a (n + 1) 0 = binomR a n 0 * (1 - a) := by
  simp [binomR, pow_succ]

lemma binomR_succ_succ (a : ℝ) (n k : ℕ) :
    binomR a (n + 1) (k + 1) = binomR a n k * a + binomR a n (k + 1) * (1 - a) := by
  unfold binomR
  rw [Nat.choose_succ_succ', Nat.succ_sub_succ]
  rcases lt_trichotomy k n with h | rfl | h
  · obtain ⟨d, rfl⟩ : ∃ d, n = k + 1 + d := ⟨n - (k + 1), by omega⟩
    rw [show k + 1 + d - k = d + 1 by omega, show k + 1 + d - (k + 1) = d by omega]
    push_cast
    ring
  · simp [Nat.choose_succ_self]
    ring
  · rw [Nat.choose_eq_zero_of_lt h, Nat.choose_eq_zero_of_lt (by omega : n < k + 1)]
    simp

lemma tsum_two_ite (f : ℕ → ℝ≥0∞) (k : ℕ) (x y : ℝ≥0∞) :
    ∑' j, f j * ((if k = j + 1 then x else 0) + (if k = j then y else 0)) =
      (if k = 0 then 0 else f (k - 1) * x) + f k * y := by
  simp only [mul_add]
  rw [ENNReal.tsum_add]
  congr 1
  · rcases k with _ | k
    · simp
    · rw [tsum_eq_single k fun j hj => by simp [show k + 1 ≠ j + 1 by omega]]
      simp
  · rw [tsum_eq_single k fun j hj => by simp [show k ≠ j from fun h => hj h.symm]]
    simp

lemma binom_apply (a : ℝ≥0) (ha : a ≤ 1) (n k : ℕ) :
    binom a ha n k = ENNReal.ofReal (binomR a n k) := by
  induction n generalizing k with
  | zero =>
    rcases k with _ | k <;> simp [binom, binomR, PMF.pure_apply]
  | succ n ih =>
    have hb : ∀ j, ((PMF.bernoulli (a : ℝ≥0∞) (coe_le_one' ha)).map
        fun b => if b then j + 1 else j) k =
        (if k = j + 1 then ENNReal.ofReal a else 0) +
          (if k = j then ENNReal.ofReal (1 - a) else 0) := by
      intro j
      rw [PMF.map_apply, tsum_bool]
      simp only [PMF.bernoulli_apply, cond_false, cond_true, Bool.false_eq_true, if_false,
        if_true]
      rw [ENNReal.ofReal_coe_nnreal, ENNReal.ofReal_sub _ (NNReal.coe_nonneg a),
        ENNReal.ofReal_one, ENNReal.ofReal_coe_nnreal]
      ring
    rw [binom, PMF.bind_apply]
    simp_rw [hb, tsum_two_ite, ih]
    have ha0 : (0 : ℝ) ≤ a := NNReal.coe_nonneg a
    have ha1 : (a : ℝ) ≤ 1 := by exact_mod_cast ha
    have h1a : (0 : ℝ) ≤ 1 - a := by linarith
    rcases k with _ | k
    · simp only [if_true, zero_add]
      rw [← ENNReal.ofReal_mul (binomR_nonneg ha0 ha1 _ _), binomR_succ_zero]
    · simp only [Nat.add_one_ne_zero, if_false, Nat.add_sub_cancel]
      rw [← ENNReal.ofReal_mul (binomR_nonneg ha0 ha1 _ _),
        ← ENNReal.ofReal_mul (binomR_nonneg ha0 ha1 _ _),
        ← ENNReal.ofReal_add (mul_nonneg (binomR_nonneg ha0 ha1 _ _) ha0)
          (mul_nonneg (binomR_nonneg ha0 ha1 _ _) h1a), binomR_succ_succ]

lemma pois_apply (μ : ℝ≥0) (n : ℕ) :
    pois μ n = ENNReal.ofReal (Real.exp (-μ) * μ ^ n / n.factorial) := rfl

/-- Keeping each of a `Poisson(μ)` number of points with probability `a` leaves `Poisson(μa)`. -/
lemma pois_bind_binom (μ a : ℝ≥0) (ha : a ≤ 1) :
    (pois μ).bind (binom a ha) = pois (μ * a) := by
  ext k
  rw [PMF.bind_apply]
  simp_rw [binom_apply]
  have hzero : ∀ n < k, pois μ n * ENNReal.ofReal (binomR a n k) = 0 := by
    intro n hn
    simp [binomR, Nat.choose_eq_zero_of_lt hn]
  rw [← sum_add_tsum_nat_add' (f := fun n => pois μ n * ENNReal.ofReal (binomR a n k)) (k := k)
    ENNReal.summable, Finset.sum_eq_zero fun n hn => hzero n (Finset.mem_range.mp hn), zero_add]
  set b : ℝ≥0 := 1 - a
  have hab : (a : ℝ) + b = 1 := by
    simp only [b, NNReal.coe_sub ha, NNReal.coe_one]; ring
  have hterm : ∀ m, pois μ (m + k) * ENNReal.ofReal (binomR a (m + k) k) =
      pois (μ * a) k * pois (μ * b) m := by
    intro m
    rw [pois_apply, pois_apply, pois_apply, ← ENNReal.ofReal_mul (by positivity),
      ← ENNReal.ofReal_mul (by positivity)]
    congr 1
    unfold binomR
    rw [show m + k - k = m by omega, show (1 : ℝ) - a = b by linarith]
    have hf := Nat.add_choose_mul_factorial_mul_factorial m k
    have hfR : ((m + k).choose k : ℝ) * m.factorial * k.factorial = (m + k).factorial := by
      exact_mod_cast hf
    have hexp : Real.exp (-(μ : ℝ)) = Real.exp (-((μ * a : ℝ≥0) : ℝ)) *
        Real.exp (-((μ * b : ℝ≥0) : ℝ)) := by
      rw [← Real.exp_add]; congr 1; push_cast
      have : (μ : ℝ) = μ * (a + b) := by rw [hab, mul_one]
      linarith
    rw [hexp]
    push_cast
    have hk : (k.factorial : ℝ) ≠ 0 := by positivity
    have hm : (m.factorial : ℝ) ≠ 0 := by positivity
    have hc : ((m + k).choose k : ℝ) ≠ 0 := by
      exact_mod_cast (Nat.choose_pos (Nat.le_add_left k m)).ne'
    rw [← hfR]
    field_simp
    ring
  simp_rw [hterm]
  rw [ENNReal.tsum_mul_left, PMF.tsum_coe, mul_one]

lemma process_filter (μ : ℝ≥0) (q q₁ q₀ : PMF M) (a : ℝ≥0) (ha : a ≤ 1) (p : M → Prop)
    [DecidablePred p]
    (hq : q = (PMF.bernoulli a (coe_le_one' ha)).bind fun b => if b then q₁ else q₀)
    (h₁ : ∀ m ∈ q₁.support, p m) (h₀ : ∀ m ∈ q₀.support, ¬ p m) :
    (process μ q).map (Multiset.filter p) = process (μ * a) q₁ := by
  rw [process, PMF.map_bind]
  simp_rw [split_iid q q₁ q₀ a ha p hq h₁ h₀]
  rw [← PMF.bind_bind, pois_bind_binom]
  rfl

lemma pois_zero : pois 0 = PMF.pure 0 := by
  ext n
  rcases n with _ | n <;> simp [pois_apply, PMF.pure_apply]

lemma poissonPMF_eq (μ : ℝ≥0) (n : ℕ) :
    pois μ n = ENNReal.ofReal (Arlib.Probability.poissonPMF μ n) := rfl

/-- Independent Poisson counts add. -/
lemma pois_add (μ ν : ℝ≥0) :
    ((pois μ).bind fun a => (pois ν).map (a + ·)) = pois (μ + ν) := by
  ext k
  rw [PMF.bind_apply]
  have hinner : ∀ a, (pois ν).map (a + ·) k = if a ≤ k then pois ν (k - a) else 0 := by
    intro a
    rw [PMF.map_apply]
    split_ifs with h
    · refine (tsum_eq_single (k - a) fun b hb => ?_).trans ?_
      · exact if_neg (by omega)
      · exact if_pos (by omega)
    · exact ENNReal.tsum_eq_zero.mpr fun b => if_neg (by omega)
  simp_rw [hinner, mul_ite, mul_zero]
  rw [tsum_eq_sum (s := Finset.range (k + 1)) fun a ha => by
    rw [Finset.mem_range] at ha; exact if_neg (by omega)]
  have hμ := NNReal.coe_nonneg μ
  have hν := NNReal.coe_nonneg ν
  have hterm : ∀ a ∈ Finset.range (k + 1),
      (if a ≤ k then pois μ a * pois ν (k - a) else 0) =
        ENNReal.ofReal (Arlib.Probability.poissonPMF μ a *
          Arlib.Probability.poissonPMF ν (k - a)) := by
    intro a ha
    rw [Finset.mem_range] at ha
    rw [if_pos (by omega), poissonPMF_eq, poissonPMF_eq,
      ← ENNReal.ofReal_mul (Arlib.Probability.poissonPMF_nonneg hμ a)]
  rw [Finset.sum_congr rfl hterm, ← ENNReal.ofReal_sum_of_nonneg fun a _ => mul_nonneg
      (Arlib.Probability.poissonPMF_nonneg hμ a) (Arlib.Probability.poissonPMF_nonneg hν _),
    Arlib.Probability.poissonPMF_conv, poissonPMF_eq]
  push_cast
  rfl

end

end Pepin
