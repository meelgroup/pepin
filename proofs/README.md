# Lean 4 proof of Pepin's (ε, δ) guarantee

```
lake exe cache get   # prebuilt Mathlib
lake build
```

Main theorem: `Pepin.pepin_sampler_correct` in `Pepin/Sampler.lean`. Let `realRun` be Pepin's
sampler run on sets of points `S 0, S 1, …` (one set per clause). After any number of sets
`T + 1`, its estimate is within `(1 ± ε)·|S 0 ∪ … ∪ S T|` except with probability at most
`δ`. It needs `0 < ε ≤ 1`, `0 < δ ≤ 1` and a starting rate `c ≥ 12·ln(8/δ)/(4ε²)`.
`lake build` checks it with no `sorry`. It uses only Lean's standard axioms (`propext`,
`Classical.choice`, `Quot.sound`).

## Files

- `Pepin/Algorithm.lean`: the thresholds and the level rule, as functions of the bucket sizes.
  The threshold at clause `i` (from 0) is `⌈max(12·ln(8/δ)/ε², 6·ln(2(i+1)(i+2)/δ))⌉`.
- `Pepin/Tails.lean`: Chernoff bounds for Poisson variables.
- `Pepin/Correctness.lean`: `pepin_correct`, the guarantee for any random bucket sizes that are
  Poisson with the right means and shrink as the level goes up.
- `Pepin/PoissonProcess.lean`: Poisson processes as probability mass functions. Keeping each
  mark with probability `a` scales the mean by `a` (thinning), and independent Poisson counts
  add.
- `Pepin/Sampler.lean`: the sampler of `src/pepin-int.cpp` as a probabilistic program
  (`realStep`, `realRun`). `realRun_eq` shows that it has exactly the law of a function of
  independent draws, one per set, made at level 0. Those draws give Poisson bucket sizes, so
  `pepin_correct` applies.
- `Arlib/Probability/Poisson.lean`: the Poisson toolkit, copied from arlib.
- `papers/`: the papers this builds on, see below.

## What the proof relies on

The proof is about a model of Pepin, not about the C++ itself. These are all the places where
the code or its environment could differ from the model, and everything the guarantee rests
on beyond what Lean checks.

**The model and the C++ code.** Each of these is checked only by reading the code and by
fuzzing (`scripts/fuzz_test.py`), not formally:
1. `realStep` is what `PepinInt::add_clause` and `magic()` do. That is, in this order: drop the
   copies of points of the clause; go up to the first level where the expected number of new
   copies is at most the threshold, dropping the copies whose level ran out; draw the new
   copies; go up while bucket plus new copies hold at least the threshold; add the surviving
   new copies. The estimate is the bucket size divided by the rate `c/2^level`.
2. The threshold at clause `i` and the starting rate `c = 2^k0` are computed in `double`
   (`calc_acc_thresh`, `calc_thresh`, `calc_k0`). The model uses exact reals, so a rounding
   error could make a threshold off by one, or `c` slightly below `A/4`.
3. The number of new copies is drawn by `std::poisson_distribution` with a `double` mean,
   which is rounded to 53 bits (`mpz_get_d_2exp`). The model draws an exact Poisson.
4. **Lazy points.** The model draws each new copy as a uniform point of the clause, all at
   once. The C++ fixes only the clause's variables, and draws every other variable the first
   time a later clause looks at it (deferred decisions). In the hash representation those
   bits come from a hash of a per-sample seed, not from the PRNG. For a variable of weight
   `p/q` it draws `1` with a multiply-shift of the hash (`((h >> 32)·q) >> 32 < p`), which is
   off from `p/q` by up to `q/2^32`. The dense representation draws exactly, with
   `std::uniform_int_distribution`.
5. **Weights.** The model counts points. The C++ turns a weighted formula into points by
   splitting each variable of weight `p/q` into `q` sub-points, `p` of them true, and divides
   the count by `prod_precision`, the product of all `q`s. That this gives the weighted count
   of the DNF, and that `S i` is the set of points of clause `i`, is not formalized. The
   variables added to pad `nvars` to a multiple of 4 are taken into account the same way.
6. **Contradictory clauses** (`x` and `¬x`) are skipped by the C++. The model processes them
   as empty sets. Both then stay at the same level, because the bucket after the previous
   clause is below its threshold and the thresholds never decrease. This is argued here,
   not proven.
7. **Only the exact estimate is covered**: `get_appx_weighted_sol`, the `mpq`. The
   low-precision outputs (`get_low_prec_appx_*`, `double`/`mpf`) round it.
8. **The parameters.** The library accepts `ε > 1`, the theorem needs `ε ≤ 1`. The number of
   copies must fit in 64 bits (Pepin exits with an error otherwise) and memory must suffice.
9. **When you stop.** `T` must be fixed independently of Pepin's random choices. Reading the
   estimate after every clause and stopping once it looks good is not covered.

**Randomness.** The PRNG (`std::mt19937_64`, seeded with `--seed`) and the hash of the hash
representation are assumed to behave like independent fair coins. Levels are drawn by counting
trailing zero bits of PRNG words, which is an exact geometric distribution under that
assumption.

**Software that is trusted, not checked:**
- the C++ compiler, libstdc++ (`std::poisson_distribution`, `std::mt19937_64`, `std::sort`)
  and GMP;
- the operating system and hardware;
- the Lean 4 kernel (v4.15.0), and that Mathlib's (v4.15.0) definitions mean what they say
  (`PMF`, `PMF.bind`, `PMF.uniformOfFinset`, `PMF.bernoulli`, `poissonPMF`, `Real.log`, …);
- that the statement of `pepin_sampler_correct` and the definitions it uses (`realRun`,
  `realEstimate`, `thr`, `seen`) say what is claimed above. These are the parts to read to
  trust the result.

## Credits

- **Pepin**: Mate Soos, Uddalok Sarkar, Divesh Aggarwal, Sourav Chakraborty, Kuldeep S. Meel,
  Maciej Obremski. *Engineering an Efficient Approximate DNF-Counter*, IJCAI 2023
  (`papers/pepin-ijcai23-2407.19946.pdf`). This is the algorithm and the Poisson-model
  analysis. The proof here follows its structure, and closes a gap in it: there the sampling
  probability starts at 1, so a union smaller than a quarter of the threshold is covered by
  no case. Here the rate starts at `c ≥ A/4`.
- **Streaming union estimation**: Kuldeep S. Meel, N. V. Vinodchandran, Sourav Chakraborty.
  *Estimating Size of the Union of Sets in Streaming Model*, PODS 2021, revised as
  arXiv 2607.26997. This is the bucket-and-levels idea that Pepin builds on.
- **Lean**: the Lean proof of that paper, <https://github.com/meelgroup/delphic21lean>, was the
  starting point for how to formalize such a proof. Its code is not used, as it covers a
  different algorithm and does not build against a public arlib.
- **arlib** by Kuldeep S. Meel (<https://github.com/meelgroup/arlib>, Apache 2.0, see
  `LICENSE-arlib`): `Arlib/Probability/Poisson.lean` is copied from it unchanged. It supplies
  the Poisson mass function, its convolution and the exponential tilts the Chernoff bounds
  use.
- **Mathlib** (<https://github.com/leanprover-community/mathlib4>): probability mass functions,
  measures and analysis.
- Related work, kept for reference and not used in the proof: Burkhardt, Harris, Schmitt,
  *Scalable Algorithms for Approximate DNF Model Counting*, arXiv 2601.10511.
- The probability used is classical: Chernoff bounds by exponential tilting, Poisson thinning
  and splitting, and the coupling of an adaptive run with independent draws.
