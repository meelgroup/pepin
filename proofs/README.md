# Lean 4 proof of Pepin's (ε, δ) guarantee

```
lake exe cache get   # prebuilt Mathlib
lake build
```

Main theorem: `Pepin.pepin_correct` in `Pepin/Correctness.lean`. After any number of clauses
`T + 1`, the estimate is within `(1 ± ε)·|S 0 ∪ … ∪ S T|` with probability at least `1 - δ`.
It needs `ε ≤ 1`, `δ ≤ 1` and a starting rate `c ≥ 12·ln(8/δ)/(4ε²)`.

- `Pepin/Algorithm.lean` models what `src/pepin-int.cpp` does. The threshold at clause `i` is
  `⌈max(12·ln(8/δ)/ε², 6·ln(2(i+1)(i+2)/δ))⌉`, and the level goes up while the expected number
  of new samples, or the bucket, is at least the threshold. The C++ code must keep matching it.
- `Pepin/Tails.lean`: Chernoff bounds for Poisson variables.
- `Pepin/Construction.lean` shows the theorem's assumptions can all hold at once
  (`pepin_correct_quantile`).
- `Arlib/Probability/Poisson.lean`: copied from [arlib](https://github.com/meelgroup/arlib)
  (Apache 2.0, see `LICENSE-arlib`).
- `papers/`: the papers this builds on.

## What is proven and what is not

The run is modelled by the bucket sizes `sz i j`, the number of copies the bucket would hold
at level `j` after clause `i`. The theorem assumes each `sz i j` is Poisson with mean
`|S 0 ∪ … ∪ S i|·c/2^j`, and that it does not grow with `j`. Nothing else about how the sizes
depend on each other is assumed.

Not formalized:
- That Pepin's sampler gives these laws. It draws a Poisson count of uniform positions with
  replacement, removes the samples a new clause covers, and thins by fair coins. Poisson
  splitting and thinning give the laws, but that step is argued on paper only.
- That the PRNG and lazy sampling behave like true randomness.
- How weighted variables turn into points. Each one is split into sub-points by the weight's
  denominator, which is exact but not formalized.

`T` must not depend on Pepin's random choices. A user who keeps reading the estimate and
stops once it looks good gets no guarantee from this proof.

This also fixes a gap in the IJCAI'23 paper's analysis: there the sampling probability starts
at 1, so a small union (`j* = 0`) is covered by no case.
