# Suspected bugs

## FIXED: `poisson()` center cache ignored the probability argument (`--fastcenter 1`)

`PepinInt::poisson()` cached `center_for_a` keyed on `(sampl_prob_expbit, n_local)` only, but
`magic()` called it both as `poisson(n, sampl_prob)` and, in the halving loop, as
`poisson(samples_needed, 1/2)`. When `samples_needed == n` (small clause precision, expbit 0),
the halving call reused `n * 2^-expbit` instead of `samples_needed / 2`.

Confirmed by the fuzzer's same-seed `--fastcenter 0` vs `1` differential (seed 1765: 1/8 vs 5/8).
Fixed by replacing the halving call with binomial thinning and dropping the caches altogether:
the center is now computed from the mpz mantissa, so `--fastcenter` is a no-op.
