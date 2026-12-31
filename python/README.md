# pypepin

Python bindings to [Pepin](https://github.com/meelgroup/pepin), a streaming approximate DNF
counter. It estimates the probability that a random assignment satisfies a DNF, within a
factor `1 ± epsilon` of the truth, except with probability at most `delta`. Cubes are added one
at a time, and the estimate can be read after any of them, with the same guarantee.

```
pip install pypepin
```

```python
from fractions import Fraction
from pypepin import Counter

c = Counter(20, epsilon=0.1, delta=0.05)  # variables 1..20
c.set_weight(1, Fraction(2, 3))           # x1 is true with probability 2/3, the rest 1/2
c.add_cube([1, 2, 3])                     # x1 and x2 and x3
print("after 1 cube: ", float(c.estimate()))  # about 1/6
c.add_cube([1, -5])                       # x1 and not x5
print("after 2 cubes:", float(c.estimate()))  # about 5/12

u = Counter(20, epsilon=0.1, delta=0.05)
u.add_cubes([[1, 2, 3], [1, -5]])
print("solutions:", int(u.count()))       # about 327680
```

- `Counter(nvars, epsilon=0.5, delta=0.36, seed=1, representation='auto', verbosity=0)`:
  `representation` is `'auto'`, `'dense'` or `'hash'`.
- `set_weight(lit, weight)`: before the first cube, once per variable. `lit` is negative for a
  negated variable. `weight` is a `Fraction`, an `int`, a string such as `'1/3'` or `'0.3'`, a
  float (by its decimal form: `0.3` is `3/10`), or a `(num, den)` tuple, kept unreduced.
- `add_cube(lits)`, `add_cubes(cubes)`: literals are nonzero, 1-based integers.
- `estimate()`: the probability, as a `Fraction`. `count()`: `estimate() * 2**nvars`, the number
  of solutions when there are no weights.
- `nvars`, `num_cubes`, `epsilon`, `delta`, `seed`.

With the same seed and representation, the result is exactly that of the `pepin` binary on the
same input, with weights written as `w lit num/den`. Bad input raises `ValueError`,
`TypeError` or `RuntimeError`.

The (ε, δ) guarantee is proven in Lean 4, see
[proofs/](https://github.com/meelgroup/pepin/tree/main/proofs). The algorithm is described in
*Engineering an Efficient Approximate DNF-Counter*, IJCAI 2023.
