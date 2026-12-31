# Pepin
Pepin is a streaming approximate counter for DNF formulas. It estimates how many
assignments satisfy a DNF, or with weights, the probability that a random
assignment does. With probability at least 1-δ, the estimate is within a factor
1±ε of the truth. Geometrically, it estimates the volume of a union of
overlapping boxes in n dimensions. It is based on the IJCAI 2023 paper
[Engineering an Efficient Approximate DNF-Counter](https://www.ijcai.org/proceedings/2023/226),
and its guarantee is [proven in Lean 4](#proof).

Try it [in your browser](https://meelgroup.github.io/pepin/), or watch
[a visualization of how it works](https://meelgroup.github.io/pepin/visualize.html).

## Pepin is a streaming counter
Pepin reads the DNF **once, one cube at a time, and never stores the formula**:

- Memory depends on ε, δ and the number of variables, not on the number of
  cubes. The input can be far larger than RAM, or be piped in from another
  program as it is generated.
- The estimate can be read after any cube, with the same (ε, δ) guarantee.

## Installing
- Binaries: [releases](https://github.com/meelgroup/pepin/releases).
- Python: `pip install pypepin`, see [Python](#python).
- Nix: `nix shell github:meelgroup/pepin#pepin`.
- From source:
  ```shell
  sudo apt-get install libgmp-dev zlib1g-dev cmake build-essential git
  git clone --recurse-submodules https://github.com/meelgroup/pepin
  cd pepin && mkdir build && cd build
  cmake .. && make -j$(nproc)
  ```

## Usage
```plain
$ cat myfile.dnf
p dnf 20
1 2 3 0
1 -5 0
$ ./pepin --epsilon 0.15 --delta 0.1 myfile.dnf
[...]
c [dnfs] Low-precision approx num points: 327936
c [dnfs] Weight no. solutions: 1281/4096
```
The file has 20 variables and two cubes: `x1 ∧ x2 ∧ x3` (2^17 = 131072
solutions) and `x1 ∧ ¬x5` (2^18 = 262144). They share the 2^16 solutions of
`x1 ∧ x2 ∧ x3 ∧ ¬x5`, so the exact count is 327680. Pepin's estimate is 0.08%
off, well within the 15% allowed. `Weight no. solutions` is the fraction of all
assignments that satisfy the DNF: 1281/4096 ≈ 327936/2^20.

Options: `--epsilon`, `--delta`, `--seed`, `--print-every N` (print the estimate
after every `N` cubes) and `--sparse` (`auto`, `0` dense or `1` hash: how
samples are stored). The input may be gzipped.

### Input format
- The header `p dnf VARS` comes first. A cube count after `VARS`, as in the old
  format, is ignored. `p cnf` gives a warning, and the file is still read as a
  DNF.
- Each cube is one line of nonzero literals ending in `0`. A negative number is
  a negated variable.
- `c` lines are comments.
- `w LIT WEIGHT` sets the probability that `LIT` is true, before the first
  cube and once per variable. `WEIGHT` is a fraction such as `2/3`, a decimal
  such as `0.25`, or `0` or `1`. `w -3 1/4` means `x3` is false with
  probability 1/4. Unset variables have weight 1/2.

Tabs, two cubes on a line, a cube split over lines, a malformed weight and
anything else that is not of this form are errors.

## Python
```shell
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
`estimate()` is a `Fraction`. With the same seed and representation, it is
exactly the `pepin` binary's result on the same input. See
[python/README.md](python/README.md) for the whole interface.

## C++ library
`make install` installs the library and its header `pepin/pepin.h`:
```cpp
#include <pepin/pepin.h>
#include <iostream>
using namespace PepinNS;

int main() {
  Pepin pepin(0.1, 0.05); // epsilon, delta
  pepin.new_vars(20);
  pepin.set_var_weight(0, 2, 3); // var 1 is true with probability 2/3

  pepin.add_clause({itol(1), itol(2), itol(3)});
  std::cout << "After 1 cube: " << *pepin.get_low_prec_appx_weighted_sol() << std::endl;
  pepin.add_clause({itol(1), itol(-5)});
  std::cout << "After 2 cubes: " << *pepin.get_low_prec_appx_weighted_sol() << std::endl;
  return 0;
}
```
The estimates are probabilities, here about 5/12 at the end.
`get_low_prec_appx_num_points()` gives the number of solutions instead (without
weights), and `get_appx_weighted_sol()` the exact `mpq_t`. Instances are
independent and can run in parallel threads.

## Changes from the IJCAI'23 paper
- **Streaming**: the paper's threshold depends on the total number of cubes `m`. Here cube
  `i` gets `max(12·ln(8/δ)/ε², 6·ln(2(i+1)(i+2)/δ))`, so `m` need not be known, and the
  guarantee holds after every cube.
- **Starting rate**: the paper samples with probability 1 at first, which its analysis does not
  cover when the union is smaller than a quarter of the threshold. Pepin now starts at a rate
  of `2^k0 ≥ 3·ln(8/δ)/ε²` expected copies per point.
- **Sampling**: new copies are always drawn by Poisson. Each copy draws its survival level once,
  when it is made, instead of flipping a coin at every halving. The law is the same, but the
  run becomes a fixed function of independent draws.
- The smaller threshold makes Pepin about 4x faster at ε ≤ 0.3 (1.1–12x per instance), and
  about as fast at ε = 0.8.

## Proof
[proofs/](proofs/) has a Lean 4 proof (`lake build`, no `sorry`) that after any number of
cubes the estimate is within `1 ± ε` of the true count, except with probability at most δ,
for `ε ≤ 1`. The proof is about a model of the sampler, so it relies on:
- the C++ code matching that model (checked by reading the code and by fuzzing);
- the PRNG and the lazily drawn variable values behaving like independent fair coins (for a
  weight `p/q`, the hash representation is off by up to `q/2^32`);
- the stopping point not depending on Pepin's random choices;
- `double` rounding in the thresholds and the Poisson mean being harmless;
- the compiler, libstdc++, GMP, the Lean kernel and Mathlib being correct.

[proofs/README.md](proofs/README.md) lists every assumption in detail, and the credits.

## Testing
`ctest` in `build/` runs the parser tests (needs `pip install lit`), checks of
the binary and the library against exact counts, and a short fuzz run. Build
with `-DBUILD_PYTHON_EXTENSION=ON` to also test the Python module.

`scripts/fuzz_test.py` fuzzes the binary and the library with random DNFs:
weighted, unweighted, edge cases and invalid input. It checks every
representation against exact counts from
[ganak](https://github.com/meelgroup/ganak) or brute force, or against
[DNFKLM](https://gitlab.com/Shrotri/DNF_Counting/) for big unweighted ones:
```bash
cd build
ln -s ../scripts/* .
./fuzz_test.py                  # 30s on all physical cores
./fuzz_test.py --replay SEED    # re-run a failure, keeping its file in out/
./fuzz_session.sh --num 16      # tmux windows fuzzing forever
```

## License
MIT
