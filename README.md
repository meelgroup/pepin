# Pepin
Pepin is a DNF streaming counting tool that gives the number of approximate
points in a volume given a set of n-dimensional boxes that may intersect. Think
of it as a tool that takes a set of cubes in space and approximates the total
volume of all cubes. The related research paper, published at IJCAI 2023 is
[Engineering an Efficient Approximate
DNF-Counter](https://www.ijcai.org/proceedings/2023/226).

The tool takes in a set of cubes from a DNF file, such as this, that has 20
dimensions, and 2 cubes:
```plain
$ cat myfile.dnf
p dnf 20
1 2 3 0
1 -5 0
```

And outputs a probabilistically approximate count.

## Pepin is a streaming counter
Pepin reads the DNF **once, one clause at a time, and never stores the
formula**:

- Memory depends on ε, δ and the number of variables, but not on the number
  of clauses. The input can be far larger than RAM, or be piped in from
  another program as it is generated.
- The estimate is available after any number of clauses, with the same (ε, δ)
  guarantee: `--print-every N` prints it every `N` clauses, and the library can
  be asked at any point. The header is `p dnf VARS`; a clause count after it,
  as in the old format, is ignored. Weights must be declared before the first clause.

## Changes from the IJCAI'23 paper
- **Streaming**: the paper's threshold depends on the total number of clauses `m`. Here clause
  `i` gets `max(12·ln(8/δ)/ε², 6·ln(2(i+1)(i+2)/δ))`, so `m` need not be known, and the
  guarantee holds after every clause.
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
clauses the estimate is within `1 ± ε` of the true count, except with probability at most δ,
for `ε ≤ 1`. The proof is about a model of the sampler, so it relies on:
- the C++ code matching that model (checked by reading the code and by fuzzing);
- the PRNG and the lazily drawn variable values behaving like independent fair coins (for a
  weight `p/q`, the hash representation is off by up to `q/2^32`);
- the stopping point not depending on Pepin's random choices;
- `double` rounding in the thresholds and the Poisson mean being harmless;
- the compiler, libstdc++, GMP, the Lean kernel and Mathlib being correct.

[proofs/README.md](proofs/README.md) lists every assumption in detail, and the credits.

## Building
You can try out Pepin [from your browser](https://meelgroup.github.io/pepin/), or
watch [a visualization of how it works](https://meelgroup.github.io/pepin/visualize.html).

We suggest downloading a [released
binary](https://github.com/meelgroup/pepin/releases). You can also use it via
Nix: simply [install Nix](https://nixos.org/download/) and then:
```shell
nix shell github:meelgroup/pepin#pepin
```
You will then have the `pepin` binary available in your path.

If you want to build it from source, you can do so with the following commands:
```plain
sudo apt-get install libgmp-dev zlib1g-dev cmake build-essential git
git clone https://github.com/meelgroup/pepin
mkdir build
cd build
cmake ..
make
```

## Usage
Run it via:
```plain
./pepin --epsilon 0.15 --delta 0.1 myfile.dnf
[...]
c [dnfs] Low-precision approx num points: 348672
```

Notice that the cube `1 2 3` has `2**17=131072` points, and `1 -5` has
`2**18=262144`, so a total of 393216. But they overlap, `1 2 3 -5` is counted
twice. So the exact number is: 327680. Hence, we over-approximated a bit here.
The error is `1.0-348672/327680=-0.064`, so about 6.4%. This is well below the
advertised 15% error allowed (i.e. epsilon 0.15).

## Sample Representation
Pepin automatically picks how it stores its samples. If you suspect the other
representation could be faster, try `--sparse 0` (dense) or `--sparse 1` (hash).
Dense stores every variable of each sample, while hash stores only the variables
of the clause that generated it and derives the rest on demand.

## Weighted Counting
Pepin is a streaming, weighted approximate model. Because it works with data
streams, you must declare the weights of all literals before you start the
stream. Hence, the weights need to be declared at the top of the DNF file. Here
is an example:
```plain
$ cat myfile-weighted.dnf
p dnf 20
w 1 2/3
w 2 3/4
1 2 3 0
1 -5 0
```

The weights of variables 1 and 2 are now declared to be 2/3 and 3/4,
respectively. The rest of the variables will have weight 1/2 by default.

## Library Use
You can install the library with `sudo make install`. Then, the installed
header file `pepin/pepin.h` can be used as a library:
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

The estimates are probabilities: the chance that an assignment, drawn by the
weights, satisfies the DNF; here about `5/12` at the end.
`get_low_prec_appx_num_points()` gives the number of satisfying assignments
instead (without weights). Results can be asked for after any clause.

The library is clean -- it cleans up after itself, you can have more than one
in memory, you can even run them in parallel, if you wish.

## Fuzzing
`fuzz_test.py` generates random DNFs (weighted, unweighted, edge cases, invalid
inputs), runs both representations, and checks them against an exact count from
[ganak](https://github.com/meelgroup/ganak) (found at `../ganak/build/ganak` or in
`PATH`, or given with `--ganak`), brute force for tiny instances, or
[DNFKLM](https://gitlab.com/Shrotri/DNF_Counting/) (`./DNFKLM`) for big unweighted
ones. It checks that results are within ε at a rate allowed by δ, and prints
how often each of pepin's internal code paths (`c [stats]` lines) was exercised.
```bash
cd build
ln -s ../scripts/* .
./fuzz_test.py                  # 30s on all physical cores
./fuzz_test.py -j 12 --only 5000
./fuzz_test.py --replay SEED    # re-run a failing test, keeps its file in out/
./fuzz_session.sh --num 16      # tmux windows fuzzing forever
```
Failing inputs are kept in `out/` with a `.txt` describing the failure.

## License
MIT license all the way through
