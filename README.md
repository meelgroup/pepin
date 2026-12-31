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
p dnf 20 2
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
- The `p dnf VARS CLS` header must give the exact number of clauses: the
  estimate is only available after exactly that many have been read. Weights
  must be declared before the first clause.
- Every incoming clause is checked against the whole in-memory sample bucket,
  about `4·log2(m)·log2(1/δ)/ε²` samples for `m` clauses. The run time is
  therefore roughly proportional to `m` times that, whatever the structure of
  the formula.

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

## Sample Representation Modes
Pepin keeps a bucket of in-progress samples in memory while it streams the
input. Two internal representations are available via `--sparse N`; both
return the same approximate count (within the ε / δ envelope) and support
weights, they differ only in time and memory:

- `--sparse 0` — **dense** (default). Each sample is `nvars`-wide, packed at
  2 bits per variable. Per-sample memory grows linearly in `nvars`.
- `--sparse 1` — **hash**. Each sample stores a 64-bit seed plus the sorted
  list of variables pinned by its clause. Unpinned variables are derived on
  demand from `hash(seed, var)` and the variable's weight, so samples are
  read-only during the bucket scan. Per-sample memory does not depend on
  `nvars`. (`--sparse 2` is accepted as an alias.)

Use hash when `nvars` is large or clauses are short. Random monotone
instances, 50k clauses, ε=0.1, δ=0.05, CPU seconds:

| nvars | k=2   | k=3   | k=5   | k=8   |
|------:|------:|------:|------:|------:|
| 10k   | 160 / 22  | 131 / 26  | 104 / 35  | 88 / 27   |
| 100k  | >600 / 27 | >600 / 32 | 352 / 39  | 173 / 51  |
| 1M    | OOM / 42  | OOM / 40  | OOM / 43  | OOM / 45  |

(dense / hash; OOM = over 3.5 GB, hash used ≤ 27 MB). Dense can still be
slightly faster on small `nvars` with wide clauses, see below.

## Note on tight (ε, δ) PAC bounds
Burkhardt, Harris, and Schmitt (*Scalable Algorithms for Approximate DNF
Model Counting*, Figure 1: n=15,000, m=11,250, ε=0.1, δ=0.05) speculate
that Pepin will "become much slower for the tighter bounds ε=0.1, δ=0.05"
than at the looser ε=0.8, δ=0.36 it was originally benchmarked on. It
doesn't — wall times in seconds on monotone random instances:

| k  | dense | hash |
|---:|------:|-----:|
|  3 |  8.29 | 3.82 |
|  5 |  5.44 | 4.15 |
|  8 |  4.20 | 4.34 |
| 13 |  4.22 | 4.66 |
| 21 |  3.60 | 4.70 |
| 34 |  3.22 | 4.78 |

## Weighted Counting
Pepin is a streaming, weighted approximate model. Because it works with data
streams, you must declare the weights of all literals before you start the
stream. Hence, the weights need to be declared at the top of the DNF file. Here
is an example:
```plain
$ cat myfile-weighted.dnf
p dnf 20 2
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
#include <iomanip>
#include <vector>
using namespace PepinNS;

int main() {
  Pepin pepin;
  pepin.new_vars(20);
  pepin.set_n_cls(2);

  typedef std::vector<Lit> CL;
  pepin.add_clause(CL{itol(1), itol(2), itol(3)});
  pepin.add_clause(CL{itol(1), itol(-5)});
  auto weigh_nsols = pepin.get_low_prec_appx_weighted_sol();
  std::cout << "Solution: " << std::scientific << *weigh_nsols << "std::endl;

  return 0;
}
```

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
