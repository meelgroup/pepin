#!/usr/bin/env python3
"""pypepin must give exactly the pepin binary's result. Usage: fuzz_vs_cli.py --pepin PATH [-n N] [--seed S]"""
import argparse
import os
import random
import re
import subprocess
import sys
import tempfile
from fractions import Fraction

import pypepin

REPRS = {"auto": "auto", "dense": "0", "hash": "1"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pepin", required=True)
    ap.add_argument("-n", type=int, default=300)
    ap.add_argument("--seed", type=int, default=None)
    opts = ap.parse_args()
    seed = opts.seed if opts.seed is not None else random.randrange(1 << 30)
    print(f"seed {seed}")
    rng = random.Random(seed)
    tmp = tempfile.mkdtemp()
    fails = 0
    for t in range(opts.n):
        nvars = rng.choice([1, 3, 10, 30, 100, 1000])
        ncubes = rng.randint(0, 60)
        cubes = [[rng.choice([-1, 1]) * v for v in rng.sample(range(1, nvars + 1), rng.randint(0, min(nvars, 12)))]
                 for _ in range(ncubes)]
        weights = {}
        if rng.random() < 0.5:
            for v in rng.sample(range(1, nvars + 1), rng.randint(1, min(nvars, 8))):
                d = rng.randint(1, 20)
                weights[rng.choice([-1, 1]) * v] = (rng.randint(0, d), d)
        eps = rng.choice([0.05, 0.1, 0.3, 0.8])
        delta = rng.choice([0.01, 0.1, 0.36])
        pseed = rng.randint(1, 10**6)
        repr_ = rng.choice(list(REPRS))
        every = rng.choice([0, 1, 7])

        path = os.path.join(tmp, "t.dnf")
        with open(path, "w") as f:
            f.write(f"p dnf {nvars}\n")
            f.writelines(f"w {l} {n}/{d}\n" for l, (n, d) in weights.items())
            f.writelines(" ".join(map(str, c + [0])) + "\n" for c in cubes)
        cmd = [opts.pepin, "-e", str(eps), "-d", str(delta), "-s", str(pseed), "--sparse", REPRS[repr_]]
        cmd += ["--print-every", str(every)] if every else []
        out = subprocess.run(cmd + [path], capture_output=True, text=True, timeout=60).stdout
        want = Fraction(re.search(r"Weight no\. solutions: (\S+)", out).group(1))
        want_mid = [float(x) for x in re.findall(r"after \d+ clauses, weighted no\. solutions: (\S+)", out)]

        c = pypepin.Counter(nvars, epsilon=eps, delta=delta, seed=pseed, representation=repr_)
        for l, w in weights.items():
            c.set_weight(l, w)
        mid = []
        for i, cube in enumerate(cubes):
            c.add_cube(cube)
            if every and (i + 1) % every == 0:
                mid.append(float(c.estimate()))
        got = c.estimate()
        mid_ok = len(mid) == len(want_mid) and all(abs(a - b) <= 1e-3 * abs(b) for a, b in zip(mid, want_mid))
        if got != want or not mid_ok:
            fails += 1
            print(f"FAIL test {t}: python {got} binary {want}, mid-stream ok: {mid_ok}\n  {' '.join(cmd)}")
            with open(os.path.join(tmp, f"fail{t}.dnf"), "w") as f, open(path) as g:
                f.write(g.read())
    print(f"{opts.n} tests, {fails} failed" + (f", inputs in {tmp}" if fails else ""))
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
