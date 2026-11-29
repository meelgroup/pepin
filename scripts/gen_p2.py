#!/usr/bin/env python3
# Procedure P2 of Burkhardt, Harris, Schmitt, "Scalable Algorithms for Approximate DNF
# Model Counting" (arXiv:2601.10511), unweighted (rho = 1/2). Defaults match their Fig. 4:
# n = m, alpha = 2, gamma = floor(log2(m)/10), lambda = floor(2*log2(m)).
# Usage: gen_p2.py <m> <out.dnf> [--n N] [--alpha A] [--gamma G] [--lam L] [--seed S]
import argparse
import math
import random

ap = argparse.ArgumentParser()
ap.add_argument("m", type=int)
ap.add_argument("out")
ap.add_argument("--n", type=int)
ap.add_argument("--alpha", type=int, default=2)
ap.add_argument("--gamma", type=int)
ap.add_argument("--lam", type=int)
ap.add_argument("--seed", type=int, default=1)
a = ap.parse_args()
m = a.m
n = a.n if a.n is not None else m
gamma = a.gamma if a.gamma is not None else int(math.log2(m) / 10)
lam = a.lam if a.lam is not None else int(2 * math.log2(m))
rng = random.Random(a.seed)

# The paper leaves open whether added vars may repeat or hit the stem; we draw them
# distinct and outside the stem, so no clause contains both v and -v.
phi = {}
while len(phi) < m:
    stem_vars = rng.sample(range(1, n + 1), gamma)
    stem = [v if rng.random() < 0.5 else -v for v in stem_vars]
    stem_set = set(stem_vars)
    for _ in range(m // a.alpha):
        w = rng.randint(1, lam)
        extra = []
        while len(extra) < w:
            v = rng.randint(1, n)
            if v not in stem_set and v not in extra:
                extra.append(v)
        cl = stem + [v if rng.random() < 0.5 else -v for v in extra]
        key = frozenset(cl)
        if key not in phi:
            phi[key] = cl
        if len(phi) == m:
            break

with open(a.out, "w") as f:
    f.write(f"p dnf {n} {m}\n")
    for cl in phi.values():
        f.write(" ".join(map(str, cl)) + " 0\n")
