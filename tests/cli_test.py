#!/usr/bin/env python3
"""Checks the pepin binary against brute-force counts. Usage: cli_test.py PEPIN"""
import gzip
import os
import random
import re
from collections import Counter
import subprocess
import sys
import tempfile
from fractions import Fraction

PEPIN = os.path.abspath(sys.argv[1])
TMP = tempfile.mkdtemp()
EPS, DELTA = 0.3, 0.0001
fails = []


def write(name, text, gz=False):
    path = os.path.join(TMP, name)
    with (gzip.open(path, "wt") if gz else open(path, "w")) as f:
        f.write(text)
    return path


def run(args, stdin=None):
    p = subprocess.run([PEPIN] + args, input=stdin, capture_output=True, text=True, timeout=60)
    return p.returncode, p.stdout + p.stderr


def result(out):
    m = re.search(r"Weight no\. solutions: (\S+)", out)
    return Fraction(m.group(1)) if m else None


def prob(cubes, weights):
    """Exact probability that an assignment drawn by the weights satisfies the DNF."""
    cubes = [frozenset(c) for c in cubes]
    cubes = frozenset(c for c in cubes if not any(-l in c for l in c))
    memo = {}

    def go(cs):
        if not cs:
            return Fraction(0)
        if frozenset() in cs:
            return Fraction(1)
        if cs in memo:
            return memo[cs]
        v = Counter(abs(l) for c in cs for l in c).most_common(1)[0][0]
        w = weights.get(v, Fraction(1, 2))
        res = Fraction(0)
        for lit, p in ((v, w), (-v, 1 - w)):
            if p:
                res += p * go(frozenset(c - {lit} for c in cs if -lit not in c))
        memo[cs] = res
        return res
    return go(cubes)


def dnf(nvars, cubes, weights={}, header=None):
    lines = [header or f"p dnf {nvars}"]
    lines += [f"w {v} {w.numerator}/{w.denominator}" for v, w in weights.items()]
    lines += [" ".join(map(str, c + [0])) for c in cubes]
    return "\n".join(lines) + "\n"


def check(name, ok, out=""):
    print(("ok   " if ok else "FAIL ") + name)
    if not ok:
        fails.append(name)
        print(out[-2000:])


def check_close(name, args, exact, stdin=None):
    rc, out = run(args, stdin)
    got = result(out)
    ok = rc == 0 and got is not None and abs(got - exact) <= EPS * exact + Fraction(1, 10**12)
    check(f"{name}: got {float(got) if got is not None else None} exact {float(exact):.5g}", ok, out)
    return out


def args(path, *extra):
    return ["-e", str(EPS), "-d", str(DELTA)] + list(extra) + [path]


rng = random.Random(1)
for t in range(12):
    nvars = rng.randint(3, 12)
    cubes = [[rng.choice([-1, 1]) * v for v in rng.sample(range(1, nvars + 1), rng.randint(1, nvars))]
             for _ in range(rng.randint(1, 15))]
    weights = {}
    if t % 2:
        for v in rng.sample(range(1, nvars + 1), rng.randint(1, nvars)):
            d = rng.randint(1, 9)
            weights[v] = Fraction(rng.randint(0, d), d)
    exact = prob(cubes, weights)
    path = write(f"r{t}.dnf", dnf(nvars, cubes, weights))
    for sparse in ["auto", "0", "1"]:
        check_close(f"random {t} {'weighted' if weights else 'unweighted'} --sparse {sparse}",
                    args(path, "--sparse", sparse, "-s", str(t + 1)), exact)

cubes = [[1, 2, 3], [1, -5]]
exact = prob(cubes, {})
check_close("old header with a clause count", args(write("old.dnf", dnf(20, cubes, header="p dnf 20 2"))), exact)
check_close("'p cnf' header is only a warning", args(write("cnf.dnf", dnf(20, cubes, header="p cnf 20 2"))), exact)
check_close("wrong clause count is ignored", args(write("old2.dnf", dnf(20, cubes, header="p dnf 20 77"))), exact)
check_close("comments", args(write("c.dnf", "c hello\np dnf 20\nc x\n1 2 3 0\nc y\n1 -5 0\n")), exact)
check_close("stdin", args("/dev/stdin"), exact, stdin=dnf(20, cubes))
w = {1: Fraction(2, 3), 2: Fraction(3, 4)}
check_close("weights", args(write("w.dnf", dnf(20, cubes, w))), prob(cubes, w))
neg = write("wn.dnf", "p dnf 20\nw -1 1/3\n1 2 3 0\n1 -5 0\n")
check_close("weight given for a negative literal", args(neg), prob(cubes, {1: Fraction(2, 3)}))
check_close("weight 0 and 1", args(write("w01.dnf", dnf(4, [[1, 2], [-3]], {1: Fraction(0), 3: Fraction(1)}))),
            prob([[1, 2], [-3]], {1: Fraction(0), 3: Fraction(1)}))
check_close("duplicate literals", args(write("dup.dnf", "p dnf 20\n1 1 2 3 0\n1 -5 -5 0\n")), exact)
check_close("contradictory cube is skipped", args(write("con.dnf", "p dnf 20\n1 2 3 0\n4 -4 0\n1 -5 0\n")), exact)

rc, out = run(args(write("none.dnf", "p dnf 20\n")))
check("no clauses gives 0", rc == 0 and result(out) == 0, out)
rc, out = run(args(write("contra.dnf", "p dnf 5\n1 -1 0\n")))
check("only a contradictory cube gives 0", rc == 0 and result(out) == 0, out)
check_close("empty cube is true everywhere", args(write("empty.dnf", "p dnf 5\n0\n")), Fraction(1))

gzpath = write("g.dnf.gz", dnf(20, cubes), gz=True)
rc, out = run(args(gzpath))
if rc != 0 and ("zlib" in out.lower() or "gz" in out.lower()):
    print("skip gzip input: built without zlib")
else:
    check_close("gzip input", args(gzpath), exact)

big = [[rng.choice([-1, 1]) * v for v in rng.sample(range(1, 25), 6)] for _ in range(40)]
bigpath = write("big.dnf", dnf(24, big))
rc, out = run(args(bigpath, "--print-every", "7", "-s", "5"))
mids = re.findall(r"after (\d+) clauses, weighted no\. solutions", out)
check("--print-every prints every 7 clauses", rc == 0 and mids == [str(i) for i in range(7, 41, 7)], out)
_, a = run(args(bigpath, "-s", "5"))
_, b = run(args(bigpath, "-s", "5"))
check("same seed, same result", result(a) is not None and result(a) == result(b), a + b)
for sparse in ["0", "1"]:
    check_close(f"24 vars, 40 cubes --sparse {sparse}", args(bigpath, "--sparse", sparse), prob(big, {}))
for n in [7, 21, 40]:
    pre = write(f"pre{n}.dnf", dnf(24, big[:n]))
    check_close(f"prefix of {n} cubes", args(pre, "-s", "5"), prob(big[:n], {}))

errors = {
    "weight after a clause": "p dnf 5\n1 0\nw 2 1/3\n",
    "weight above 1": "p dnf 5\nw 1 3/2\n1 0\n",
    "weight with zero divisor": "p dnf 5\nw 1 1/0\n1 0\n",
    "weight for a var not in the header": "p dnf 5\nw 6 1/3\n1 0\n",
    "literal not in the header": "p dnf 5\n1 6 0\n",
    "clause before the header": "1 2 0\np dnf 5\n",
    "weight before the header": "w 1 1/3\np dnf 5\n1 0\n",
    "unknown header": "p xyz 5\n1 0\n",
    "header twice": "p dnf 5\np dnf 5\n1 0\n",
    "header twice, 'p cnf' first": "p cnf 5\np dnf 5\n1 0\n",
    "no header": "c only a comment\n",
    "clause split over two lines": "p dnf 5\n1 2\n3 0\n",
}
for name, text in errors.items():
    rc, out = run(args(write("err.dnf", text)))
    check(f"error: {name}", rc != 0 and "ERROR" in out, out)
for name, extra in {"epsilon 0": ["-e", "0"], "delta 1": ["-d", "1"], "delta 0": ["-d", "0"]}.items():
    rc, out = run(extra + [write("ok.dnf", dnf(5, [[1]]))])
    check(f"error: {name}", rc != 0 and "ERROR" in out, out)
rc, out = run(["/nonexistent/x.dnf"])
check("error: missing file", rc != 0, out)

print(f"{len(fails)} failed" if fails else "all passed")
sys.exit(1 if fails else 0)
