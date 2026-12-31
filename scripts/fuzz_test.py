#!/usr/bin/env python3
# Parallel fuzzer for pepin. Run from build/: ./fuzz_test.py [-j N] [--time S | --num N] [--replay SEED]

import argparse
import gzip
import json
import math
import os
import random
import re
import resource
import shutil
import signal
import stat
import subprocess
import sys
import time
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, FIRST_COMPLETED, wait
from fractions import Fraction

sys.set_int_max_str_digits(0)
REPO = os.path.dirname(os.path.dirname(os.path.realpath(__file__)))
OUT_DIR = "out"
MEM_LIMIT_MB = 750


def physical_cores():
    try:
        cores = set()
        phys = core = None
        with open("/proc/cpuinfo") as f:
            for line in f:
                if line.startswith("physical id"):
                    phys = line.split(":")[1].strip()
                elif line.startswith("core id"):
                    core = line.split(":")[1].strip()
                    cores.add((phys, core))
        if cores:
            return len(cores)
    except OSError:
        pass
    return os.cpu_count() or 1


def unique_file(prefix, suffix=".dnf", max_num_files=100000):
    counter = 1
    while counter <= max_num_files:
        path = f"{OUT_DIR}/{prefix}_{counter}{suffix}"
        try:
            fd = os.open(path, os.O_CREAT | os.O_EXCL, stat.S_IREAD | stat.S_IWRITE)
            os.close(fd)
            return path
        except OSError:
            counter += 1
    print(f"Cannot create unique_file, last try was: {path}")
    sys.exit(-1)


# set in the environment, so that pool workers started by forkserver see them too
def limit_mem():
    if "ASAN_OPTIONS" in os.environ:  # ASan reserves terabytes of address space
        return
    lim = int(os.environ.get("FUZZ_MEM_MB", MEM_LIMIT_MB)) * 1024 * 1024
    try:
        resource.setrlimit(resource.RLIMIT_AS, (lim, lim))
    except (ValueError, OSError):  # macOS may refuse
        pass


def run(cmd, timeout):
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout,
                           preexec_fn=limit_mem)
        return p.returncode, p.stdout + p.stderr, False
    except subprocess.TimeoutExpired as e:
        out = (e.stdout or b"")
        out = out.decode(errors="replace") if isinstance(out, bytes) else out
        return None, out, True


# ---------------------------------------------------------------- generation

def rand_weight(rng, p_det):
    r = rng.random()
    if r < p_det / 2:
        return (0, rng.choice([1, 2, 3, 7]))
    if r < p_det:
        d = rng.choice([1, 2, 3, 7])
        return (d, d)
    if r < p_det + 0.08:
        return (1, 2)
    den = rng.choice([2, 3, 4, 5, 7, 10, 16, 100, 1000, 65535, 65536, 65537, 1 << 20,
                      rng.randint(2, 1 << 31)])
    return (rng.randint(0, den), den)


def pick_term(rng, nvars, k, polarity, window=None):
    k = min(k, nvars)
    if window is None:
        vs = rng.sample(range(1, nvars + 1), k)
    else:
        lo, hi = window
        vs = rng.sample(range(lo, hi + 1), min(k, hi - lo + 1))
    lits = []
    for v in vs:
        if polarity == "monotone":
            lits.append(v)
        elif polarity == "negative":
            lits.append(-v)
        else:
            lits.append(v if rng.random() < polarity else -v)
    return lits


def gen_polarity(rng):
    r = rng.random()
    if r < 0.3:
        return "monotone"
    if r < 0.35:
        return "negative"
    return rng.choice([0.5, 0.5, 0.2, 0.8, 0.05])


def gen_width(rng, nvars):
    r = rng.random()
    if r < 0.4:
        k = rng.randint(1, max(1, min(nvars, 40)))
        return lambda: k
    if r < 0.8:
        lo = rng.randint(1, max(1, min(nvars, 20)))
        hi = rng.randint(lo, max(lo, min(nvars, 60)))
        return lambda: rng.randint(lo, hi)
    mean = rng.uniform(1, max(1.5, min(nvars, 30)))
    return lambda: max(1, min(nvars, int(rng.expovariate(1.0 / mean)) + 1))


def log_uniform(rng, lo, hi):
    return int(round(math.exp(rng.uniform(math.log(lo), math.log(hi)))))


def gen_uniform(rng):
    nvars = log_uniform(rng, 1, 400)
    m = log_uniform(rng, 1, 3000)
    width = gen_width(rng, nvars)
    pol = gen_polarity(rng)
    return nvars, [pick_term(rng, nvars, width(), pol) for _ in range(m)]


def gen_overlap(rng):
    nvars = log_uniform(rng, 4, 200)
    pol = gen_polarity(rng)
    width = gen_width(rng, nvars)
    terms = [pick_term(rng, nvars, width(), pol) for _ in range(rng.randint(1, 20))]
    for _ in range(log_uniform(rng, 1, 1500)):
        base = list(rng.choice(terms))
        r = rng.random()
        if r < 0.3:
            pass
        elif r < 0.6:
            used = {abs(x) for x in base}
            free = [v for v in range(1, nvars + 1) if v not in used]
            for v in rng.sample(free, min(len(free), rng.randint(1, 5))):
                base.append(v if rng.random() < 0.5 else -v)
        elif r < 0.85 and len(base) > 1:
            rng.shuffle(base)
            base = base[:rng.randint(1, len(base) - 1)]
        else:
            i = rng.randrange(len(base)) if base else None
            if i is not None:
                base[i] = -base[i]
        terms.append(base)
    return nvars, terms


def gen_clustered(rng):
    nvars = log_uniform(rng, 8, 2000)
    wsize = rng.randint(2, max(2, min(nvars, 30)))
    width = gen_width(rng, wsize)
    pol = gen_polarity(rng)
    terms = []
    for _ in range(log_uniform(rng, 1, 2000)):
        lo = rng.randint(1, nvars - wsize + 1)
        terms.append(pick_term(rng, nvars, width(), pol, (lo, lo + wsize - 1)))
    return nvars, terms


def gen_tiny_count(rng):
    nvars = log_uniform(rng, 20, 300)
    pol = gen_polarity(rng)
    terms = []
    for _ in range(log_uniform(rng, 1, 500)):
        k = rng.randint(max(1, nvars // 3), nvars)
        terms.append(pick_term(rng, nvars, k, pol))
    return nvars, terms


def gen_huge_count(rng):
    nvars = log_uniform(rng, 2, 1000)
    pol = gen_polarity(rng)
    terms = [pick_term(rng, nvars, rng.randint(1, min(nvars, 3)), pol)
             for _ in range(log_uniform(rng, 10, 5000))]
    return nvars, terms


def gen_edge(rng):
    nvars = rng.choice([0, 1, 2, 3, 4, 5, 7, 8, 9, rng.randint(1, 50)])
    m = rng.choice([0, 1, 2, 3, rng.randint(1, 100)])
    terms = []
    for _ in range(m):
        r = rng.random()
        if nvars == 0 or r < 0.15:
            terms.append([])
            continue
        t = pick_term(rng, nvars, rng.randint(1, nvars), gen_polarity(rng))
        if r < 0.35:
            x = rng.choice(t)
            t.append(-x)
        elif r < 0.5:
            t += [rng.choice(t) for _ in range(rng.randint(1, 3))]
        elif r < 0.6:
            terms.append([-t[0]])
            t = [t[0]]
        rng.shuffle(t)
        terms.append(t)
    return nvars, terms


def gen_big(rng):
    if rng.random() < 0.5:
        nvars = log_uniform(rng, 10000, 200000)
        m = log_uniform(rng, 100, 3000)
    else:
        nvars = log_uniform(rng, 500, 10000)
        m = log_uniform(rng, 5000, 30000)
    width = gen_width(rng, min(nvars, 30))
    pol = gen_polarity(rng)
    return nvars, [pick_term(rng, nvars, width(), pol) for _ in range(m)]


GENERATORS = [
    ("uniform", gen_uniform, 30),
    ("overlap", gen_overlap, 20),
    ("clustered", gen_clustered, 12),
    ("tiny_count", gen_tiny_count, 10),
    ("huge_count", gen_huge_count, 10),
    ("edge", gen_edge, 13),
    ("big", gen_big, 5),
]


def gen_weights(rng, nvars):
    if nvars == 0 or rng.random() < 0.55:
        return {}
    frac = rng.choice([0.01, 0.1, 0.3, 0.7, 1.0])
    vs = [v for v in range(1, nvars + 1) if rng.random() < frac] or [rng.randint(1, nvars)]
    p_det = rng.choice([0, 0, 0.01, 0.05, 0.2])
    return {v: rand_weight(rng, p_det) for v in vs}


def write_dnf(path, nvars, terms, weights, rng, gz, invalid, hdr):
    lines = []
    if rng.random() < 0.2:
        lines.append("c fuzz comment")
    lines.append(f"p dnf {nvars}" + ("" if hdr is None else f" {hdr}"))
    for v, (num, den) in weights.items():
        if rng.random() < 0.3:
            lines.append(f"w -{v} {den - num}/{den}")
        else:
            lines.append(f"w {v} {num}/{den}")
    if invalid == "bigweight":
        lines.append(f"w {rng.randint(1, max(1, nvars))} 5/3")
    elif invalid == "zerodiv":
        lines.append(f"w {rng.randint(1, max(1, nvars))} 1/0")
    elif invalid == "weightvar":
        lines.append(f"w {nvars + rng.randint(1, 10)} 1/3")
    body = [" ".join(map(str, t)) + " 0" for t in terms]
    if body and rng.random() < 0.2:
        for _ in range(rng.randint(1, 5)):
            body.insert(rng.randint(0, len(body)), "c comment between clauses")
    if invalid == "badvar":
        body.append(f"{nvars + rng.randint(1, 10)} 0")
    if invalid == "lateweight" and terms:
        first_cl = next(i for i, l in enumerate(body) if not l.startswith("c"))
        body.insert(rng.randint(first_cl + 1, len(body)), f"w {rng.randint(1, max(1, nvars))} 1/3")
    lines += body
    data = "\n".join(lines) + "\n"
    if gz:
        with gzip.open(path, "wt") as f:
            f.write(data)
    else:
        with open(path, "w") as f:
            f.write(data)


def thresh_of(m, eps, delta):
    t = int(4.0 * (math.log2(m + 1) / (eps * eps)) * math.log2(1.0 / delta))
    return max(t, 16)


def pick_eps_delta(rng, nvars, terms):
    m = max(1, len(terms))
    avgk = sum(len(t) for t in terms) / m if terms else 1
    for _ in range(50):
        eps = rng.choice([0.05, 0.1, 0.2, 0.3, 0.5, 0.8, 0.95])
        delta = rng.choice([0.01, 0.05, 0.1, 0.2, 0.36, 0.5, 0.9])
        th = thresh_of(m, eps, delta)
        work = th * m * (avgk + 1)
        mem = th * (nvars / 4 + 64) * 2
        if work < 5e7 and mem < 250e6:
            return eps, delta, work
    return 0.8, 0.5, thresh_of(m, 0.8, 0.5) * m * (avgk + 1)


# ---------------------------------------------------------------- references

def norm_terms(terms):
    out = []
    for t in terms:
        s = set(t)
        if any(-x in s for x in s):
            continue
        out.append(sorted(s, key=abs))
    return out


def var_probs(nvars, weights):
    return {v: Fraction(*weights[v]) if v in weights else Fraction(1, 2)
            for v in range(1, nvars + 1)}


def exact_brute(nvars, terms, weights):
    terms = norm_terms(terms)
    if any(len(t) == 0 for t in terms):
        return Fraction(1)
    if not terms:
        return Fraction(0)
    probs = var_probs(nvars, weights)
    dens = 1
    for v in range(1, nvars + 1):
        dens *= probs[v].denominator
    pos = []
    neg = []
    for v in range(1, nvars + 1):
        p = probs[v] * dens
        pos.append(int(p))
        neg.append(dens - int(p))
    # each var's weight is scaled by dens; total scaling is dens^nvars
    masks = []
    for t in terms:
        mask = val = 0
        for x in t:
            b = 1 << (abs(x) - 1)
            mask |= b
            if x > 0:
                val |= b
        masks.append((mask, val))
    total = 0
    for a in range(1 << nvars):
        if any((a & mask) == val for mask, val in masks):
            w = 1
            for v in range(nvars):
                w *= pos[v] if (a >> v) & 1 else neg[v]
            total += w
    return Fraction(total, dens ** nvars)


def exact_ganak(ganak, path, nvars, terms, weights, timeout):
    terms = norm_terms(terms)
    if any(len(t) == 0 for t in terms):
        return Fraction(1), "trivial"
    if not terms:
        return Fraction(0), "trivial"
    cnf = path + ".cnf"
    weighted = bool(weights)
    with open(cnf, "w") as f:
        if weighted:
            f.write("c t wmc\n")
        f.write(f"p cnf {nvars} {len(terms)}\n")
        if weighted:
            for v, p in var_probs(nvars, weights).items():
                f.write(f"c p weight {v} {p.numerator}/{p.denominator} 0\n")
                q = 1 - p
                f.write(f"c p weight -{v} {q.numerator}/{q.denominator} 0\n")
        for t in terms:
            f.write(" ".join(str(-x) for x in t) + " 0\n")
    cmd = [ganak, "--prob", "0", "--maxcache", "200", "--mode", "1" if weighted else "0", cnf]
    rc, out, to = run(cmd, timeout)
    os.unlink(cnf)
    if to:
        return None, "ganak_timeout"
    m = re.search(r"^c s exact arb (?:frac|int) (\S+)", out, re.M)
    if rc not in (10, 20, 0) or m is None:
        return None, "ganak_fail"
    val = Fraction(m.group(1))
    if not weighted:
        val /= 2 ** nvars
    return 1 - val, "ganak"


def approx_dnfklm(dnfklm, path, nvars, timeout):
    rc, out, to = run([dnfklm, "0.2", "0.1", path, "1"], timeout)
    if to:
        return None, "dnfklm_timeout"
    m = re.search(r"Final count is 2\^(\S+)", out)
    if m is None:
        return None, "dnfklm_fail"
    return 2.0 ** (float(m.group(1)) - nvars), "dnfklm"


# ---------------------------------------------------------------- pepin

STATS_RE = re.compile(r"^c \[stats\] (\S+)\s+(\S+)$", re.M)
RES_RE = re.compile(r"^c \[dnfs\] Weight no\. solutions: (\S+)$", re.M)
LOWPREC_RE = re.compile(r"^c \[dnfs\] Low-precision weighted no\. solutions: (\S+)$", re.M)


def run_pepin(opts, path, repr_, eps, delta, seed, extra=()):
    cmd = [opts.pepin, "--sparse", str(repr_), "--epsilon", str(eps), "--delta", str(delta),
           "--seed", str(seed), *extra, path]
    rc, out, to = run(cmd, opts.timeout)
    res = None
    if rc == 0:
        m = RES_RE.search(out)
        res = Fraction(m.group(1)) if m else None
    stats = {}
    for k, v in STATS_RE.findall(out):
        try:
            stats[k] = int(v)
        except ValueError:
            stats[k] = v
    return dict(cmd=" ".join(cmd), rc=rc, timeout=to, out=out, res=res, stats=stats)


API_INVALID = ["bigweight", "zerodiv", "weightvar", "badvar", "lateweight", "newvars2", "badeps"]


def write_api_script(path, rng, nvars, terms, weights, hdr, invalid):
    """Library calls equivalent to the file, in a random valid order. Returns the
    clause counts after which a query is made."""
    ws = [f"w {v - 1} {num} {den}" for v, (num, den) in weights.items()]
    if invalid == "bigweight":
        ws.append(f"w {rng.randint(0, max(0, nvars - 1))} 5 3")
    elif invalid == "zerodiv":
        ws.append(f"w {rng.randint(0, max(0, nvars - 1))} 1 0")
    elif invalid == "weightvar":
        ws.append(f"w {nvars + rng.randint(0, 9)} 1 3")
    head = [f"v {nvars}"] + ws if rng.random() < 0.8 else ws + [f"v {nvars}"]
    if invalid == "newvars2":
        head.append(f"v {rng.randint(0, nvars + 3)}")
    cls = [f"c {' '.join(map(str, t))} 0" for t in terms]
    if invalid == "badvar":
        cls.insert(rng.randint(0, len(cls)), f"c {rng.choice([1, -1]) * (nvars + rng.randint(1, 10))} 0")
    if invalid == "lateweight":
        cls.insert(rng.randint(1, len(cls)), f"w {rng.randint(0, max(0, nvars - 1))} 1 3")
    qs = sorted(set(rng.sample(range(len(cls) + 1), min(len(cls) + 1, rng.randint(0, 5)))))
    lines = head[:]
    if 0 in qs:
        lines.append("q")
    for i, c in enumerate(cls):
        lines.append(c)
        if i + 1 in qs:
            lines.append("q")
        if rng.random() < 0.002:
            lines.append("s")
    lines.append("q")
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")
    return [q for q in qs] + [len(cls)]


def run_api(opts, script, repr_, eps, delta, seed, copies, verb=0):
    cmd = [opts.api, str(eps), str(delta), str(seed), str(repr_), str(verb), str(copies), script]
    rc, out, to = run(cmd, opts.timeout * 2)
    qs = [Fraction(m.group(1)) for m in re.finditer(r"^q \d+ (\S+) ", out, re.M)]
    return dict(cmd=" ".join(cmd), rc=rc, timeout=to, out=out, qs=qs)


# ---------------------------------------------------------------- one test

def make_test(seed):
    rng = random.Random(seed)
    names = [g[0] for g in GENERATORS]
    gname = rng.choices(names, weights=[g[2] for g in GENERATORS])[0]
    nvars, terms = dict((g[0], g[1]) for g in GENERATORS)[gname](rng)
    weights = gen_weights(rng, nvars)
    rng.shuffle(terms)
    for t in terms:
        rng.shuffle(t)
    invalid = None
    if rng.random() < 0.04:
        invalid = rng.choice(["bigweight", "zerodiv", "weightvar", "badvar", "lateweight"])
        if invalid == "lateweight" and not terms:
            invalid = "bigweight"
    # a clause count in the header, from the old format, is ignored: it may be missing or wrong
    r = rng.random()
    hdr = len(terms) if r < 0.7 else None if r < 0.8 else \
        len(terms) + rng.randint(1, 1000) if r < 0.9 else rng.randint(0, len(terms))
    gz = rng.random() < 0.1
    eps, delta, work = pick_eps_delta(rng, nvars, terms)
    return rng, gname, nvars, terms, weights, invalid, gz, eps, delta, work, hdr


def test_one(opts, seed, keep=False):
    t_start = time.time()
    rng, gname, nvars, terms, weights, invalid, gz, eps, delta, work, hdr = make_test(seed)
    path = unique_file(f"fuzz_s{seed}", ".dnf.gz" if gz else ".dnf")
    write_dnf(path, nvars, terms, weights, rng, gz, invalid, hdr)
    r = dict(seed=seed, gen=gname, nvars=nvars, ncls=len(terms), weighted=bool(weights),
             invalid=invalid, gz=gz, eps=eps, delta=delta, file=path, fails=[], runs=[],
             ref_kind=None, ref=None, oom=False, timeouts=0, t_start=t_start)

    def fail(msg, **extra):
        r["fails"].append(dict(msg=msg, **extra))

    if invalid is not None:
        p = run_pepin(opts, path, rng.randint(0, 1), eps, delta, rng.randint(1, 10**6))
        if p["timeout"] or p["rc"] is None or p["rc"] < 0 or p["rc"] == 0 or "ERROR" not in p["out"]:
            fail(f"invalid input ({invalid}) not rejected cleanly: rc={p['rc']}",
                 cmd=p["cmd"], out=p["out"][-2000:])
        if opts.api:
            inv = rng.choice(API_INVALID)
            if inv == "lateweight" and not terms:
                inv = "badeps"
            script = unique_file(f"fuzz_s{seed}_api", ".txt")
            write_api_script(script, rng, nvars, terms, weights, hdr, inv)
            e, d = eps, delta
            if inv == "badeps":
                e, d = rng.choice([(0, delta), (-1, delta), (eps, 0), (eps, 1), (eps, 2)])
            a = run_api(opts, script, rng.choice(["auto", 0, 1]), e, d, rng.randint(1, 10**6), 1)
            r["api_invalid"] = inv
            if a["timeout"] or a["rc"] is None or a["rc"] <= 0 or "ERROR" not in a["out"]:
                fail(f"invalid API use ({inv}) not rejected cleanly: rc={a['rc']}",
                     cmd=a["cmd"], out=a["out"][-2000:])
            else:
                os.unlink(script)
        return finish(r, keep)

    pseed = rng.randint(1, 10**6)
    for repr_ in (0, 1):
        p = run_pepin(opts, path, repr_, eps, delta, pseed)
        r["runs"].append(dict(repr=repr_, res=p["res"], stats=p["stats"], cmd=p["cmd"]))
        if p["timeout"]:
            r["timeouts"] += 1
            if work < 1e6:
                fail("pepin timeout on a tiny instance (hang?)", cmd=p["cmd"])
        elif p["rc"] != 0 or p["res"] is None:
            if work >= 1e6 and ("bad_alloc" in p["out"] or "memory" in p["out"].lower()):
                r["oom"] = True
            else:
                fail(f"pepin crashed/failed rc={p['rc']}", cmd=p["cmd"], out=p["out"][-3000:])

    # same seed on a cosmetically different file (gz toggled, weight lines
    # reordered, comments): must be bit-identical. So must auto and the mode it picks
    if not r["fails"] and not r["oom"] and not r["timeouts"]:
        repr_ = rng.choice([0, 1, "auto", "auto"])
        path2 = unique_file(f"fuzz_s{seed}_alt", ".dnf" if gz else ".dnf.gz")
        w2 = list(weights.items())
        rng.shuffle(w2)
        write_dnf(path2, nvars, terms, dict(w2), random.Random(seed + 1), not gz, None, hdr)
        q = run_pepin(opts, path2, repr_, eps, delta, pseed)
        r["alt_diff_tested"] = True
        base = r["runs"][int(q["stats"].get("repr") == "hash") if repr_ == "auto" else repr_]
        if repr_ == "auto" and "repr" in q["stats"]:
            r["auto_" + q["stats"]["repr"]] = True
        if q["timeout"]:
            r["timeouts"] += 1
            os.unlink(path2)
        elif q["res"] != base["res"]:
            fail("same seed, cosmetically different file gives a different result",
                 a=f"{base['cmd']} -> {base['res']}", b=f"{q['cmd']} -> {q['res']}")
        else:
            os.unlink(path2)

    # streaming: the estimate printed after T clauses must be what a run on just those T
    # clauses gives, and must be accurate for them
    if not r["fails"] and not r["oom"] and not r["timeouts"] and terms:
        T = rng.randint(1, len(terms))
        repr_ = rng.choice([0, 1, "auto"])
        q = run_pepin(opts, path, repr_, eps, delta, pseed, ("--print-every", str(T)))
        path3 = unique_file(f"fuzz_s{seed}_prefix", ".dnf")
        write_dnf(path3, nvars, terms[:T], weights, random.Random(seed + 2), False, None, hdr)
        q3 = run_pepin(opts, path3, repr_, eps, delta, pseed)
        m = re.search(rf"^c \[dnfs\] after {T} clauses, weighted no\. solutions: (\S+)$", q["out"], re.M)
        m3 = LOWPREC_RE.search(q3["out"])
        if q["timeout"] or q3["timeout"]:
            r["timeouts"] += 1
            os.unlink(path3)
        elif m is None or m3 is None or m.group(1) != m3.group(1):
            fail(f"estimate after {T} clauses differs from a run on those clauses only",
                 a=f"{q['cmd']} -> {m and m.group(1)}", b=f"{q3['cmd']} -> {m3 and m3.group(1)}")
        else:
            os.unlink(path3)
            r["prefix_tested"] = True
            if nvars <= 12:
                ref = exact_brute(nvars, terms[:T], weights)
                est = float(m.group(1))
                within = abs(est - float(ref)) <= eps * float(ref) * (1 + 1e-3) + 1e-300
                r["prefix_acc"] = dict(within=within, ratio=est / float(ref) if ref else None)

    # the library, called directly in a random valid order, from several threads at once,
    # querying at random points: same results as the command line
    if opts.api and not r["fails"] and not r["oom"] and not r["timeouts"] and rng.random() < 0.5:
        repr_ = rng.choice([0, 1, "auto"])
        script = unique_file(f"fuzz_s{seed}_api", ".txt")
        at = write_api_script(script, rng, nvars, terms, weights, hdr, None)
        a = run_api(opts, script, repr_, eps, delta, pseed, rng.choice([1, 1, 2, 4]),
                    rng.choice([0] * 8 + [1, 2]))
        want = [r["runs"][0]["res"], r["runs"][1]["res"]] if repr_ == "auto" else [r["runs"][repr_]["res"]]
        if a["timeout"]:
            r["timeouts"] += 1
            os.unlink(script)
        elif a["rc"] != 0 and work >= 1e6 and "bad_alloc" in a["out"]:
            r["oom"] = True  # the threads share one memory cap
            os.unlink(script)
        elif a["rc"] != 0 or len(a["qs"]) != len(at):
            fail(f"API run failed rc={a['rc']}", cmd=a["cmd"], out=a["out"][-3000:])
        elif a["qs"][-1] not in want:
            fail("API gives a different result than the command line",
                 a=f"{a['cmd']} -> {a['qs'][-1]}", b=f"{r['runs'][0]['cmd']} -> {want}")
        else:
            os.unlink(script)
            r["api_tested"] = True
            if nvars <= 12:
                r["api_acc"] = []
                for T, est in list(zip(at, a["qs"]))[:-1]:
                    ref = exact_brute(nvars, terms[:T], weights)
                    if ref:
                        r["api_acc"].append((abs(est - ref) <= eps * ref * (1 + 1e-3), float(est / ref)))

    if not r["fails"] and not r["oom"] and not r["timeouts"]:
        ref, kind = None, None
        if nvars <= 12:
            ref, kind = exact_brute(nvars, terms, weights), "brute"
            if opts.ganak and rng.random() < 0.3:
                g, gk = exact_ganak(opts.ganak, path, nvars, terms, weights, opts.ref_timeout)
                if g is not None and g != ref:
                    fail(f"REFERENCE mismatch brute={ref} ganak={g}")
        elif opts.ganak and nvars <= 3000:
            ref, kind = exact_ganak(opts.ganak, path, nvars, terms, weights, opts.ref_timeout)
        if ref is None and not weights and opts.dnfklm and not gz and rng.random() < 0.3 and \
                all(len(t) == len(set(t)) and not any(-x in t for x in t) for t in terms) and \
                all(len(t) > 0 for t in terms) and terms:
            ref, kind = approx_dnfklm(opts.dnfklm, path, nvars, opts.ref_timeout)
        r["ref_kind"] = kind
        r["ref"] = ref
        if ref is not None:
            check_accuracy(r, fail)
    return finish(r, keep)


def check_accuracy(r, fail):
    ref, eps = r["ref"], r["eps"]
    exact = r["ref_kind"] in ("brute", "ganak", "trivial")
    for run_ in r["runs"]:
        est = run_["res"]
        th = run_["stats"].get("thresh", 0)
        if exact and ref == 0:
            run_["within"] = est == 0
            if est != 0:
                fail(f"exact count is 0 but pepin gave {float(est)}", cmd=run_["cmd"])
            continue
        if exact and est == 0:
            run_["within"] = False
            if th >= 64:
                fail(f"pepin gave 0, exact is {float(ref):.4e}", cmd=run_["cmd"])
            continue
        if ref == 0 or est == 0:
            continue
        ratio = float(Fraction(est) / Fraction(ref))
        run_["ratio"] = ratio
        if exact:
            run_["within"] = abs(ratio - 1) <= eps
            env = 3 * (1 + eps)
            if th >= 64 and (ratio > env or ratio < 1 / env):
                fail(f"pepin off by {ratio:.3f}x vs exact (eps={eps})", cmd=run_["cmd"],
                     exact=str(ref), est=str(est))
        else:
            env = 3 * (1 + eps) * 1.3
            if ratio > env or ratio < 1 / env:
                fail(f"pepin off by {ratio:.3f}x vs DNFKLM (eps={eps})", cmd=run_["cmd"])


def finish(r, keep):
    if r["fails"]:
        with open(r["file"] + ".txt", "w") as f:
            f.write(f"replay: ./fuzz_test.py --replay {r['seed']}\n")
            for fl in r["fails"]:
                for k, v in fl.items():
                    f.write(f"{k}: {v}\n")
                f.write("\n")
    elif not keep:
        os.unlink(r["file"])
    for run_ in r["runs"]:
        run_["res"] = None if run_["res"] is None else str(run_["res"])
    r["ref"] = None if r["ref"] is None else str(r["ref"])
    r["elapsed"] = time.time() - r.pop("t_start")
    return r


def worker(args):
    opts, seed = args
    signal.signal(signal.SIGINT, signal.SIG_IGN)
    try:
        return test_one(opts, seed)
    except Exception as e:
        import traceback
        return dict(seed=seed, fails=[dict(msg=f"fuzzer exception: {e}",
                                           tb=traceback.format_exc())], runs=[], gen="?")


# ---------------------------------------------------------------- summary

def poisson_binomial_tail(ps, k):
    """P(X >= k) for X = sum of Bernoulli(p_i)"""
    dist = [1.0]
    for p in ps:
        nd = [0.0] * (len(dist) + 1)
        for i, x in enumerate(dist):
            nd[i] += x * (1 - p)
            nd[i + 1] += x * p
        dist = nd
    return sum(dist[k:])


class Summary:
    def __init__(self):
        self.n = 0
        self.failed = []
        self.gen = Counter()
        self.tags = Counter()
        self.ref = Counter()
        self.stat_hit = defaultdict(Counter)
        self.stat_sum = defaultdict(Counter)
        self.stat_max = defaultdict(dict)
        self.stat_runs = Counter()
        self.acc = defaultdict(list)
        self.acc_regime = defaultdict(list)
        self.acc_prefix = []
        self.acc_api = []
        self.times = []

    def add(self, r):
        self.n += 1
        self.gen[r.get("gen", "?")] += 1
        if r["fails"]:
            self.failed.append(r)
        if r.get("invalid"):
            self.tags["invalid:" + r["invalid"]] += 1
        if r.get("api_invalid"):
            self.tags["api_invalid:" + r["api_invalid"]] += 1
        if r.get("prefix_acc"):
            self.acc_prefix.append((r["prefix_acc"]["within"], r["delta"], r["prefix_acc"]["ratio"]))
        for w, x in r.get("api_acc", []):
            self.acc_api.append((w, r["delta"], x))
        for t in ("weighted", "gz", "oom", "alt_diff_tested", "auto_dense", "auto_hash", "prefix_tested",
                  "api_tested"):
            if r.get(t):
                self.tags[t] += 1
        if r.get("nvars") is not None and r["nvars"] % 4:
            self.tags["nvars%4!=0"] += 1
        if r.get("ref_kind"):
            self.ref[r["ref_kind"]] += 1
        if r.get("timeouts"):
            self.tags["timeout"] += 1
        if "elapsed" in r:
            self.times.append(r["elapsed"])
        for run_ in r.get("runs", []):
            mode = "hash" if run_["repr"] == 1 else "dense"
            self.stat_runs[mode] += 1
            for k, v in run_["stats"].items():
                if not isinstance(v, int):
                    continue
                if v > 0:
                    self.stat_hit[mode][k] += 1
                self.stat_sum[mode][k] += v
                self.stat_max[mode][k] = max(self.stat_max[mode].get(k, 0), v)
            if "within" in run_:
                key = (mode, "weighted" if r["weighted"] else "unweighted")
                self.acc[key].append((run_["within"], r["delta"], run_.get("ratio")))
                regime = "level 0" if run_["stats"].get("expbit.final", 0) == 0 else "level>0"
                small = run_["stats"].get("bucket.final", 0) < run_["stats"].get("thresh", 1) / 4
                self.acc_regime[(regime, "small bucket" if small else "")].append(
                    (run_["within"], r["delta"], run_.get("ratio")))

    def accuracy_failures(self):
        bad = []
        for key, rows in list(self.acc.items()) + list(self.acc_regime.items()) + \
                [(("prefix", "brute"), self.acc_prefix), (("api mid-stream", "brute"), self.acc_api)]:
            viol = sum(1 for w, _, _ in rows if not w)
            if viol == 0:
                continue
            p = poisson_binomial_tail([d for _, d, _ in rows], viol)
            if p < 1e-6:
                bad.append((key, viol, len(rows), p))
        return bad

    def print(self, elapsed, jobs):
        print("\n" + "=" * 78)
        print(f"Tests: {self.n}   failed: {len(self.failed)}   time: {elapsed:.0f}s   -j {jobs}")
        print("Generators: " + ", ".join(f"{k}={v}" for k, v in self.gen.most_common()))
        print("Tags:       " + ", ".join(f"{k}={v}" for k, v in sorted(self.tags.items())))
        print("References: " + ", ".join(f"{k}={v}" for k, v in self.ref.most_common()))
        if self.times:
            ts = sorted(self.times)
            print(f"Per-test time: median {ts[len(ts) // 2]:.2f}s  p95 {ts[int(len(ts) * 0.95)]:.2f}s"
                  f"  max {ts[-1]:.2f}s")
        print("\nAccuracy vs exact count (within = |est/exact - 1| <= eps):")
        print(f"  {'mode':<22} {'runs':>6} {'outside eps':>12} {'expected<=':>11} "
              f"{'p-value':>9} {'median|log2|':>13}")
        tab = [(k, self.acc[k]) for k in sorted(self.acc)] + \
            [(k, self.acc_regime[k]) for k in sorted(self.acc_regime)] + \
            [(("prefix", "brute"), self.acc_prefix), (("api mid-stream", "brute"), self.acc_api)]
        for key, rows in tab:
            viol = sum(1 for w, _, _ in rows if not w)
            exp = sum(d for _, d, _ in rows)
            p = poisson_binomial_tail([d for _, d, _ in rows], viol) if viol else 1.0
            lr = sorted(abs(math.log2(x)) for _, _, x in rows if x)
            med = lr[len(lr) // 2] if lr else float("nan")
            print(f"  {(key[0] + ' ' + key[1]).strip():<22} {len(rows):>6} {viol:>12} {exp:>11.1f} "
                  f"{p:>9.2g} {med:>13.4f}")
        print("\nInternal stats coverage (runs where stat > 0 / total, max):")
        keys = sorted(set(self.stat_hit["dense"]) | set(self.stat_hit["hash"]) |
                      set(self.stat_sum["dense"]) | set(self.stat_sum["hash"]))
        print(f"  {'stat':<24} {'dense':>16} {'hash':>16} {'max':>12}")
        for k in keys:
            cells = []
            for mode in ("dense", "hash"):
                tot = self.stat_runs[mode] or 1
                h = self.stat_hit[mode][k]
                cells.append(f"{h}/{tot} {100.0 * h / tot:5.1f}%")
            mx = max(self.stat_max["dense"].get(k, 0), self.stat_max["hash"].get(k, 0))
            flag = "   <-- NEVER HIT" if all(self.stat_hit[m][k] == 0 for m in ("dense", "hash")) \
                else ""
            print(f"  {k:<24} {cells[0]:>16} {cells[1]:>16} {mx:>12}{flag}")
        if self.failed:
            print("\nFAILURES:")
            for r in self.failed[:30]:
                print(f"  seed {r['seed']} ({r.get('gen')}): {r['fails'][0]['msg']}")
                print(f"     file: {r.get('file')}  replay: ./fuzz_test.py --replay {r['seed']}")


# ---------------------------------------------------------------- main

def find_ganak(opt):
    if opt == "none":
        return None
    for c in ([opt] if opt else []) + [os.path.join(REPO, "..", "ganak", "build", "ganak"),
                                       shutil.which("ganak") or ""]:
        if c and os.path.isfile(c) and os.access(c, os.X_OK):
            return os.path.abspath(c)
    return None


def main():
    ap = argparse.ArgumentParser(description="Fuzz pepin against exact/approx references")
    ap.add_argument("-j", "--jobs", type=int, default=physical_cores())
    ap.add_argument("--time", type=float, default=30,
                    help="Stop launching tests after this many seconds, 0 = forever")
    ap.add_argument("--only", "--num", dest="num", type=int, default=0,
                    help="Run only this many tests instead of --time")
    ap.add_argument("--seed", type=int, default=None, help="First seed (default: random)")
    ap.add_argument("--replay", type=int, default=None, help="Re-run one seed, keep its file, print details")
    ap.add_argument("--pepin", default="./pepin")
    ap.add_argument("--dnfklm", default="./DNFKLM")
    ap.add_argument("--api", default="./pepin-api-fuzz", help="Library call replayer, 'none' to disable")
    ap.add_argument("--ganak", default="", help="Path to ganak, 'none' to disable")
    ap.add_argument("--timeout", type=float, default=5, help="Per pepin run timeout")
    ap.add_argument("--ref-timeout", type=float, default=3, help="Per ganak/DNFKLM run timeout")
    ap.add_argument("--summary-every", type=int, default=2000, help="Print full summary every N tests")
    ap.add_argument("--mem", type=int, default=MEM_LIMIT_MB, help="Per-process memory cap, MB")
    ap.add_argument("--json", default=None, help="Dump all results here")
    opts = ap.parse_args()
    os.environ["FUZZ_MEM_MB"] = str(opts.mem)
    with open(opts.pepin, "rb") as f:
        sanitized = b"__asan_" in f.read()
    if sanitized:
        os.environ["ASAN_OPTIONS"] = f"hard_rss_limit_mb={opts.mem}"
        os.environ["UBSAN_OPTIONS"] = "halt_on_error=1:print_stacktrace=1"
    opts.pepin = os.path.abspath(opts.pepin)
    opts.dnfklm = os.path.abspath(opts.dnfklm) if os.path.exists(opts.dnfklm) else None
    opts.ganak = find_ganak(opts.ganak)
    os.makedirs(OUT_DIR, exist_ok=True)
    print(f"pepin: {opts.pepin}\nganak: {opts.ganak}\nDNFKLM: {opts.dnfklm}")

    if opts.replay is not None:
        r = test_one(opts, opts.replay, keep=True)
        print(json.dumps({k: v for k, v in r.items() if k != "runs"}, indent=1, default=str))
        for run_ in r["runs"]:
            print(run_["cmd"], "->", run_["res"], "ratio:", run_.get("ratio"))
        for f in r["fails"]:
            print("FAIL:", f)
        sys.exit(1 if r["fails"] else 0)

    seed = opts.seed if opts.seed is not None else random.randint(1, 10**9)
    print(f"Start seed: {seed}  jobs: {opts.jobs}  memcap: {opts.mem}MB"
          + ("  (sanitized build)" if sanitized else ""))
    summ = Summary()
    results = []
    t0 = time.time()
    launched = 0
    with ProcessPoolExecutor(max_workers=opts.jobs) as ex:
        pending = set()

        def more():
            if opts.num:
                return launched < opts.num
            return opts.time == 0 or time.time() - t0 < opts.time

        try:
            while True:
                while more() and len(pending) < opts.jobs * 2:
                    pending.add(ex.submit(worker, (opts, seed + launched)))
                    launched += 1
                if not pending:
                    break
                done, pending = wait(pending, return_when=FIRST_COMPLETED)
                for d in done:
                    r = d.result()
                    summ.add(r)
                    if opts.json:
                        results.append(r)
                    if r["fails"]:
                        print(f"FAIL seed {r['seed']}: {r['fails'][0]['msg']}  "
                              f"(./fuzz_test.py --replay {r['seed']})", flush=True)
                    if summ.n % 200 == 0:
                        print(f"... {summ.n} tests, {len(summ.failed)} failed, "
                              f"{time.time() - t0:.0f}s", flush=True)
                    if summ.n % opts.summary_every == 0:
                        summ.print(time.time() - t0, opts.jobs)
        except KeyboardInterrupt:
            print("Interrupted, waiting for running tests...")
            for p in pending:
                p.cancel()
    summ.print(time.time() - t0, opts.jobs)
    if opts.json:
        with open(opts.json, "w") as f:
            json.dump(results, f, default=str)
    acc_bad = summ.accuracy_failures()
    for key, viol, n, p in acc_bad:
        print(f"ACCURACY FAILURE: {key}: {viol}/{n} outside eps, p={p:.2g} under delta")
    ok = not summ.failed and not acc_bad
    print("ALL OK" if ok else "FAILED")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
