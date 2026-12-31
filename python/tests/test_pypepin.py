import gc
import os
import random
import sys
import threading
from fractions import Fraction

import pytest

import pypepin
from pypepin import Counter

sys.path.insert(0, os.path.dirname(__file__))
from exact import prob  # noqa: E402

EPS, DELTA = 0.3, 0.0001
REPRS = ["auto", "dense", "hash"]


def close(got, exact, eps=EPS):
    return abs(got - exact) <= eps * exact


def random_dnf(rng, nvars, ncubes, maxw):
    return [[rng.choice([-1, 1]) * v for v in rng.sample(range(1, nvars + 1), rng.randint(1, maxw))]
            for _ in range(ncubes)]


def test_readme_example():
    c = Counter(20, epsilon=0.1, delta=0.05)
    c.set_weight(1, Fraction(2, 3))
    c.add_cube([1, 2, 3])
    assert close(c.estimate(), Fraction(1, 6), 0.1)
    c.add_cube([1, -5])
    assert close(c.estimate(), Fraction(5, 12), 0.1)


def test_types_and_properties():
    c = Counter(7, epsilon=0.2, delta=0.1, seed=5)
    assert (c.nvars, c.num_cubes, c.epsilon, c.delta, c.seed) == (7, 0, 0.2, 0.1, 5)
    c.add_cubes([[1], [2, -3]])
    assert c.num_cubes == 2
    assert isinstance(c.estimate(), Fraction)
    assert c.count() == c.estimate() * 2**7
    assert isinstance(pypepin.__version__, str) and pypepin.__version__.count(".") == 2


@pytest.mark.parametrize("repr_", REPRS)
@pytest.mark.parametrize("weighted", [False, True])
def test_random_against_exact(repr_, weighted):
    rng = random.Random(hash((repr_, weighted)) & 0xffff)
    for t in range(15):
        nvars = rng.randint(1, 14)
        cubes = random_dnf(rng, nvars, rng.randint(1, 20), nvars)
        weights = {}
        if weighted:
            for v in rng.sample(range(1, nvars + 1), rng.randint(1, nvars)):
                d = rng.randint(1, 12)
                weights[v] = Fraction(rng.randint(0, d), d)
        c = Counter(nvars, epsilon=EPS, delta=DELTA, seed=t + 1, representation=repr_)
        for v, w in weights.items():
            c.set_weight(v, w)
        c.add_cubes(cubes)
        exact = prob(cubes, weights)
        assert close(c.estimate(), exact), (t, cubes, weights)


@pytest.mark.parametrize("repr_", REPRS)
def test_every_prefix(repr_):
    rng = random.Random(3)
    cubes = random_dnf(rng, 24, 40, 6)
    c = Counter(24, epsilon=EPS, delta=DELTA, representation=repr_)
    for i, cube in enumerate(cubes):
        c.add_cube(cube)
        assert close(c.estimate(), prob(cubes[:i + 1])), i


def test_count_is_number_of_solutions():
    c = Counter(20, epsilon=0.1, delta=0.01)
    c.add_cubes([[1, 2, 3], [1, -5]])
    assert close(c.count(), 327680, 0.1)


def test_same_seed_same_result_different_seed_differs():
    def run(seed, repr_):
        c = Counter(30, epsilon=0.2, delta=0.1, seed=seed, representation=repr_)
        c.add_cubes(random_dnf(random.Random(1), 30, 50, 5))
        return c.estimate()
    for r in REPRS:
        assert run(4, r) == run(4, r)
    assert len({run(s, "dense") for s in range(1, 8)}) > 1


def test_weight_forms_agree():
    def run(w):
        c = Counter(10, epsilon=0.2, delta=0.1)
        c.set_weight(2, w)
        c.add_cubes([[1, 2], [2, -3, 4]])
        return c.estimate()
    want = run(Fraction(3, 10))
    assert run("3/10") == want
    assert run("0.3") == want
    assert run(0.3) == want
    assert run((3, 10)) == want


def test_negative_literal_weight():
    def run(lit, w):
        c = Counter(10, epsilon=0.2, delta=0.1)
        c.set_weight(lit, w)
        c.add_cubes([[1, 2], [2, -3, 4]])
        return c.estimate()
    assert run(-2, Fraction(1, 3)) == run(2, Fraction(2, 3))


def test_unreduced_tuple_weight():
    c = Counter(4, epsilon=0.3, delta=0.01)
    c.set_weight(1, (2, 4))
    c.add_cube([1, 2])
    assert close(c.estimate(), Fraction(1, 4))


def test_extreme_weights():
    c = Counter(5, epsilon=0.3, delta=0.01)
    c.set_weight(1, 0)
    c.set_weight(2, 1)
    c.add_cubes([[1, 3], [1, -4]])
    assert c.estimate() == 0
    c.add_cube([2, 3])
    assert close(c.estimate(), Fraction(1, 2))


def test_edge_inputs():
    assert Counter(5).estimate() == 0
    c = Counter(5, epsilon=0.3, delta=0.01)
    c.add_cube([1, -1])
    assert c.estimate() == 0
    c.add_cube([])
    assert close(c.estimate(), Fraction(1))
    c = Counter(0, epsilon=0.3, delta=0.01)
    c.add_cube([])
    assert close(c.estimate(), Fraction(1))
    c = Counter(1, epsilon=0.3, delta=0.01)
    c.add_cube((1,))
    assert close(c.estimate(), Fraction(1, 2))
    c = Counter(5, epsilon=0.3, delta=0.01)
    c.add_cube(x for x in [1, 1, 2])
    assert close(c.estimate(), Fraction(1, 4))


@pytest.mark.parametrize("eps", [0.01, 0.05, 0.9, 1.0, 5.0])
def test_epsilon_range(eps):
    c = Counter(12, epsilon=eps, delta=0.01)
    cubes = random_dnf(random.Random(7), 12, 10, 4)
    c.add_cubes(cubes)
    assert close(c.estimate(), prob(cubes), min(eps, 1.0))


def test_tiny_delta_and_many_vars():
    c = Counter(1_000_000, epsilon=0.3, delta=1e-9)
    c.add_cubes([[1, 999_999], [-1, 1_000_000], [5]])
    assert close(c.estimate(), prob([[1, 999_999], [-1, 1_000_000], [5]]))


@pytest.mark.parametrize("kwargs, err", [
    (dict(nvars=-1), ValueError), (dict(nvars=1 << 28), ValueError),
    (dict(nvars=5, epsilon=0), ValueError), (dict(nvars=5, epsilon=-1), ValueError),
    (dict(nvars=5, epsilon=float("inf")), ValueError), (dict(nvars=5, epsilon=float("nan")), ValueError),
    (dict(nvars=5, delta=0), ValueError), (dict(nvars=5, delta=1), ValueError),
    (dict(nvars=5, delta=float("nan")), ValueError),
    (dict(nvars=5, representation="sparse"), ValueError), (dict(nvars=5, seed=1 << 32), ValueError),
    (dict(nvars=5, verbosity=-1), ValueError), (dict(nvars="5"), TypeError), (dict(), TypeError),
])
def test_bad_constructor(kwargs, err):
    with pytest.raises(err):
        Counter(**kwargs)


@pytest.mark.parametrize("cube, err", [
    ([0], ValueError), ([6], ValueError), ([-6], ValueError), ([1 << 70], ValueError),
    (["1"], TypeError), ([1.5], TypeError), (5, TypeError), (None, TypeError),
])
def test_bad_cube(cube, err):
    c = Counter(5)
    with pytest.raises(err):
        c.add_cube(cube)
    assert c.num_cubes == 0


def test_bad_cube_in_add_cubes_keeps_earlier_cubes():
    c = Counter(5)
    with pytest.raises(ValueError):
        c.add_cubes([[1], [2], [9]])
    assert c.num_cubes == 2


@pytest.mark.parametrize("lit, w, err", [
    (0, Fraction(1, 2), ValueError), (6, Fraction(1, 2), ValueError),
    (1, Fraction(3, 2), ValueError), (1, Fraction(-1, 2), ValueError), (1, 2, ValueError),
    (1, -0.1, ValueError), (1, 1.5, ValueError), (1, float("nan"), ValueError),
    (1, "abc", ValueError), (1, "3/2", ValueError), (1, Fraction(1, 1 << 33), ValueError),
    (1, (1, 0), ValueError), (1, (3, 2), ValueError), (1, (1, 2, 3), TypeError),
    (1, None, TypeError), (1, [1, 2], TypeError),
])
def test_bad_weight(lit, w, err):
    c = Counter(5)
    with pytest.raises(err):
        c.set_weight(lit, w)


def test_weight_rules():
    c = Counter(5)
    c.set_weight(1, Fraction(1, 3))
    with pytest.raises(ValueError):
        c.set_weight(1, Fraction(1, 3))
    with pytest.raises(ValueError):
        c.set_weight(-1, Fraction(1, 3))
    c.add_cube([1])
    with pytest.raises(RuntimeError):
        c.set_weight(2, Fraction(1, 3))


def test_uninitialized():
    c = Counter.__new__(Counter)
    for f in (c.estimate, c.count, lambda: c.add_cube([1]), lambda: c.set_weight(1, 0)):
        with pytest.raises(RuntimeError):
            f()
    c = Counter(3)
    with pytest.raises(RuntimeError):
        c.__init__(3)


def test_threads_give_the_same_results():
    cubes = random_dnf(random.Random(9), 40, 200, 6)

    def run(seed):
        c = Counter(40, epsilon=0.2, delta=0.1, seed=seed)
        c.add_cubes(cubes)
        return c.estimate()
    want = [run(s) for s in range(8)]
    got = [None] * 8

    def work(i):
        got[i] = run(i)
    ts = [threading.Thread(target=work, args=(i,)) for i in range(8)]
    for t in ts:
        t.start()
    for t in ts:
        t.join()
    assert got == want


def test_many_counters():
    for i in range(2000):
        c = Counter(100, seed=i + 1)
        c.add_cube([1, 2])
        del c
    gc.collect()
