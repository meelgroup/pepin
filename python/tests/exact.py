from collections import Counter as Multiset
from fractions import Fraction


def prob(cubes, weights={}):
    """Exact probability that an assignment drawn by the weights (var -> P(true)) satisfies the DNF."""
    cubes = frozenset(frozenset(c) for c in cubes if not any(-l in c for l in c))
    memo = {}

    def go(cs):
        if not cs:
            return Fraction(0)
        if frozenset() in cs:
            return Fraction(1)
        if cs not in memo:
            v = Multiset(abs(l) for c in cs for l in c).most_common(1)[0][0]
            w = Fraction(weights.get(v, Fraction(1, 2)))
            memo[cs] = sum((p * go(frozenset(c - {lit} for c in cs if -lit not in c))
                            for lit, p in ((v, w), (-v, 1 - w)) if p), Fraction(0))
        return memo[cs]
    return go(cubes)
