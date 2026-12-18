"""Independent finite mode checks on S^3. Python standard library."""

from itertools import permutations, product
from functools import lru_cache
from fractions import Fraction as Q
from math import comb, factorial

AXES = range(4)


def eps(p):
    return (-1) ** sum(a > b for i, a in enumerate(p) for b in p[i + 1 :])


def plus(*terms):
    out = {}
    for w, p in terms:
        for a, b in p.items():
            out[a] = out.get(a, 0) + b * w
    return {a: b for a, b in out.items() if b}


def xmul(p, i):
    return {a[:i] + (a[i] + 1,) + a[i + 1 :]: b for a, b in p.items()}


def diff(p, i):
    return {a[:i] + (a[i] - 1,) + a[i + 1 :]: b * a[i] for a, b in p.items() if a[i]}


def times(p, q):
    out = {}
    for a, v in p.items():
        for b, w in q.items():
            c = tuple(u + t for u, t in zip(a, b))
            out[c] = out.get(c, 0) + v * w
    return {a: b for a, b in out.items() if b}


def curl(V):
    # Ambient formula, outward orientation, up to one overall sign.
    return [
        plus(
            *[
                (eps((i, j, k, ell)), xmul(diff(V[ell], k), j))
                for j, k, ell in permutations([a for a in AXES if a != i])
            ]
        )
        for i in AXES
    ]


@lru_cache(None)
def mode(freq, perm, component, chirality):
    # Real/imag parts of L^(freq-2) (L b - M a), L=x_i+i x_j,
    # M=x_k+chirality*i x_l; a,b their gradients. No Clebsch-Gordan basis.
    i, j, k, ell = perm
    V = [{} for _ in AXES]
    for h in range(freq - 1):
        p = {
            tuple((freq - 2 - h) * (u == i) + h * (u == j) for u in AXES): comb(
                freq - 2, h
            )
        }
        for row, col, sign, power in [
            (k, i, 1, 0),
            (k, j, 1, 1),
            (ell, i, chirality, 1),
            (ell, j, chirality, 2),
            (i, k, -1, 0),
            (i, ell, -chirality, 1),
            (j, k, -1, 1),
            (j, ell, -chirality, 2),
        ]:
            factor = [1, 0, -1, 0][(power + h - component) % 4]
            V[row] = plus((1, V[row]), (sign * factor, xmul(p, col)))
    assert any(V)
    assert not plus(*[(1, xmul(V[i], i)) for i in AXES])
    assert not plus(*[(1, diff(V[i], i)) for i in AXES])
    assert curl(curl(V)) == [plus((freq**2, p)) for p in V]
    return V


def invariants(U, V, W):
    # Triple volume and <nabla_U V,W>. No normal correction needed as W tangent.
    vol = plus(
        *[
            (eps(p), xmul(times(times(U[p[1]], V[p[2]]), W[p[3]]), p[0]))
            for p in permutations(AXES)
        ]
    )
    deriv = plus(
        *[
            (1, times(times(U[i], diff(V[j], i)), W[j]))
            for i, j in product(AXES, repeat=2)
        ]
    )
    return vol, deriv


@lru_cache(None)
def moment(a):
    # Uniform full sphere moments via Gaussian polar coordinates.
    if any(v % 2 for v in a):
        return Q(0)
    num = 1
    for v in a:
        for j in range(1, v, 2):
            num *= j
    n = sum(a) // 2
    return Q(num, 2**n * factorial(n + 1))


def average(p):
    return sum(v * moment(a) for a, v in p.items())


def test():
    from random import Random

    rng = Random(264)

    def sample(k):
        return mode(
            k, tuple(rng.sample(range(4), 4)), rng.randrange(2), rng.choice([-1, 1])
        )

    events = nonzero = broken = 0
    for m, n in product(range(2, 7), repeat=2):
        for trial in range(20):
            U, V, W = sample(m), sample(n), sample(m + n)
            for p in invariants(U, V, W):
                assert not average(p)
                assert all(
                    sum(a) % 2 == 0 for a in p
                )  # Hence also zero against sign(x4).
                events += 1
                nonzero += bool(p)
                broken += bool(average(xmul(xmul(p, 3), 3)))
    assert broken > 0 and nonzero > 0
    print(
        "resonant integrals",
        events,
        "nonzero integrands",
        nonzero,
        "detected anisotropic weight x4^2",
        broken,
    )
    assert any(
        average(p)
        for p in invariants(
            mode(2, (0, 1, 2, 3), 0, 1),
            mode(2, (0, 1, 2, 3), 1, 1),
            mode(2, (0, 2, 1, 3), 0, -1),
        )
    )
    print("nonresonant spatial control at 2,2,2: nonzero")


def triangulates(a, b, c):
    return abs(a - b) <= c <= a + b and (a + b + c) % 2 == 0


def spin():
    def pair(k):
        return ((k, k - 2), (k - 2, k))

    total = 0
    hits = 0
    for m, n in product(range(2, 65), repeat=2):
        for u, v, w in product(pair(m), pair(n), pair(m + n)):
            assert not all(triangulates(*triple) for triple in zip(u, v, w))
            total += 1
        for u, v, w in product(pair(m), pair(n), pair(m + n - 2)):
            hits += all(triangulates(*triple) for triple in zip(u, v, w))
    print("excluded spin triples", total, "allowed with detuning 2", hits)
    assert hits > 0


if __name__ == "__main__":
    assert __debug__
    spin()
    test()
    print("PASS")
