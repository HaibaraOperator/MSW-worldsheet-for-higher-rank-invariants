"""Remove the adjacent charge from a recursive Cauchy integral."""

from functools import cache
from math import isqrt

from flint import acb, acb_poly, arb

from check_period import I, real
from common import sectors, sgn
from jacobi import kernels, parts
from panels import correction, initial
from response import fold


@cache
def particular(k, r, n, variant=0):
    m = k * (r - 1) * r // 2
    sq = parts(m)
    if variant:
        a = min(j for j in sq if j >= 2)
        b = list(sq)
        b.remove(a)
        sq = (*b, a - 1, *([1] * (2 * a - 1)))
    den, G = kernels(m, n, sq)
    return [(real(p), acb_poly([int(y) for y in seq])) for p, seq in G], den


@cache
def hol_rows(k, r):
    s = r - 1
    D = k * s * r
    return [
        [
            (fold(r * j + d - D // 2, D), fold(j, k), fold(k * s - d - j, k * s))
            for j in range(k * s)
        ]
        for d in sectors(k, r)
    ]


def scalar(x):
    return arb(0) if x == 0 else x


def adjacent(k, r, tau, h1, x, n, cut, variant=0):
    """Completed two-charge solution at anti-variable -i. Input folded vectors."""
    D = k * r * (r - 1)
    pi = arb.pi()
    A = (1 - I * tau).sqrt()
    cells, den = particular(k, r, n, variant)
    tauq = 2 * pi * I * tau
    q = tauq.exp()
    table = [
        p(q) * (base * tauq).exp() * 2 * sgn(i) / den
        for i, (base, p) in enumerate(cells)
    ]
    if n >= 200 and r == 5 and variant == 0:
        tiny = arb(0, "1e-205")
        table = [v + acb(tiny, tiny) for v in table]
    for gamma in range(isqrt(D * cut) + 1):
        v = (pi / D).sqrt() * gamma
        e = -v * v
        G = e.exp() / A
        if gamma:
            G -= pi.sqrt() * v * (e * I * tau).exp() * (v * A).erfc()
        c = arb(D).sqrt() * sgn(gamma) / (2 * pi)
        if gamma and 2 * gamma % D == 0:
            c *= 2
        table[fold(gamma, D)] += c * G
    return [
        sum((table[i] * h1[a] * x[b] for i, a, b in row), acb(0))
        for row in hol_rows(k, r)
    ]


def evaluate(k, r, tau, order, neta, cut, sub, variant=0, levels=8, h=None):
    if h is None:
        h = initial(k, r - 1, tau, order)
    h[r - 1] = [acb(0) for _ in sectors(k, r - 1)]
    L = correction(k, r, tau, h, neta, cut, levels, sub)
    J = adjacent(k, r, tau, h[1], L[r - 1], order, cut, variant)
    L[r] = [v - x for v, x in zip(L[r], J)]
    return L
