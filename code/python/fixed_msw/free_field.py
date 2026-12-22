"""Independent rank-one check by the spin-lattice and oscillator traces.

Optional. Requires python-flint. The fixed-charge tables use the standard
library only. This module does not import the modular or geometric solver.
All theta exponents are integral in the units specified below.
"""

import argparse
import csv
from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import isqrt
from pathlib import Path

from flint import fmpz_poly as Poly


def divide(a, b):
    q, r = divmod(a, b)
    if r:
        raise ArithmeticError((a, b))
    return q


def divide_poly(f, b):
    g = f // b
    if g * b != f:
        raise ArithmeticError(f"Inexact trace division by {b}")
    return g


def factor_product(length, factors):
    out = Poly([1])
    for f in factors:
        out = out.mul_low(f, length)
    return out


@lru_cache(60)
def euler(exponent, n):
    """Prod (1-q^m)^exponent with no leading monomial."""
    p = [0] * (n + 1)
    p[0] = 1
    for j in range(1, isqrt(2 * n) + 2):
        for u in (-j, j):
            i = u * (3 * u - 1) // 2
            if i <= n:
                p[i] = (-1) ** j
    f = Poly(p)
    if exponent < 0:
        g = Poly([1])
        a = 1
        while a < n + 1:
            a = min(2 * a, n + 1)
            g = g.mul_low(2 - f.mul_low(g, a), a)
        if f.mul_low(g, n + 1) != Poly([1]):
            raise ArithmeticError("Euler product inversion")
        f = g
    return f.pow_trunc(abs(exponent), n + 1)


def phase_product(f, g, m, limit):
    """Multiply polynomials with phases in a cyclic group of order m."""
    out = defaultdict(Poly)
    for i, x in f.items():
        for j, y in g.items():
            out[(i + j) % m] += x.mul_low(y, limit + 1)
    if m == 24:
        # Work in Z[z]/(z^8-z^4+1). One index collects each reduced power.
        for i in range(23, 7, -1):
            if i in out:
                x = out.pop(i)
                out[i - 4] += x
                out[i - 8] -= x
    return {i: x for i, x in out.items() if x}


def coefficient_table(n, states):
    table = defaultdict(lambda: [0] * (n + 1))
    for mass, phase, weight in states:
        if 0 <= mass <= n:
            table[phase][mass] += weight
    return {i: Poly(x) for i, x in table.items() if any(x)}


TRACES = (
    ("5", "4", 1),
    ("5", "3", -1),
    ("11111", "11111", 1),
    ("11111", "12222", -1),
    ("122", "013", 1),
    ("122", "012", -1),
    ("113", "011", 1),
    ("113", "111", -1),
    ("5", "8", 1),
)


def charges(m, b, first):
    a = (1, -1, 2, -2)
    pair = [a, (1, -1, 2, 2)]
    slots = ([a] if first else []) + pair * (m - int(first))
    if b > len(slots):
        raise ValueError("Too many active quartets")
    return tuple(sorted(sum(slots[:b], ()) + (0,) * (8 * m - 4 * b)))


@lru_cache(80)
def quintic_block(v, space, n):
    """D_{8m}^+ block. Temporal q units are 1/8, spatial q^(1/5) units 1/40."""
    unit = 40 if space else 8
    half = unit // 2
    total = Poly()
    for spin, sgn in product((0, 1), (1, -1)):
        # u=2m+spin, and membership requires an even sum of the m's.
        # A minus insertion projects onto it on averaging with the plus.
        if spin and sgn < 0 and 0 in v:
            continue  # m and -m-1 cancel
        out = {0: Poly([1])}
        monomial = 0
        for w in v:

            def mass(j, w=w, spin=spin, space=space):
                u = 2 * j + spin
                return (5 * u + 2 * w) ** 2 if space else u * u

            rem = mass(0) % half
            monomial += rem
            bound = isqrt(n * unit) + 2 * abs(w) + 2
            f = coefficient_table(
                2 * n,
                (
                    (divide(mass(j) - rem, half), 0 if space else j * w % 5, sgn if j % 2 else 1)
                    for j in range(-bound, bound + 1)
                ),
            )
            out = phase_product(out, f, 5, 2 * n)
        angle = 0 if space else divide(spin * sum(v), 2)
        z = [out.get((i - angle) % 5, Poly()) for i in range(5)]
        if not z[1] == z[2] == z[3] == z[4]:
            raise ArithmeticError("Nonrational quintic trace")
        total += (z[0] - z[1]).left_shift(divide(monomial, half))
    total = divide_poly(total.truncate(2 * n + 1), 2)
    a = total.coeffs()
    if any(a[1::2]):
        raise ArithmeticError("Unexpected half-grade")
    return Poly(a[::2])


def quintic(n):
    """Nine signed traces. A weight shift is taken only after multiplying oscillators."""
    b = 5 * (n + 1)
    time = Poly()
    space = Poly()
    for parts, active, sign in TRACES:
        weights = [charges(int(m), int(a), i == 0) for i, (m, a) in enumerate(zip(parts, active))]
        time += sign * factor_product(n + 1, (quintic_block(v, False, n) for v in weights))
        space += sign * factor_product(b + 1, (quintic_block(v, True, b) for v in weights))
    time = factor_product(n + 1, (time, euler(-40, n), euler(-3, n // 5).inflate(5)))
    space = factor_product(b + 1, (space, euler(-40, n + 1).inflate(5), euler(-3, b)))
    return [
        [
            (5 * int(time[j]) if d == 0 else 0)
            + (125 * int(space[5 * j + s]) if 5 * j + s >= 0 else 0)
            for j in range(n + 1)
        ]
        for d, s in enumerate((-3, 0, -1))
    ]


# The doubled shift vectors. The two octic branches differ by 3 DEL.
# All norm calculations use the doubled convention.
L1 = ((0,) * 7 + (2,) * 3 + (4, -8), (1,) * 6 + (3,) * 4 + (5, -7), (0,) * 6 + (6, 6))
LAM = (
    (0,) * 3 + (2,) * 2 + (6,) * 3,
    (0,) * 6 + (2,) * 5 + (-10,),
    (1,) * 5 + (3,) * 4 + (5, 5, -7),
)
DEL = (
    (0,) * 5 + (-2,) * 3,
    (0,) * 3 + (2,) * 3 + (0,) * 3 + (-2, -2, 2),
    (1,) * 3 + (-1,) * 4 + (1,) * 2 + (-1, -1, 1),
)
LAM_ALT = tuple(tuple(x + 3 * y for x, y in zip(v, w)) for v, w in zip(LAM, DEL))


def glue(t):
    gens = ((1, 2, 0), (2, 1, 0), (0, 0, 2)) if t == L1 else ((0, 2, 2), (1, 0, 2), (2, 1, 1))
    for i, j, k in product(range(2), repeat=3):
        yield tuple((i * x) ^ (j * y) ^ (k * z) for x, y, z in zip(*gens))


def raw_block(v, spin, a, b, measurement, step, bound, sgn):
    """D block before projection. Costs are multiples of 1/288."""
    limit = bound // step
    l = 1 + len(measurement)
    pieces = [(v[:l], (0,) + measurement)] + [((x,), (0,)) for x in sorted(v[l:])]
    table = {0: Poly([1])}
    total = 0
    for weights, gaps in pieces:

        def states(weights=weights, gaps=gaps, spin=spin, a=a, b=b, sgn=sgn, bound=bound):
            radius = (isqrt(bound) + abs(a * weights[0]) + 6) // 12 + 1
            for j in range(-radius, radius + 1):
                z = [2 * (j - x) + spin for x in gaps]
                mass = sum((6 * y + a * x) ** 2 for x, y in zip(weights, z))
                if mass <= bound:
                    phase = b * sum(x * y for x, y in zip(weights, z)) % 24
                    yield mass, phase, (sgn if sum(y // 2 for y in z) % 2 else 1)

        rem = sum((6 * (spin - 2 * y) + a * x) ** 2 for x, y in zip(weights, gaps)) % step
        total += rem
        f = coefficient_table(
            limit, ((divide(mass - rem, step), phase, sign) for mass, phase, sign in states())
        )
        table = phase_product(table, f, 24, limit)
    return total, table


@lru_cache(32)
def spin_block(v, spin, a, b, measurement, step, bound):
    shift, plus = raw_block(v, spin, a, b, measurement, step, bound, 1)
    _, minus = raw_block(v, spin, a, b, measurement, step, bound, -1)
    parity = []
    for sgn in (1, -1):
        f = {}
        for k in plus.keys() | minus.keys():
            g = divide_poly(plus.get(k, Poly()) + sgn * minus.get(k, Poly()), 2)
            if g:
                f[k] = g
        parity.append(f)
    return shift, parity


def theta(t, a, b, measurement, step, bound):
    mark = 1 if t == L1 else 0
    limit = bound // step
    for word in glue(t):
        poly = {0: Poly([1])}
        shift = 0
        for i, (v, c) in enumerate(zip(t, word)):
            m = measurement if i == mark else ()
            rem, f = spin_block(v, c // 2, a, b, m, step, bound)
            poly = phase_product(poly, f[c % 2], 24, limit)
            shift += rem
            if not poly:
                break
        if poly and shift <= bound:
            yield shift, poly


# Each row is (a,b,phase offset,norm offset,coefficient,common step,
# remaining powers (spacing,exponent) besides the universal E(q)^12).
# E(x) denotes the Euler product. Spacings are in units of the common step.
OSCILLATORS = (
    (0, 3, 0, 0, 64, 288, ((1, 12), (2, -12))),  # U^3
    (3, 0, 0, 216, -8192, 144, ((1, -12), (2, 12))),  # 2T^3
    (3, 0, 0, 72, 1536, 144, ((1, -4), (2, 12), (4, -8))),  # -6TU^2
    (0, 3, 0, 144, -6144, 144, ((1, -8), (2, 12), (4, -4))),  # -6T^2U
    (3, 3, 0, 216, 24576, 144, ((1, -4), (4, 4))),  # -6fT^2T_-
    (0, 1, 0, 0, 32, 288, ((3, 4), (6, -4))),
    (1, 0, 0, 152, -768, 48, ((1, -4), (2, 4))),
    (2, 3, 0, 128, 96, 96, ((1, 4), (2, -4))),
    (3, 2, 16, 216, -256, 144, ((3, -4), (6, 4))),
)


def project_trace(t, weight, n, index):
    a, b, angle, offset, coeff, unit, powers = OSCILLATORS[index]
    norm = divide(sum(x * x for row in t for x in row), 4)
    if (norm - 22) % 12:
        raise ArithmeticError("Holonomy level")
    if index == 4 and divide(norm + 2, 4) % 2:
        coeff = -coeff
    if n * 288 < offset:
        return Poly()
    step = (144, 24, 48, 72)[a]
    stride = divide(unit, step)
    limit = divide(n * 288, unit)
    theta_unit = defaultdict(Poly)
    weights = [weight]
    if index >= 5 and len(weight) == 2 and any(weight):
        weights.append(tuple(-x for x in weight))
    for measurement in weights:
        for shift, f in theta(t, a, b, measurement, step, n * 288 - offset):
            j, rem = divmod(shift + offset, step)
            if rem:
                continue
            for z, g in f.items():
                sl = (-j) % stride
                h = Poly(g.coeffs()[sl::stride]).left_shift((j + sl) // stride)
                theta_unit[z] += h.truncate(limit + 1)
    reduced = phase_product(theta_unit, {angle: Poly([1])}, 24, limit)
    spacing = divide(288, unit)
    kernel = factor_product(
        limit + 1, (euler(exp, limit // l).inflate(l) for l, exp in ((spacing, 12),) + powers)
    )
    total = Poly()
    for z, f in reduced.items():
        proj = Poly(f.mul_low(kernel, limit + 1).coeffs()[::spacing])
        if proj:
            if z:
                raise ArithmeticError(("Non-real character", weight, index, z))
            total += divide_poly(proj * coeff, len(weights))
    return total


def projected(k, n):
    if k not in (2, 3):
        raise ValueError("Only X6 and X8 have permutation projections")
    out = []
    for d in (0, 1):
        weight = (d,) * (k - 1)
        numerator = Poly()
        for i in range(9):
            mixed = i in (2, 3, 4)
            if k == 3:
                numerator -= (1 if mixed else 2) * project_trace(L1, weight, n + d, i)
            else:
                numerator -= project_trace(LAM, weight, n + d, i)
                if not mixed:
                    numerator -= project_trace(LAM_ALT, weight, n + d, i)
        if d and numerator[0]:
            raise ArithmeticError("Negative absolute grade")
        f = divide_poly(numerator.right_shift(d), 48).mul_low(euler(k - 48, n), n + 1)
        out.append([int(f[j]) for j in range(n + 1)])
    return out


def check(data, model, n):
    k = {"X5": 5, "X6": 3, "X8": 2}[model]
    chars = quintic(n) if k == 5 else projected(k, n)
    path = data / model / f"{model}_primitive_j1000.csv"
    seen = set()
    with path.open(encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f):
            d, j = int(row["d"]), int(row["j"])
            if j > n:
                continue
            if row["X"] != model or row["r"] != "1" or (d, j) in seen or min(d, j) < 0:
                raise ValueError(("Wrong row or duplicate", model, d, j))
            if chars[d][j] != int(row["Omega"]) or chars[d][j] != int(row["bar_Omega"]):
                raise ArithmeticError(("Trace disagreement", model, d, j))
            seen.add((d, j))
    if len(seen) != len(chars) * (n + 1):
        raise ValueError("Incomplete primitive table")
    print(f"{model} matched all {len(seen):,} entries through grade {n}.", flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parents[3] / "data")
    p.add_argument("--grade", type=int, default=1000)
    p.add_argument("--model", choices=("X5", "X6", "X8"))
    args = p.parse_args()
    if not 0 <= args.grade <= 1000:
        p.error("Choose a grade from 0 to 1000")
    for model in [args.model] if args.model else ["X5", "X6", "X8"]:
        check(args.data, model, args.grade)


if __name__ == "__main__":
    main()
