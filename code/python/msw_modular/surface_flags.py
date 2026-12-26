"""Curve factors from a fixed hyperplane incidence. See BOUNDARY.md."""

from functools import cache
from math import ceil, comb, floor

# isort: off
from common import F, name, read, write
from incidence import P, seed, start
from geometry import m, sign
from lift import admitted, direct_input, energy, tail
from minimal_surface import avoid, residual
from restricted import conditions, folder


def factors(k):
    src = folder(name(k))
    known, _, _ = seed(k, 128, direct_input(k, src), admitted)
    for label, value in conditions(k, src).items():
        pair = tuple(map(int, label.split("_")[1:]))
        assert known.get(pair, value) == value
        known[pair] = value
    if k == 3:
        known[6, 4] = int(read(src / "sextic_six.csv")[0]["B6_4"])
    return known


@cache
def primitive(k):
    t = read(folder(name(k)) / f"{name(k)}_r1_j1000.csv")
    return {(int(v["d"]), int(v["j"])): int(v["Omega"]) for v in t}


def threshold(k, d, x):
    return P(k, d) - P(k, x) - P(k, d - x) - x


def cap2(k, d):
    return F(d * d, 4 * k) - energy(k, 2, d)


def reverse(k, d, i, a, boundary=False, *, ideal=False, excluded=None):
    """Check the reverse extension at all possible residual degrees."""
    for x in range(a + 1):
        if threshold(k, d, x) > i or (boundary and x == k):
            continue
        for b in range(x + 1):
            e = P(k, d) - d - i - P(k, b) - b
            if e <= cap2(k, d - b) and (not boundary or b or e != cap2(k, d)):
                return False
            for y in range(max(a + 1 - b, x - b), ceil(F(d - k - b, 2))):
                if e <= P(k, y) + P(k, d - b - y) - d + b + y:
                    # A -> K -> minimum quotient has a rank-one ideal kernel.
                    # Its degree b+y must be feasible at the same polynomial.
                    if ideal and threshold(k, d, b + y) > i:
                        if excluded is not None:
                            excluded.append(
                                (
                                    name(k),
                                    d,
                                    i,
                                    a,
                                    x,
                                    b,
                                    y,
                                    b + y,
                                    threshold(k, d, b + y),
                                )
                            )
                        continue
                    return False
    return True


def test(k, d, i):
    """Find a range with a unique hyperplane and closed reverse calculation."""
    bound = ceil(F(d - k, 2)) - 1
    a = residual(k, d, i, bound)
    if a is not None:
        for z in range(a, bound + 1):
            if reverse(k, d, i, z):
                return z, "hyperplane"
    if d == 4 * k and i == 2 * k:
        top = P(k, d) - i
        assert avoid(k, d, 2, k) == top and all(
            avoid(k, d, q, k) < top for q in range(3, 11)
        )
        assert 10 * d - m(k, 10) + tail(k, d, 11, d) < top
        assert reverse(k, d, i, k, True)
        return k, "two_quadrics"
    return None, "stop"


def parts(k, d, i, a, known):
    """Signed summands after removing the free point factor."""
    for x in range(a + 1):
        f = threshold(k, d, x)
        e = d - x
        rem = min(e % k, -e % k)
        j0 = floor(start(k, 1, rem))
        L = m(k, 1) + P(k, e) - e
        assert f > 0 or x == 0
        for c in range(i - f + 1):
            b = i - f - c
            width = L - c - x
            h = primitive(k)[rem, j0 + c]
            value = sign(f + L - x - 1) * width * h * known[x, b]
            yield (x, f, c, b, width, h, known[x, b], value)


def compute(k, out=None):
    known = factors(k)
    flags = []
    summands = []
    changes = {}
    for d in range(2 * k + 1, 5 * k):
        for i in range(128):
            a, why = test(k, d, i)
            if a is None:
                break
            rows = list(parts(k, d, i, a, known))
            correction = comb(m(k, 2), 2) if why == "two_quadrics" else 0
            value = sum(t[-1] for t in rows) + correction
            prev = known.get((d, i), "")
            action = "new" if prev == "" else "check"
            if prev != "" and value != prev:
                assert (k, d, i) == (5, 17, 3)
                action = "review"
            if why == "two_quadrics":
                s = m(k, 1)
                assert sum(t[-1] for t in rows if t[0] == k) == s * comb(s, 2) * (
                    s + 2 * k
                )
            if action == "new":
                changes[d, i] = value
                known[d, i] = value
            flags.append([name(k), d, i, a, why, action, prev, correction, value])
            summands.extend([name(k), d, i, *t] for t in rows)
    if out is not None:
        write(
            out / "hyperplane_factors.csv",
            "X degree loss max_residual method status previous pencil_correction B",
            flags,
        )
        write(
            out / "hyperplane_terms.csv",
            "X degree loss residual first_loss primitive_loss residual_loss width primitive residual_B value",
            summands,
        )
    return known, changes
