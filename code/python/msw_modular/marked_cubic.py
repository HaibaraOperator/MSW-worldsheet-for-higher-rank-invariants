"""One marked size-three matrix, including the quintic's repeated-line locus.

Only direct fixed-polynomial geometric inputs. See MARKED_CUBIC.md.
"""

import sys
from functools import cache
from itertools import pairwise
from math import comb

from flint import fmpz_poly as Poly

from common import ROOT, F, charge, covers, inputs, lead, name, write

sys.path.insert(0, str(ROOT.parent / "fixed_msw"))
from fixed_quiver import gaussian, onto
from geometry import MODELS, lines, m, points, sign
from projection import profiles, reverse, sections


def flag_polynomial(s):
    """Alternating flags of subspaces violating the one-mark test."""
    q = Poly([0, 1])
    n = 3

    def G(x, j):
        return Poly(list(gaussian(x, j))) if x >= j >= 0 else Poly([])

    @cache
    def count(a, b, v):
        z = q ** ((s * n - 1) * (n - a))
        for A in range(a + 1, n + 1):
            h = A - a
            for B in range(b, A + 1):
                j = B - b
                inside = G(n - b - 1, j) if not v else Poly([])
                for t in range(v, 2):
                    if t and B == A:
                        continue
                    base = G(n - b, j) - inside if t else inside
                    if not base:
                        continue
                    if t and not v:
                        assert j
                        lifts = q ** ((s - 1) * h) - 1
                        for i in range(1, j):
                            lifts *= q ** (s * h) - q**i
                    else:
                        lifts = Poly(list(onto(s * h, j)))
                    z -= (
                        G(n - a, h)
                        * base
                        * q ** ((s * b - v) * h)
                        * lifts
                        * count(A, B, t)
                    )
        return z

    c, rem = divmod((q**n - 1) * count(0, 0, 0), Poly(list(onto(n, n))) ** 2)
    assert not rem and c.degree() == 9 * s - 18
    return c


def exclusion(s, q):
    """Independent common kernel, combined image and two-plane exclusion."""

    def L(b, n):
        u = 1
        for j in range(n):
            u *= q**b - q**j
        return u

    def mu(n, a):
        return (
            sign(a)
            * q ** comb(a, 2)
            * (1 if a in (0, n) else sum(q**j for j in range(n)))
        )

    plain = {0: F(1)}
    marked = {0: F(1)}
    for n in (1, 2, 3):
        p = t = 0
        for a in range(n + 1):
            for b in range(n + 1):
                x, y = n - a, n - b
                u = mu(n, a) * mu(n, b)
                p += u * q ** (s * x * y)
                t += u * q ** (b + s * x * y)
                if y:
                    t += u * (q**n - q**b) * q ** ((s * y - 1) * x)
        if n == 3:
            choices = (1 + q + q * q) ** 2
            bad = q**s * L(s, 2) ** 2
            p -= choices * bad
            t -= choices * (
                bad
                + (q * q - 1) * q**s * L(s, 2) * (q ** (s - 1) - 1) * (q**s - q)
                + (q**3 - q * q) * q ** (s - 1) * L(s - 1, 2) * L(s, 2)
            )
        den = L(n, n) ** 2
        plain[n] = F(p, den)
        f = F(t, den) - sum(
            q ** ((s - 2) * a * (n - a)) * plain[a] * marked[n - a]
            for a in range(1, n + 1)
        )
        assert f.denominator == 1
        marked[n] = f
    return int(marked[3])


def check_profiles():
    cases = profiles(5, 3, 0, 6)
    assert len(cases) == 9
    tests = []
    for slack, B in cases:
        if slack:
            assert slack == 1 and B == tuple((3, -3 * j) for j in range(1, 6))
        for n, p in B:
            assert p % n == 0 or n == 2
        pair = [(sections(L, 1), sections(L, 2)) for L in (B, reverse(B, 6))]
        assert all(x <= 3 and y <= 12 for x, y in pair)
        assert max(x for x, y in pair) == 3
        tests.append([slack, " ".join(f"{n}/{p}" for n, p in B), *pair[0], *pair[1]])
    for a in (1, 2):
        assert F(3 - a, 2) > F(1, 5 * a)
    write(
        ROOT / "basis" / "X5" / "cubic_profiles.csv",
        "slack rank_and_first_chern h1_bound h2_bound dual_h1_bound dual_h2_bound",
        tests,
    )


def value(k):
    s = m(k, 1)
    e = MODELS[k][2]
    V = m(k, 3)
    n = k + 1
    f = flag_polynomial(s)
    other = [exclusion(s, q) for q in range(2, f.degree() + 6)]
    assert all(f(q) == z for q, z in enumerate(other, 2))
    euler = 0
    for i in range(f.degree() + 1):
        euler += sign(i) * other[0]
        other = [y - x for x, y in pairwise(other)]
    assert not any(other) and f(1) == euler
    epsilon = sign(V - 1)
    assert epsilon == sign(9 * s - 15)
    ideal = epsilon * (V - n) * points(e, n)
    matrix = epsilon * euler * e
    pair = epsilon * (V - n - 3) * lines(k) ** 2 * (e + 4) if k == 5 else 0
    ans = ideal + matrix + pair
    assert not list(covers(k, 3, 0, n))
    assert charge(k, 3, 0, n)[2] == V - n and (V - n) % 3
    if k == 5:
        assert (3, 0, n) not in inputs(k)
        check_profiles()
        write(
            ROOT / "basis" / name(k) / "marked_cubic.csv",
            "X r d j q_power flag points ordered_pairs marked_matrix_euler marked_matrices bar_Omega multicover Omega",
            [
                [
                    name(k),
                    3,
                    0,
                    n,
                    lead(k, 3, 0) + n,
                    "MC",
                    ideal,
                    pair,
                    euler,
                    matrix,
                    ans,
                    0,
                    ans,
                ]
            ],
        )
    else:
        assert ans == int(inputs(k)[3, 0, n]["Omega"])
    print(name(k), euler, ideal, pair, matrix, ans)
    return ans


if __name__ == "__main__":
    for k in (2, 3, 5):
        value(k)
