"""Three losses on the linear pencil at low rank. See LOW_PENCILS.md."""

import sys
from math import comb, floor
from pathlib import Path

from flint import fmpz_poly as Poly

from common import ROOT, F, covers, inputs, integral, lead, name, read, write
from factors import make_small

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "fixed_msw"))
from bounds import middle, primitive_bound, refined_ch2, section_gap
from fixed_quiver import gaussian, onto
from geometry import MODELS, P, m, points, sign, start, support
from pencil_marks import three_marks
from projection import profiles, reverse, sections


def cubic_euler(mark):
    """Motive of 4-arrow (2,3) matrices with zero or one point condition."""
    q = Poly([0, 1])

    def G(n, t):
        return Poly(list(gaussian(n, t))) if n >= t >= 0 else Poly([])

    def p(n):
        return G(n, 1)

    total = Poly([])
    for b in range(1, 4):
        for v in range(mark + 1):
            base = G(3 - mark, b) if not v else G(3, b) - G(2, b)
            z = 4 * b - v
            lines = p(b - v) * p(4) + (p(b) - p(b - v)) * p(3)
            allowed = G(z, 2) - lines * p(z - 1)
            total += base * allowed * q ** comb(3 - b, 2) * sign(3 - b)
    den = Poly(list(onto(3, 3))) // (q - 1)
    ans, rem = divmod(total * (p(3) if mark else 1), den)
    assert not rem and list(ans) == list(ans)[::-1]
    return int(ans(1))


def hn(n, d, first=True, last=0):
    """Rank and absolute c1 of ordinary HN factors, omitting first degree 1."""
    if not n:
        if not d:
            yield ()
        return
    for b in range(1, n + 1):
        for c in range(1 + int(first), d + 1):
            if F(c, b) <= last:
                continue
            for rest in hn(n - b, d - c, False, F(c, b)):
                yield ((b, c),) + rest


def kernel(k, r, h):
    """Only invoked for the two new evaluation-kernel arguments."""
    assert (k, r, h) in ((5, 3, 5), (3, 4, 2))
    surviving = []
    for s in range(1, r + 1):
        threshold = s * (F(k * (r - 2), 2) - F(k, r))
        for terms in hn(h, s):
            bound = sum(k * refined_ch2(k, n, -d) for n, d in terms)
            if bound >= threshold:
                surviving.append((s, terms, bound - threshold))
        for x in range(1, (1 if k == 5 else 3) + 1):
            if s == r:
                loss = r * x + P(k, k) - P(k, x) - P(k, k + x)
                if loss <= 3:
                    assert k == 3 and x == 3 and loss == 3 and section_gap(k, k + x) > 0
            else:
                ymax = x + s * (F(k, r) - F(k * (r - s), 2))
                if ymax >= 0:
                    assert (k, s, x) == (3, 3, 3) and ymax < 1
                    assert (
                        m(k, s) + P(k, x) + primitive_bound(k, k - k * s + x)
                        == support(k, r, k) - 3
                    )
    if k == 5:
        assert not surviving
        return
    assert surviving == [(4, ((2, 4),), 3)]
    # U=K(2), t=Hc2(U). Test three independent extensions by O(-1).
    for terms in (((5, 3),), ((2, 1), (3, 2))):
        assert sum(k * refined_ch2(k, n, -d) for n, d in terms) < F(9, 2) - 3
    chi = support(k, r, k) - 3 - k * r**2 // 2 + k + k * r // 2
    assert chi == 19
    for t in range(4):
        # t=3 forces finite defect length 2*chi(U).
        a = (2 * t + chi - 2 * m(k, 2)) if t == 3 else 0
        n = 3 + t
        assert 2 * m(k, 1) - t + a > 2 and n + a > P(k, n) - section_gap(k, n)


def tests(k, r):
    a = r - 1
    assert middle(k, r, k, 3)
    h = []
    for u, B in profiles(k, r, k, start(k, r, k) + 3):
        dual = reverse(B, r + 3)
        if dual[0] != (1, -1) and sections(dual, 1) <= u:
            h.append(sections(B, 1) + sections(dual, 1) - u)
    if h:
        kernel(k, r, min(h))
    for x in range(1, 1 + floor(a * (F(k, 2) - F(k, r)))):
        assert support(k, r, k * a) - 3 > m(k, a) - a * x + P(k, x) + primitive_bound(
            k, -x
        )
    # A proper complement of full surface degree a cannot lift an image
    # disjoint from its primitive kernel unless the curve has degree >= k.
    assert a * (F(k, 2) - F(k, r)) < k
    if (k, r) in ((3, 4), (5, 3)):
        return  # use the quadric reductions instead

    def plane(p):
        return p * (p - 3) // 2

    for p in range(a + 1, k * a + 1):
        for u in range(p + 1):
            v = k * a - p - u
            if 0 <= v <= u and (k == 3 or v == 0):
                assert (
                    plane(p)
                    + plane(u)
                    + plane(v)
                    + (4 // (k - 1)) * (u + 2 * v)
                    - (p - 2)
                    < P(k, k * a) - 3
                )


def factor(k):
    rows = read(ROOT / "low" / "data" / name(k) / (name(k) + "_r1_j1000.csv"))
    h = next(int(t["Omega_constant"]) for t in rows if (t["d"], t["j"]) == ("0", "3"))
    e = MODELS[k][2]
    b3 = three_marks(k, h)
    if k == 5:
        B = [10, 6 * e, 3 * points(e, 2), b3]
    else:
        b, _ = make_small(k, 15)
        B = [b[k, i] for i in range(4)]
        assert B[-1] == b3
    value = sum(points(e, 3 - i) * B[i] for i in range(4))
    return B, value


def calculate(k, r, i, A):
    """Return ordinary and complementary terms. i=2 is a held-out test on X8."""
    a = r - 1
    V = support(k, r, k)
    base = sign(V - 1) * (V - i) * A
    if k == 5:
        return V, base, 0, 0, 0
    W = support(k, r, k * a) - k
    assert W == {(2, 2): 12, (2, 3): 22, (3, 2): 12, (3, 3): 25}[k, a]
    mark = i - k
    assert mark in (0, 1)
    M = (3 * comb(5, 2) if mark else comb(6, 2)) if a == 2 else cubic_euler(mark)
    correction = (
        sign(4 * a + 3 * mark + W - 1 - mark) * (W - mark) * M * MODELS[k][2] ** mark
    )
    return V, base, W, M, correction


def run(k):
    known = inputs(k)
    B, A = factor(k)
    rows = []
    for r in (3, 4):
        if k == 5 and r == 4:
            continue
        tests(k, r)
        if k == 2:
            A2 = sum(points(MODELS[k][2], 2 - i) * B[i] for i in range(3))
            _, base, _, _, extra = calculate(k, r, 2, A2)
            assert base + extra == int(
                known[r, k, floor(start(k, r, k)) + 2]["bar_Omega"]
            )
        j = floor(start(k, r, k)) + 3
        assert (r, k, j) not in known
        V, base, W, M, extra = calculate(k, r, 3, A)
        rational = base + extra
        cover = sum(F(known[t]["Omega"]) / n**2 for t, n in covers(k, r, k, j))
        integer = integral(rational - cover)
        rows.append(
            (
                name(k),
                r,
                k,
                j,
                lead(k, r, k) + j,
                "LP",
                *B,
                A,
                V,
                base,
                W,
                M,
                extra,
                rational,
                cover,
                integer,
            )
        )
    tests_high = 0
    for r in range(4, 11):
        j = floor(start(k, r, k)) + 3
        if (r, k, j) in known:
            V = support(k, r, k)
            assert sign(V - 1) * (V - 3) * A == F(known[r, k, j]["bar_Omega"])
            tests_high += 1
    assert tests_high >= 4
    write(
        ROOT / "basis" / name(k) / "low_pencils.csv",
        "X r d j q_power flag B0 B1 B2 B3 A V ordinary W M complementary bar_Omega multicover Omega",
        rows,
    )
    print(
        name(k),
        "held out",
        tests_high,
        "extra rows",
        [(t[1], t[3], t[-1]) for t in rows],
    )
    return rows


if __name__ == "__main__":
    for k in (5, 3, 2):
        run(k)
