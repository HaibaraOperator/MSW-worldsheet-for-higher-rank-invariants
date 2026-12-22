"""Section tests in both orientations at the same polynomial.

Only Chern inequalities and cohomology are used. The program rejects an
unaccounted kernel signature rather than treating it as an empty moduli space.
"""

from fractions import Fraction as Q
from functools import cache
from math import floor

from bounds import primitive_bound, proper_lift, refined_ch2, section_gap
from geometry import P, m, support


@cache
def pieces(k, n, s, top=Q(1)):
    """All possible ranks and strictly decreasing negative slopes for K."""
    if not n or not s:
        return (((), 0),) if not n and not s else ()
    out = []
    for a in range(1, n + 1):
        for h in range(1, s + 1):
            slope = Q(-h, a)
            if slope >= top:
                continue
            for rest, u in pieces(k, n - a, s - h, slope):
                out.append((((a, -h),) + rest, u + k * refined_ch2(k, a, -h)))
    return tuple(out)


def line_map(d, i):
    """Can a map from an ideal of at most degree one avoid both sections?"""
    k, r = 5, 3
    # The maximal slope of the target kernel still allows no degree-one
    # surface image of this ideal.
    if -Q(k, 2) - 1 <= -Q(k * r, 2) + Q(d, r):
        return False
    # The zero intersection already extends by depth.
    x = 1
    target = support(k, r, d) - i
    for y in range(floor(x + (r - 1) * (Q(d, r) - Q(k, 2))) + 1):
        h = d - k * (r - 1) + x - y
        maximum = m(k, r - 1) + P(k, x) + P(k, y) - (r - 1) * y + primitive_bound(k, h)
        loss = maximum - target
        if loss >= 0 and (y or not proper_lift(k, k * (2 - r) - h, int(loss))):
            return False
    cost = r * x + P(k, d) - P(k, x) - P(k, d + x)
    return cost + section_gap(k, d + x) > i


def evaluation(k, r, d, i, n):
    """Test n independent sections in degree one in orientation d."""
    if (k, r) != (5, 3):
        raise ValueError((k, r))
    required = Q(k * (r - 2), 2) - Q(d, r)
    if n <= r:
        return False
    for s in range(1, r + 1):
        for parts, upper in pieces(k, n, s):
            if upper < s * required:
                continue
            a, h = parts[0]
            if h == -1:
                # Constant span or linear Plucker span. At least four
                # independent forms leave only a finite scheme.
                if a == 1 or (a == 2 and not line_map(d, i)):
                    return False
                continue
            # A rank-one last factor maps to the unit in twist -1.
            # At full image use the dual calculation for the curve
            # cokernel, whose degree is at most the indicated difference.
            if s != r or parts[-1] != (1, -1):
                return False
            loss = upper - s * required
            if loss > 1 or (loss and not line_map(k * r - d, i)):
                return False
    return True


@cache
def quintic(k, r, d, i):
    if (k, r, d, i) not in ((5, 3, 6, 2), (5, 3, 7, 1), (5, 3, 7, 2)):
        raise ValueError((k, r, d, i))
    euler = support(k, r, d) - i + d - k * r * (r - 1) // 2
    # If h^0(F(1))<5, duality gives h^0(G(2)) >= euler-4.
    return evaluation(k, r, d, i, 5) and evaluation(k, r, k * r - d, i, euler - 4)


def sextic_map(d, x, r=4):
    """Degree-x map at rank four or five. x>0 is the actual intersection."""
    k, i = 3, 2
    target = support(k, r, d) - i
    for s in range(1, r):
        upper = floor(x + s * (Q(d, r) - Q(k * (r - s), 2)))
        if upper < 0:
            continue
        if s != r - 1:
            return False
        for y in range(upper + 1):
            h = d - k * s + x - y
            loss = m(k, s) + P(k, x) + P(k, y) - s * y + primitive_bound(k, h) - target
            if loss >= 0 and (y or not proper_lift(k, k * (2 - r) - h, int(loss))):
                return False
    cost = r * x + P(k, d) - P(k, x) - P(k, d + x)
    return cost + section_gap(k, d + x) > i


def sextic_evaluation(d, n):
    """Use n sections of F(1) or G(2) at rank four."""
    k, r = 3, 4
    for s in range(1, r + 1):
        need = s * (3 - Q(d, r))
        for parts, upper in pieces(k, n, s):
            if upper < need:
                continue
            a, h = parts[0]
            if h == -1 and a >= 2:
                # Three independent linear forms on P^3 cut a finite
                # scheme on the threefold. Depth extends the resulting map.
                continue
            if s != r or parts[-1] != (1, -2):
                return False
            for x in range(1, floor(upper - need) + 1):
                if not sextic_map(k * r - d, x):
                    return False
    return True


@cache
def sextic_four():
    from geometry import start
    from projection import profiles, reverse, sections

    missing = []
    for u, A in profiles(3, 4, 4, start(3, 4, 4) + 2):
        B = reverse(A, 7)
        if B[0] != (1, -1) and sections(B, 1) <= u:
            missing.append(sections(A, 1) + sections(B, 2) - u)
    # The tested slopes in the original orientation are >= -1 and <= -5.
    if len(missing) != 5 or min(missing) < 7:
        return False
    return sextic_evaluation(4, 3) and sextic_evaluation(8, 5)


def five_ideal(d, xmax):
    """No map of this degree can avoid a section in both orientations."""
    return all(sextic_map(d, x, 5) for x in range(1, floor(xmax) + 1))


def five_kernel(d, h, t):
    """Three first-twist sections, or eleven second-twist sections.

    h denotes the number of old generators. Zero denotes the unmixed
    first-twist test. The geometric exclusions are given in CALCULATION.md.
    """
    if (d, h, t) not in ((7, 0, 1), (8, 0, 1), (7, 1, 2), (7, 2, 2), (8, 2, 2)):
        raise ValueError((d, h, t))
    n = 3 if t == 1 else 11 - 3 * h
    for s in range(h + 1, 6):
        need = Q(3 * h, 2) + s * (Q(3 * (5 - 2 * t), 2) - Q(d, 5))
        for parts, upper in pieces(3, n, s - h):
            if upper < need:
                continue
            a, u = parts[0]
            if t == 1 and u == -1 and a >= 2:
                # Linear Pluecker test with finite base on the sextic.
                continue
            if h == 1 and u == -1:
                # The old generator has support of degree at least three.
                # The first factor projects to the new summands in full
                # rank. Only a constant span is possible when a>=4.
                if a < 4:
                    return False
                degree = Q(9, 2) + 3 * refined_ch2(3, a, -1)
                if not five_ideal(d, degree):
                    return False
                continue
            if s != 5 or parts[-1] != (1, t - 4) or not five_ideal(15 - d, upper - need):
                return False
    return True


@cache
def sextic_five():
    """Either F or its surface dual twisted by one has a section."""
    from geometry import start
    from projection import profiles, reverse, sections

    for d in (7, 8):
        if not five_ideal(d, 3) or not five_kernel(d, 0, 1):
            return False
    # The two first-twist dimensions are now at most two. Use the
    # disjoint plane portions in both orientations to force the next
    # evaluation. The allowance also includes any loss in taking the hull.
    missing = small = 0
    tests = set()
    for u, A in profiles(3, 5, 7, start(3, 5, 7) + 2):
        B = reverse(A, 8)
        if B[0] == (1, -1) or sections(B, 1) > u:
            continue
        missing += 1
        l = sections(A, 1)
        v = sections(B, 2)
        if l + v - u > 4:
            continue
        small += 1
        for h in range(3):
            for g in range(3):
                left = max(0, l - h)
                right = max(0, v - g)
                if left + right > u:
                    continue
                f = sections(A, 2) - u + right
                b = sections(B, 3) - u + left
                if h == g == 2:
                    # Serre duality gives f_actual+b_actual >= 22.
                    if support(3, 5, 7) - 2 + 2 * 7 - 3 * 15 < 22:
                        return False
                    tests.update(((7, 2), (8, 2)))
                elif h in (1, 2) and f >= 11:
                    tests.add((7, h))
                elif g == 2 and b >= 11:
                    tests.add((8, g))
                else:
                    return False
    if (missing, small) != (101, 25) or tests != {(7, 1), (7, 2), (8, 2)}:
        return False
    return all(five_kernel(d, h, 2) for d, h in tests)
