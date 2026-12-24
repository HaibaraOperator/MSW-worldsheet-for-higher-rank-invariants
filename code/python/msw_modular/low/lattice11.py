"""Auxiliary unary and A-lattice factors and two-charge anomaly (k=2,3,5).

All series are pairs (power, coefficients) including terms power through
power+n. No integer power of q has been stripped except as shown by power.
The real coefficient lists for thN and dtheta omit one factor i iff the
dimension is odd. In g11 and g21 all such factors are restored.
"""

from fractions import Fraction as Q
from functools import cache
from math import ceil, factorial, isqrt, prod

from primitive import eisenstein, eta, mul

ALTERNATE = False


def pm(m):
    return 1 - 2 * (m % 2)


@cache
def thN(d, nu, n):
    """(5.44) at z=0, real coefficients of i^(-(d mod 2)) times vartheta."""
    u = (2 * nu + d) % (2 * d)
    if u > d:
        u -= 2 * d
    v = [Q(0)] * (n + 1)
    bound = isqrt(u * u + 8 * d * n)
    for j in range((-bound - u) // (2 * d), (bound - u) // (2 * d) + 1):
        t = u + 2 * d * j
        if abs(t) <= bound:
            v[(t * t - u * u) // (8 * d)] += pm(t // 2)
    return Q(u * u, 8 * d), v


@cache
def _block(size, bound):
    """Counts by sum of m and sum of m^2 in a block of equal t components."""
    if not size:
        return {0: {0: 1}}
    out = {}
    for total, counts in _block(size - 1, bound).items():
        for energy, count in counts.items():
            radius = isqrt(bound - energy)
            for m in range(-radius, radius + 1):
                row = out.setdefault(total + m, {})
                e = energy + m * m
                row[e] = row.get(e, 0) + count
    return out


def _moments(k, a, n):
    # x_i=ell_i-ell_{i-1}=m_i+a/k. Sum m_i=-a, grade=(sum m_i^2-a)/2.
    # t consists of blocks of 1,-1 and, for odd k only, a final -2.
    forms = [[0] * (n + 1) for _ in range(1 + k // 2)]
    bound = 2 * n + k // 2
    if ALTERNATE:
        # Equation (5.18b), with one exceptional coordinate.
        for m in range(-isqrt(2 * n + a), isqrt(2 * n + a) + 1):
            charge = a + k * m
            for energy, c in _block(k - 1, bound).get(-a - m, {}).items():
                grade = (energy + m * m - a) // 2
                if grade <= n:
                    for j, row in enumerate(forms):
                        row[grade] += c * charge ** (k - 2 * j)
        return forms
    positive = _block((k + 1) // 2, bound)
    negative = _block(k // 2 - k % 2, bound)
    end = isqrt(bound) if k % 2 else 0
    for last in range(-end, end + 1):
        for plus_sum, left in positive.items():
            minus_sum = -a - plus_sum - last
            right = negative.get(minus_sum)
            if not right:
                continue
            charge = minus_sum - plus_sum + 2 * last
            powers = [charge ** (k - 2 * j) for j in range(1 + k // 2)]
            for e, multiplicity in left.items():
                for f, count in right.items():
                    grade = (e + f + last * last - a) // 2
                    if grade <= n:
                        for w, row in zip(powers, forms):
                            row[grade] += multiplicity * count * w
    return forms


@cache
def dtheta(k, a, n):
    """(5.45), (5.70) with t from (5.18a). Return DTheta / i^(k mod 2)."""
    a %= k
    start = Q(a * (k - a), 2 * k) - Q(k, 8)
    if 2 * a > k:
        return start, [pm(k) * x for x in dtheta(k, k - a, n)[1]]
    if not a and k % 2:
        return start, [Q(0)] * (n + 1)
    t = (1,) * ((k + 1) // 2) + (-1,) * (k // 2 - k % 2) + (-2,) * (k % 2)
    if ALTERNATE:
        t = (1,) * (k - 1) + (1 - k,)
    forms = _moments(k, a, n)
    # Divide (2*pi*i)^k by (-2*pi)^k, then remove i^(k mod 2).
    phase = pm((k + 1) // 2)
    correction = Q(-sum(u * u for u in t), 24)
    out = [Q(0)] * (n + 1)
    for j in range(k // 2, -1, -1):
        if j < k // 2:
            out = mul(out, eisenstein(2, n))
        scale = phase * correction**j / (prod(t) * factorial(j) * factorial(k - 2 * j))
        out = [v + scale * w for v, w in zip(out, forms[j])]
    return start, mul(out, eta(-3 * k, n))


@cache
def _kernel(k, x, y, n):
    """(5.71) square bracket through power n, no k/2 prefactor."""
    terms = {}
    # m=2k ell and l=2k ell_tilde. Nonzero terms require same sign
    # and |l|>|m|. Write h=|l|-|m|. The exponent is h(2|m|+h)/(4k).
    for s in (-1, 1):
        for h in range((s * (y - x) - 1) % (2 * k) + 1, isqrt(4 * k * n) + 1, 2 * k):
            stop = (4 * k * n // h - h) // 2
            for m in range((s * x - 1) % (2 * k) + 1, stop + 1, 2 * k):
                p = Q(h * (2 * m + h), 4 * k)
                terms[p] = terms.get(p, Q(0)) + Q(m, k)
    if (y - x) % (2 * k) == 0:
        lam = Q((-y) % (2 * k), 2 * k) - Q(1, 2)
        for j, e in enumerate(eisenstein(2, n)):
            terms[j] = terms.get(j, Q(0)) - Q(e, 24 * k)
        terms[0] += Q(1, 12) - lam**2
    return terms


@cache
def _glue(k, r, m):
    """Group the perpendicular theta factors by relative glue label y."""
    K = k * r * (r + 1) // 2
    glued = {}
    for a in range(k * r):
        pa, fa = dtheta(k * r, a, m)
        if not any(fa):
            continue
        for b in range(k):
            pb, fb = dtheta(k, b, m)
            if not any(fb):
                continue
            product = mul(fa, fb)
            for a0 in range(r + 1):
                pc, fc = thN(k * (r + 1), k * a0 + a + b, m)
                y = (a - r * b - k * r * a0) % (2 * K)  # rho1=0, rho2=1
                offset = pa + pb + pc
                powers = glued.setdefault(y, {})
                series = powers.setdefault(offset, [Q(0)] * (m + 1))
                for j, v in enumerate(mul(product, fc)):
                    series[j] += v
    return glued


@cache
def _pair(k, r, x, n):
    """(5.71) with charges (r,1). All factors of i are restored here."""
    if k not in (2, 3, 5) or n < 0:
        raise ValueError("Expected k=2,3,5 and n>=0")
    K = k * r * (r + 1) // 2
    # Each DTheta has pole <= dimension/8. Other factors are holomorphic.
    # Extra orders accommodate the offset to the leading nonzero term.
    m = n + 4
    start = Q(-x * x, 4 * K)
    start += ceil(-Q(k * (r + 1), 8) - start)
    out = [Q(0)] * (m + 1)
    for y, offsets in _glue(k, r, m).items():
        kernel = _kernel(K, x, y, m + 1)
        for offset, series in offsets.items():
            for power, v in kernel.items():
                shift = power + offset - start
                if shift.denominator != 1 or shift < 0:
                    raise ArithmeticError((k, r, x, y, shift))
                shift = int(shift)
                for j in range(m + 1 - shift):
                    out[shift + j] += series[j] * v
    i = next((j for j, t in enumerate(out) if t), m + 1)
    if i > 4:
        raise ArithmeticError("leading term not found")
    return start + i, [Q(pm(k) * K, 2) * v for v in out[i : i + n + 1]]


def g11(k, x, n):
    """Unit charges. For allowed total mu, x=2*mu1-mu modulo 2k."""
    return _pair(k, 1, min(x % (2 * k), (-x) % (2 * k)), n)


def g21(k, x, n):
    """Charges (2,1). For allowed total mu, x=3*mu1-2*mu modulo 6k."""
    return _pair(k, 2, min(x % (6 * k), (-x) % (6 * k)), n)


def select_alternate(alternate):
    global ALTERNATE
    ALTERNATE = alternate
    for fn in (dtheta, _glue, _pair):
        fn.cache_clear()
