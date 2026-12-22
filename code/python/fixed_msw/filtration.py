"""Chern bounds on the individual tilt factors at the one auxiliary point."""

from fractions import Fraction as Q
from functools import cache
from math import ceil, floor

from geometry import GAMMA, MODELS, P, m, start


@cache
def ceiling(k, r, d, i, pol, total, n0, a0):
    """Maximize Euler characteristic over all allowed tilt factors.

    total is the absolute centered tilt numerator divided by k.
    pol=+1 for the positive part and -1 for its quotient.
    """
    c = MODELS[k][1]
    beta = -Q(r, 2) + Q(d, k * r)
    gamma = GAMMA[k]
    q = Q(r * r, 4) - 6 * (start(k, r, d) + i) / (k * r) - 6 * gamma
    cap = Q(a0) - beta * n0
    if total < 0 or cap <= 0:
        return None
    # integral upper bound for |rank| from the classical tilt discriminant
    maxrank = ceil(2 * total / q + cap / min(1, q))
    choices = []
    for n in range(-maxrank, maxrank + 1):
        for a in range(floor(beta * n) + 1, floor(cap + beta * n) + 1):
            x = a - beta * n
            h0 = k * (beta * a + (q - beta**2) * n / 2)
            base = Q(a * k, 2)
            for z in range(ceil(pol * (h0 - base)), floor(pol * (h0 - base) + k * total) + 1):
                h = base + pol * z
                u = pol * (h - h0) / k
                if k * a * a < 2 * n * h:
                    continue
                top = k * ((q / 6 + gamma) * x + ((q - 3 * gamma) * n * pol + 2 * u) * u / (3 * x))
                chi = floor(
                    top + Q(c * a, 12) + beta * h - k * beta**2 * a / 2 + k * beta**3 * n / 6
                )
                choices.append((n, a, x, u, chi))

    @cache
    def rec(n, a, u):
        x = a - beta * n
        if x == 0:
            return 0 if n == a == u == 0 else None
        best = None
        for j, b, y, v, chi in choices:
            if y > x or v > u:
                continue
            val = rec(n - j, a - b, u - v)
            if val is not None and (best is None or best < val + chi):
                best = val + chi
        return best

    return rec(n0, a0, total)


@cache
def direct_T(k, t, beta, budget):
    """Bound the torsion of the positive part by its ordinary slope factors."""
    if not t:
        return 0 if budget == 0 else None
    best = None
    for j in range(1, t + 1):
        f0 = Q(k * j * j, 2)
        a = beta * k * j
        for z in range(ceil(a + f0 - budget), floor(a + f0) + 1):
            f = min(z % (k * j), -z % (k * j))
            h = z - f0
            chi = Q(k * j**3, 24) + Q(MODELS[k][1] * j, 12) + h * h / (2 * k * j) - start(k, j, f)
            if chi.denominator != 1:
                raise ArithmeticError()
            val = direct_T(k, t - j, beta, budget - a + h)
            if val is not None and (best is None or best < val + chi):
                best = int(val + chi)
    return best


@cache
def possible(k, r, d, i, n, a, t, s, left, right, xmin=0, ymin=0):
    """Can a numerical map reach even the requested lower bound on chi?"""
    beta = -Q(r, 2) + Q(d, k * r)
    floorchi = m(k, r) - r * d + P(k, d) - i
    ht = beta * k * t
    delta = (ht + Q(k * t * t, 2)) % 1
    if n == 1:
        line = m(k, a) if a else 0
        if a < 0:
            line = -m(k, -a)
    for w in range(floor(left - delta) + 1):
        deficit = delta + w
        p = (left - deficit) / k
        if p * k > right - ymin:
            continue
        A = ceiling(k, r, d, i, 1, p, n, t + a)
        if A is None:
            continue
        if n == 1:
            ordinary = []
            for x in range(xmin, w + 1):
                T = direct_T(k, t, beta, deficit - x)
                if T is not None:
                    ordinary.append(line + P(k, x) - a * x + T)
            if not ordinary:
                continue
            A = min(A, max(ordinary))
        # Very small rank-two source, normalized first Chern class zero.
        # The reflexive hull is trivial up to twist (see the kernel test).
        if n == 2 and a == -2 and not t and k in (2, 3) and w <= 1:
            A = min(A, -2 * m(k, 1))
        R = ceiling(k, r, d, i, -1, p, -n, r - t - a)
        if R is None:
            continue
        if n == 1 and s == r and p * k == right:
            # No curve cokernel. A finite cokernel would split off the
            # shifted line kernel, giving a subobject of infinite slope.
            twist = s - a - t
            chi = m(k, twist) if twist > 0 else (-m(k, -twist) if twist < 0 else 0)
            R = min(R, chi)
        if A + R >= floorchi:
            return True
    return False
