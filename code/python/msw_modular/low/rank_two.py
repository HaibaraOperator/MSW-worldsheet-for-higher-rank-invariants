"""A separate, conditional rank-two principal-part check for X5, X6 and X8.

Use the rank-two MSW modular anomaly as a hypothesis. No curve invariants,
change of stability or rank-two reference coefficients enter. The input
records are the fixed-polynomial calculation. This module never fills or
modifies a row of that calculation. See README.md for the derivation.
"""

from fractions import Fraction as Q
from math import ceil, isqrt, lcm

from geometry import MODELS, delta, exact, limit, sign
from primitive import eta, form, mul, serre, solve


def hurwitz12(D):
    """Twelve times H(D) from reduced positive binary quadratic forms."""
    if D == 0:
        return -1
    if D < 0 or D % 4 not in (0, 3):
        return 0
    total = 0
    for a in range(1, isqrt(D // 3) + 1):
        for b in range(D % 2, a + 1, 2):
            c, r = divmod(D + b * b, 4 * a)
            if r or c < a:
                continue
            # Weight the two elliptic orbits, then account for opposite signs.
            if a == b == c:
                total += 4
            elif a == c and not b:
                total += 6
            else:
                total += 12 if b in (0, a) or a == c else 24
    return total


def hecke24(k, x, n):
    """24 G_x^(k) from the two prime Hecke terms. Strip q^(D0/(4k))."""
    if k not in (2, 3, 5):
        raise ValueError("The two-term Hecke formula requires a prime here")
    D0 = (-x * x) % (4 * k)
    values = []
    for j in range(n + 1):
        D = D0 + 4 * k * j
        h = hurwitz12(D)
        a, r = divmod(D, k * k)
        if not x % k and not r and (a + (x // k) ** 2) % 4 == 0:
            h += k * hurwitz12(a)
        values.append(h)
    return Q(D0, 4 * k), values


def particular(k, d, n, h):
    """Anomaly solution from all ordered primitive residue pairs, at fixed d."""
    mu = k - d
    out = [Q(0)] * (n + 1)
    for a in range(k):
        b = (mu - a) % k
        x = 2 * a - mu
        left, right = min(a, k - a), min(b, k - b)
        base, g = hecke24(k, x, n)
        shift = exact(
            Q(k, 4) + delta(k, 1, left) + delta(k, 1, right) + base - delta(k, 2, d)
        )
        if shift < 0:
            raise ArithmeticError("A mock term precedes the allowed grade")
        prod = mul(g, mul(h[left][: n + 1], h[right][: n + 1]))
        for j in range(n + 1 - shift):
            out[j + shift] += Q(sign(mu) * prod[j], 24)
    return out


def matrix(k, extra=0):
    """Homogeneous principal-part map with every required zero below grade 0."""
    allowance = k // 4 + extra
    N = exact(24 * limit(k, 2)) + 24 * allowance
    result = {}
    for d in range(k + 1):
        p = Q(d * d, 4 * k)
        shift = exact(p - delta(k, 2, d)) - allowance
        end = ceil(limit(k, 2) - delta(k, 2, d))
        n = end - 1 - shift
        theta = [0] * (n + 1)
        bound = isqrt(4 * k * n + d * d)
        for y in range(-bound, bound + 1):
            if (y - d) % (2 * k) == 0:
                theta[(y * y - d * d) // (4 * k)] += 1
        denominator = 1
        cols = []
        for i in range(k + 1):
            w = N // 2 - 2 - 2 * i
            for b in range(w // 6 + 1):
                if (w - 6 * b) % 4:
                    continue
                mod = mul(eta(-N, n), form((w - 6 * b) // 4, b, n))
                cols.append([Q(x, denominator) for x in mul(theta, mod)])
            if i < k:
                theta, scale = serre(theta, Q(1, 2) + 2 * i, p)
                denominator *= scale
        for j, row in enumerate(zip(*cols, strict=True), start=shift):
            result[d, j] = row
    return result


def weights(k, extra=0):
    """Find the unique left null vector. Normalize its final neutral entry > 0."""
    rows = matrix(k, extra)
    keys = list(rows)
    m = len(rows[keys[0]])
    if len(rows) != m + 1:
        raise ArithmeticError("Expected exactly one principal-part obstruction")
    pivot = (0, ceil(limit(k, 2)) - 1)
    keys.remove(pivot)
    v = solve([[rows[key][i] for key in keys] + [-rows[pivot][i]] for i in range(m)])
    den = lcm(*(x.denominator for x in v))
    answer = {key: exact(x * den) for key, x in zip(keys, v, strict=True)}
    answer[pivot] = den
    if any(sum(answer[key] * row[i] for key, row in rows.items()) for i in range(m)):
        raise ArithmeticError("Incorrect left null vector")
    # Strip the auxiliary zero grades before primitive integral normalization.
    from math import gcd

    g = gcd(*(x for (_, j), x in answer.items() if j >= 0))
    return {key: answer[key] // g for key in rows if key[1] >= 0}


def cover(k, d, j, h):
    """Rank-one term on the half-charge lattice, with its rational factor."""
    if (k - d) % 2:
        return Q(0)
    u = (k - d) // 2
    t = Q(j + delta(k, 2, d), 2) - Q(k, 8) - delta(k, 1, u)
    return Q(0) if t < 0 or t.denominator != 1 else Q(h[u][int(t)], 4)


def constraint_rows(k, records, primitive):
    """Return the separate audit table, with unknowns blank if underdetermined."""
    direct = {(r["d"], r["j"]): r for r in records if r["r"] == 2}
    h = {d: [] for d in range(k // 2 + 1)}
    for row in primitive:
        if row["j"] <= 6:
            if row["j"] != len(h[row["d"]]):
                raise ValueError("Primitive grades are not consecutive")
            h[row["d"]].append(row["Omega"])
    if any(len(v) < 7 for v in h.values()):
        raise ValueError("Need primitive grades zero through six")
    W = weights(k)
    if not direct.keys() <= W.keys():
        raise ArithmeticError("Unexpected rank-two polar slot")
    part = {d: particular(k, d, 6, h) for d in range(k + 1)}
    rhs = sum(w * part[d][j] for (d, j), w in W.items())
    residual = rhs - sum(W[key] * row["bar_Omega"] for key, row in direct.items())
    missing = [key for key, w in W.items() if w and key not in direct]
    if not missing and residual:
        raise ArithmeticError("Inconsistent rank-two principal part")
    result = []
    for (d, j), w in W.items():
        pred = integer = known = ""
        corr = cover(k, d, j, h)
        row = direct.get((d, j))
        if row is not None:
            known = row["bar_Omega"]
            if row["multicover"] != corr:
                raise ArithmeticError(
                    "Rank-two multicover disagrees with charge division"
                )
            status = "direct"
        elif missing == [(d, j)]:
            pred = residual / w
            integer = exact(pred - corr)
            status = "conditional on rank-two modular anomaly"
        else:
            status = "underdetermined"
        result.append(
            {
                "X": MODELS[k][0],
                "r": 2,
                "d": d,
                "j": j,
                "q_power": j + delta(k, 2, d) - limit(k, 2),
                "weight": w,
                "anomaly_part": part[d][j],
                "relation_rhs": rhs,
                "unfixed_rhs": residual,
                "bar_Omega_direct": known,
                "bar_Omega_modular": pred,
                "multicover": corr,
                "Omega_modular": integer,
                "status": status,
            }
        )
    return result
