"""Universal two-charge mock functions, arXiv:2411.17699 (4.7)-(4.15).

hecke(k,x,n) returns (base, coefficients), where m=3*k and
G_x^(m) = q^base sum_{j>=0} coefficients[j] q^j + O(q^(base+n+1)).
Both base and the n+1 coefficients are exact fractions with no scale factor.
The charge x is taken modulo 2*m. Include both orderings of (2,1) separately.
For level 15 recover the optimal solution as -Phi^(0,I)_(2,15)/2
using arXiv:1208.4074 Eqs. (9.30)-(9.34) and Theorems 9.2, 9.4, 9.5.
Only formal Jacobi polynomials and the nonpositive discriminants enter.
Levels 6 and 9 also have independent Jacobi implementations for testing.
"""

from fractions import Fraction as Q
from functools import cache
from math import comb, gcd, isqrt, lcm


@cache
def hurwitz12(D):
    """12H(D), including imprimitive forms and elliptic automorphisms."""
    if D == 0:
        return -1
    if D < 0 or D % 4 not in (0, 3):
        return 0
    answer = 0
    for a in range(1, isqrt(D // 3) + 1):
        for b in range(D % 2, a + 1, 2):
            c, rem = divmod(D + b * b, 4 * a)
            if rem or c < a:
                continue
            if a == b == c:
                answer += 4
            elif b == 0 and a == c:
                answer += 6
            else:
                answer += 12 if b in (0, a) or a == c else 24
    return answer


def chi12(x):
    return {1: 1, 11: 1, 5: -1, 7: -1}.get(x % 12, 0)


@cache
def h6(n):
    """Integer series q^(1/24) h^(6) = (12F_2^(6)-E2) / prod(1-q^j)."""
    out = [-1] + [0] * n
    for d in range(1, n + 1):
        for i in range(d, n + 1, d):
            out[i] += 24 * d
    for s in range(1, isqrt(6 * n) + 1):
        for r in range(s + 1, 6 * n // s + 1):
            if r * s % 6 == 0:
                out[r * s // 6] -= 12 * s * chi12(r * r - s * s)
    for d in range(1, n + 1):
        for i in range(d, n + 1):
            out[i] += out[i - d]
    return tuple(out)


def t_h12(m, x, D):
    """12 times [q^(D/(4m))] T_m H, projecting the b-sum in (4.9)."""
    total = 0
    for a in range(1, m + 1):
        if m % a == 0 and x % a == 0 and (D + x * x) % (4 * m * a) == 0:
            total += a * hurwitz12(D // (a * a))
    return total


@cache
def hecke(k, x, n):
    """Exact G for level m=3*k through grade n inclusive."""
    m = 3 * k
    if m not in (6, 9, 15) or n < 0:
        raise ValueError("Expected k in (2,3,5) and n >= 0")
    if m == 15:
        return _jac(m, x, n)
    x %= 2 * m
    D0 = (-x * x) % (4 * m)
    if m == 6 and gcd(x, m) == 1:
        D0 = -1
    out = []
    for j in range(n + 1):
        D = D0 + 4 * m * j
        value = t_h12(m, x, D)
        if m == 9:
            if x % 3 == 0:
                value -= 3 * hurwitz12(D // 9)
            out.append(Q(value, 24))
        else:
            if chi12(x):
                value += chi12(x) * h6(n)[j]
            out.append(Q(value, 48))
    return Q(D0, 4 * m), tuple(out)


def _prod(P, R, n):
    """Sparse power series in q and p = y + y^-1 - 2, cut at q^n."""
    ans = {}
    for (j, d), a in P.items():
        for (t, e), b in R.items():
            if j + t <= n:
                key = j + t, d + e
                ans[key] = ans.get(key, 0) + a * b
    return {key: x for key, x in ans.items() if x}


def _plus(P, R, factor=1):
    out = P.copy()
    for key, x in R.items():
        out[key] = out.get(key, 0) + factor * x
    return {key: x for key, x in out.items() if x}


def _powers(x, e, n):
    out = [{(0, 0): 1}]
    for j in range(e):
        out.append(_prod(x, out[-1], n))
    return out


def _ring(m, n):
    """Meromorphic representative followed by the weight-2 weak Jacobi basis."""
    # A = p*C. B/A = 1+12/p+12*sum_{d,h>0} d*(y^d+y^-d-2)*q^(dh).
    one = {(0, 0): 1}
    C = one
    for d in range(1, n + 1):
        factor = _plus(one, {(j * d, 1): -j for j in range(1, n // d + 1)})
        C = _prod(C, _prod(factor, factor, n), n)
    # Invert C, a unit with C(0,p)=1.
    Ci = one
    rem = _plus(one, C, -1)
    for _ in range(n):
        Ci = _plus(one, _prod(rem, Ci, n))
    A = {(j, d + 1): a for (j, d), a in C.items()}
    B_over_C = {(0, 0): 12, (0, 1): 1}
    E4, E6 = one.copy(), one.copy()
    for d in range(1, n + 1):
        for i in range(d, n + 1, d):
            E4[i, 0] = E4.get((i, 0), 0) + 240 * d**3
            E6[i, 0] = E6.get((i, 0), 0) - 504 * d**5
            for h in range(1, d + 1):
                # [p^h](y^d+y^-d)=2d/(d+h) * binom(d+h,2h).
                term = 24 * d * d * comb(d + h, 2 * h) // (d + h)
                B_over_C[i, h + 1] = B_over_C.get((i, h + 1), 0) + term
    B = _prod(C, B_over_C, n)
    a, b = _powers(A, m, n), _powers(B, m + 1, n)
    e, f = _powers(E4, (m + 1) // 2, n), _powers(E6, (m + 1) // 3, n)
    numerator = _prod(b[m + 1], Ci, n)
    assert numerator.pop((0, 0)) == 12 ** (m + 1)
    assert all(d >= 1 for j, d in numerator)
    initial = {(j, d - 1): x for (j, d), x in numerator.items()}
    # For 0<=x<=m the Jacobi finite part removes only 1/p.
    yield (0, 0, 0), initial
    for d in range(1, m + 1):
        v = _prod(a[d], b[m - d], n)
        for j in range((d + 1) // 3 + 1):
            i, r = divmod(d + 1 - 3 * j, 2)
            if not r:
                yield (d, i, j), _prod(v, _prod(e[i], f[j], n), n)


def _coeff(P, x, j):
    return sum(
        (-1) ** (d - x) * comb(2 * d, d - x) * a
        for (i, d), a in P.items()
        if i == j and d >= x
    )


def _target(m, x, D):
    if m == 9:
        return Q(0) if D < 0 else Q(-5 if x == 0 else 1, 12)
    if D < -1:
        return Q(0)
    if D == 0:
        return {1: Q(-1, 12), 6: Q(-1, 4), 15: Q(-1, 2)}[m]
    if m == 1:
        return Q(0)
    return {6: Q(1, 48), 15: Q(1, 12)}[m] * (-1 if x == 1 else 1)


@cache
def _fit(m):
    """Solve for the weak Jacobi addition using only D<=0, DMZ Thm. 9.5."""
    basis = list(_ring(m, m // 4))
    rows = []
    for x in range(m + 1):
        for j in range(x * x // (4 * m) + 1):
            D = 4 * m * j - x * x
            a = [Q(_coeff(P, x, j)) for col, P in basis]
            rows.append(a[1:] + [-2 * 12 ** (m + 1) * _target(m, x, D) - a[0]])
    t = len(basis) - 1
    for i in range(t):
        p = next(j for j in range(i, len(rows)) if rows[j][i])
        rows[p], rows[i] = rows[i], rows[p]
        rows[i] = [x / rows[i][i] for x in rows[i]]
        for j in range(len(rows)):
            if i != j and rows[j][i]:
                rows[j] = [x - rows[j][i] * y for x, y in zip(rows[j], rows[i])]
    if any(row[-1] for row in rows[t:]):
        raise ArithmeticError("Inconsistent Jacobi principal part")
    coefs = [Q(1)] + [row[-1] for row in rows[:t]]
    den = lcm(*(x.denominator for x in coefs))
    return [int(den * x) for x in coefs]


@cache
def _model(m, n):
    c = _fit(m)
    out = {}
    for (col, P), a in zip(_ring(m, n), c, strict=True):
        out = _plus(out, P, a)
    return out, -2 * 12 ** (m + 1) * c[0]


def _jac(m, x, n):
    """Optimal Jacobi coefficient with the prescribed D<=0 principal part."""
    x %= 2 * m
    x = min(x, 2 * m - x)
    D0 = -x * x % (4 * m)
    if m in (6, 15) and D0 == 4 * m - 1:
        D0 = -1
    j = (D0 + x * x) // (4 * m)
    out, den = _model(m, n + m // 4 + 1)
    return Q(D0, 4 * m), tuple(Q(_coeff(out, x, j + i), den) for i in range(n + 1))


def _test():
    """Cross-check independent Jacobi and Hecke formulas at m=1,6,9."""
    for x in range(2):
        D = (-x * x) % 4
        a = tuple(Q(hurwitz12(D + 4 * j), 12) for j in range(7))
        assert _jac(1, x, 6) == (Q(D, 4), a)
    for x in range(12):
        assert _jac(6, x, 6) == hecke(2, x, 6)
    for x in range(18):
        assert _jac(9, x, 6) == hecke(3, x, 6)
    assert hecke(3, 0, 2) == (Q(0), (Q(-5, 12), Q(1, 2), Q(0)))
    assert hecke(3, 6, 2) == (Q(0), (Q(1, 12), Q(1, 2), Q(3, 2)))
    # DMZ (9.30) lists the first thirteen C^(15)(D). Recover them
    # from the computed G^(15) via F15 = 3*(4*G^(15)-T15 H).
    by_D = {}
    for x in (1, 2, 4, 7):
        b, values = hecke(5, x, 3)
        for j, value in enumerate(values):
            D = int(60 * b) + 60 * j
            by_D[D] = 12 * value - Q(t_h12(15, x, D), 4)
    disc = (-1, 11, 44, 56, 59, 71, 104, 116, 119, 131, 164, 176, 179)
    assert [by_D[D] for D in disc] == [-1, 2, 10, 4, 14, 9, 28, 24, 29, 26, 40, 28, 54]
    for k in (2, 3, 5):
        for x in range(6 * k):
            assert hecke(k, x, 6) == hecke(k, -x, 6) == hecke(k, x + 6 * k, 6)
    print("Universal G checks passed for levels 6, 9, 15")


if __name__ == "__main__":
    _test()
