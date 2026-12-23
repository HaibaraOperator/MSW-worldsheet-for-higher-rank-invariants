"""Independent checks on generated MSW exports. No reference tables required.

Run python code/python/fixed_msw/verify.py --data data from the repository root.
This program never writes into the supplied data directory.
"""

import argparse
import csv
import filecmp
import subprocess
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import pairwise
from math import ceil, comb, floor
from pathlib import Path
from tempfile import TemporaryDirectory

# The first four terms of the original free-field calculation. Used only
# as tests, never in the modular fit or the higher-rank calculation.
PREVIEWS = {
    "X5": (
        (5, -800, 58500, 5817125),
        (0, 8625, -1138500, 3777474000),
        (0, 0, -1218500, 441969250),
    ),
    "X6": ((-4, 612, -40392, 146464860), (0, -15768, 7621020, 10739279916)),
    "X8": ((-4, 888, -86140, 132940136), (0, -59008, 8615168, 21430302976)),
}
PARAMETERS = {"X5": (5, 50), "X6": (3, 42), "X8": (2, 44)}


def require(test, *position):
    if not test:
        raise ValueError(position)


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def match(row, **fields):
    for key, target in fields.items():
        require(
            row[key] == str(target),
            row["X"],
            row["r"],
            row["d"],
            row.get("j"),
            key,
            row[key],
            str(target),
        )


def exponent(k, c, r, d, j):
    return (Q(d * (d + k * r * r), 2 * k * r) % 1) + j - Q(k * r**3 + c * r, 24)


def check_primitive(rows, name, k, c, grade):
    group = defaultdict(list)
    expected = [(1, d, j) for d in range(k // 2 + 1) for j in range(grade + 1)]
    require(len(rows) == len(expected), "primitive size", name)
    for (r, d, j), row in zip(expected, rows):
        q = exponent(k, c, r, d, j)
        coeff = int(row["Omega"])
        match(
            row,
            X=name,
            r=r,
            d=d,
            mu=-d % k,
            conjugate=d,
            j=j,
            q_power=q,
            qhat0=-q,
            Omega=coeff,
            multicover=0,
            bar_Omega=coeff,
        )
        group[d].append(coeff)
    for d, first in enumerate(PREVIEWS[name]):
        require(tuple(group[d][: len(first)]) == first, "free-field preview", name, d)
    return group


def cover_sum(row, k, c, indices):
    """Sum over possible smaller D4 ranks rather than divisors of the shift."""
    r, chi = int(row["r"]), int(row["chi"])
    answer = Q(0)
    for u in range(1, r):
        if r % u or (chi * u) % r:
            continue
        f = Q(k * u * u, 2) - Q(row["q1"]) * u / r
        if f.denominator != 1:
            continue
        d = int(min(f % (k * u), -f % (k * u)))
        j = Q(row["q_power"]) * u / r - exponent(k, c, u, d, 0)
        require(j.denominator == 1, "sublattice", row)
        if j >= 0:
            answer += Q(indices[u, d, int(j)] * u * u, r * r)
    return answer


def inverse_points(e, length):
    """Coefficients of the inverse point series via a logarithmic derivative."""
    out = [1]
    for j in range(1, length):
        total = 0
        for a in range(1, j + 1):
            sigma = sum(b * b for b in range(1, a + 1) if a % b == 0)
            total += sigma * out[j - a]
        require((-e * total) % j == 0, "nonintegral point factor", e, j)
        out.append(-e * total // j)
    return out


def ideal_curve_factor(k, d, i, h, e):
    """Independent finite product check using only exported primitive values."""
    N = abs(h[1][1]) // (3 if k == 5 else 2)
    C = -h[2][2] // 2 if k == 5 else h[1][2] + (e + 2) * N

    # Coefficient of a product of geometric series, one for each weight.
    def parts(shift, *weights):
        if shift > i:
            return 0
        coeff = [1] + [0] * (i - shift)
        for w in weights:
            for j in range(w, len(coeff)):
                coeff[j] += coeff[j - w]
        return coeff[-1]

    if d == 2 and k in (5, 3):
        shift = -1 if k == 5 else 0
        value = -C * parts(shift + 1, 1, 1) + comb(N, 2) * parts(shift + 2, 1, 1, 1, 1)
        value += 2 * N * parts(shift + 3, 1, 1, 2, 2)
        if k == 3 and i == 0:
            value += N
        return -value if k == 5 else value
    require((k, d) == (5, 3), "ideal charge", k, d)
    T = h[2][3] + (e + 2) * C - comb(N, 2)
    value = C * int(i == 0) - T * parts(1, 1, 1) + N * C * parts(2, 1, 1, 1, 1)
    value -= comb(N, 3) * parts(3, 1, 1, 1, 1, 1, 1)
    value -= 2 * N * (N - 1) * parts(4, 1, 1, 1, 1, 2, 2)
    value -= N * (parts(5, 1, 1, 1, 1, 3, 3) + 2 * parts(6, 1, 1, 2, 2, 3, 3))
    return value


def neutral_normal_checks():
    """Residue pairings for a length n divisor and each possible root multiplicity."""
    tested = 0
    for n in range(7, 14):
        for mult in range(n + 1):
            # Monic polynomial t^mult (t-1)^(n-mult), coefficients low to high.
            poly = [0] * mult + [
                comb(n - mult, j) * (-1) ** (n - mult - j) for j in range(n - mult + 1)
            ]
            for p in (0, 1, 2, -1):
                # Kernel u=(D(t)-D(p))/(t-p), by synthetic division.
                u = [1]
                for a in reversed(poly[1:-1]):
                    u.insert(0, a + p * u[0])
                remainder = poly[0] + p * u[0]
                require(remainder == p**mult * (p - 1) ** (n - mult), "root", n, mult, p)

                # The residue is the highest coefficient after reduction
                # by D. Check against every basis vector t^j, allowing
                # repeated roots, and test the two normal directions alike.
                def shift(v, poly=poly):
                    return [a - v[-1] * b for a, b in zip([0] + v[:-1], poly)]

                def multiply(v, w, shift=shift):
                    z = [0] * len(v)
                    for a in reversed(w):
                        z = [b + a * c for b, c in zip(shift(z), v)]
                    return z

                first = [a - p * b for a, b in zip(shift(u), u)]
                second = multiply(first, u)
                for j in range(n):
                    require(
                        first[-1] == (-remainder if j == n - 1 else 0),
                        "neutral conormal",
                        n,
                        mult,
                        p,
                        j,
                    )
                    require(second[-1] == -remainder * p**j, "neutral quadratic", n, mult, p, j)
                    first, second = shift(first), shift(second)
                tested += 1
    return tested


def octic_pencil_checks():
    """Test the skew degeneration and two rank calculations from OCTIC_SEVEN."""
    from itertools import permutations

    from five_points import rank

    # Work in Z[x0,x1,x2,M00,...,M22]. M22 is forbidden by weight.
    coef = Counter()
    for perm in permutations(range(3)):
        parity = sum(x > y for i, x in enumerate(perm) for y in perm[i + 1 :])
        for q in range(3):
            if q == perm[q] == 2:
                continue
            val = (-1) ** parity
            term = [3 + 3 * q + perm[q]]
            for i, j in enumerate(perm):
                if i == q:
                    continue
                if i == j:
                    val = 0
                    break
                term.append(3 - i - j)
                val *= 1 if (j - i) % 3 == 1 else -1
            coef[tuple(sorted(term))] += val
    require(
        {a: b for a, b in coef.items() if b}
        == {
            (min(i, j), max(i, j), 3 + 3 * i + j): 1
            for i in range(3)
            for j in range(3)
            if i != 2 or j != 2
        },
        "linear skew determinant",
    )

    # A quartic F with four simple roots and complementary normals 1,t^2
    # give the four independent values 1,t,t^2,t^3 on the branch locus.
    def times(a, b):
        out = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                out[i + j] += x * y
        return out

    def shifts(f, count):
        return [[0] * i + f + [0] * (10 - i - len(f)) for i in range(count)]

    cases = 0
    for roots in ((-3, -1, 1, 2), (-2, 0, 3, 5), (0, 1, 2, 3)):
        F = [1]
        for t in roots:
            F = times(F, [-t, 1])
        for t in range(-5, 7):
            ell = [-t, 1]
            # Residual octic derivative times ell plus F times all quintics.
            norm = shifts(ell, 9) + shifts(F, 6)
            # Kernel on the graph at the limit of a marked tensor.
            skew = shifts(F, 6) + shifts(ell, 3) + shifts([0, 0] + ell, 3)
            expect = 10 - int(t in roots)
            require(rank(norm) == rank(skew) == expect, "rank at branch specialization", roots, t)
            cases += 1
    return cases


def split_contact_checks():
    """Exact commutators over the parametrized rank-one matrix at a split contact.

    A monomial is a sorted tuple of indices. The first six variables
    parametrize the rank-one matrix, the others the free divisor entries.
    """

    def multiply(left, right):
        return tuple(sorted(left + right))

    def matrix(a):
        return [[[] for _ in range(a + 1)] for _ in range(a + 1)]

    def product_row(A, B, i, j):
        return Counter(multiply(u, v) for f, g in zip(A[i], B) for u in f for v in g[j])

    # U(T)=(D(T)-D(0))/T and D(T)u=Cv. Subtract the free terms
    # of D from T^a u; keep signed polynomials in the matrices.
    def terms(a):
        coeff = [(j + 6,) for j in range(a - 1)] + [()]
        (C, B, d), (b, k, l), (w, j, m) = [
            [(row, col + 3) for col in range(3)] for row in range(3)
        ]
        X, Y, Z = [matrix(a) for _ in range(3)]
        for col in range(a - 1):
            X[col + 1][col].append(())
        X[0][a - 1].append(d)
        for col, t in enumerate(coeff[:-1], 1):
            X[col][a - 1].append(t)
        X[a][a - 1].append(C)
        X[0][a].append(B)
        for op, (value, top, last) in zip((Y, Z), ((b, k, l), (w, j, m))):
            op[a][0].append(value)
            for col in range(1, a):
                op[col - 1][col].append(multiply(value, B))
            for row, t in enumerate(coeff):
                op[row][a].append(multiply(top, t))
            op[a][a].append(last)
        # Signs from the last column of the companion block are
        # carried by a separate negative part for exact cancellation.
        minus = matrix(a)
        for row in range(a):
            minus[row][a - 1], X[row][a - 1] = X[row][a - 1], []
        zero = matrix(a)
        return (X, minus), (Y, zero), (Z, zero)

    def entry(A, B, i, j):
        ap, am = A
        bp, bm = B
        v = product_row(ap, bp, i, j)
        v.update(product_row(am, bm, i, j))
        v.subtract(product_row(ap, bm, i, j))
        v.subtract(product_row(am, bp, i, j))
        return {key: x for key, x in v.items() if x}

    checked = 0
    for a in range(1, 9):
        X, Y, Z = terms(a)
        for A, B in ((X, Y), (X, Z), (Y, Z)):
            for i in range(a + 1):
                for j in range(a + 1):
                    require(entry(A, B, i, j) == entry(B, A, i, j), "split contact", a, i, j)
                    checked += 1
    return checked


def audit_first_pair(k, c, r, d, i, V, h, e, row):
    """Check from primitive coefficients, point products and the recorded chi."""
    N = abs(h[1][1]) // ((2 * k + c) // 12 - 2)
    C = -h[2][2] // 2 if k == 5 else 0
    base = {
        (5, 0): N,
        (3, 0): N,
        (2, 0): N,
        (5, 1): C,
        (3, 1): N,
        (5, 2): C,
        (5, 3): 3 * N,
        (2, 1): 6,
        (3, 2): 6,
    }
    shift = {
        (5, 0): 2,
        (3, 0): 2,
        (2, 0): 2,
        (5, 1): 1,
        (3, 1): 0,
        (5, 2): 0,
        (5, 3): -1,
        (2, 1): -2,
        (3, 2): -2,
    }
    if not d and i >= r + 4:
        # Separate Euler product for the points and the four line factors.
        # Here the line multiplicity is recovered from the primitive trace.
        n = int(row["chi"])
        g = i - r - 2
        require(i <= 2 * r + {5: 1, 3: -1, 2: -5}[k] and n == V - i, "neutral prefix", row)
        product = [1] + [0] * i
        for j in range(1, i + 1):
            power = -e * j
            factor = [(-1) ** b * comb(power, b) for b in range(i // j + 1)]
            product = [
                sum(factor[b] * product[a - b * j] for b in range(a // j + 1))
                for a in range(i + 1)
            ]
        marked = sum(comb(b + 3, 3) * product[g - b] for b in range(g + 1))
        expect = (-1) ** (V - 1) * (n * product[i] + (n - r) * N * N * marked)
        require(Q(row["bar_Omega"]) == expect, "two graph projections", row, expect)
        return
    if i == r + shift[k, d] + 1:
        pencil = (k == 3 and d == 2 and r >= 5) or (k == 2 and d == 1 and r >= 6)
        allowed = pencil or (
            (d == 0 and r >= {5: 4, 3: 5, 2: 7}[k])
            or (k == 5 and ((d in (1, 2) and r >= 4) or (d == 3 and r >= 5)))
            or (k == 3 and d == 1 and r >= 6)
        )
        require(allowed, "marked pair", row)
        n = int(row["chi"])
        p = inverse_points(-e, i + 1)
        if d == 0:
            ordinary = p[i]
            coefficient = (e + 4) * N
        elif d == 1:
            ordinary = N * sum((a + 1) * p[i - a] for a in range(i + 1))
            if k == 5:
                coefficient = (e + 4) * C - comb(N, 2)
            elif k == 3:
                coefficient = -h[1][2]
        else:
            ordinary = sum(ideal_curve_factor(k, d, a, h, e) * p[i - a] for a in range(i + 1))
            if k == 5:
                coefficient = comb(N, 2) - h[2][3] if d == 2 else N * (h[0][1] + 8)
        if pencil:
            coefficient = 12 - 3 * h[0][1]
        require(n == V - i, "degree and characteristic", row)
        result = (-1) ** (V - 1) * n * ordinary + (-1) ** (n - r) * (n - r) * N * coefficient
        if (k, r, d) == (2, 7, 0):
            result -= 36 * (V - 4 * r + 4)
        require(Q(row["bar_Omega"]) == result, "one mark on a pair", row, result)
        return
    require(i == r + shift[k, d], "first pair loss", row)
    n = int(row["chi"])
    p = inverse_points(-e, i + 1)
    if d == 0:
        ordinary = p[i]
    elif d == 1:
        ordinary = N * sum((a + 1) * p[i - a] for a in range(i + 1))
    else:
        ordinary = sum(ideal_curve_factor(k, d, a, h, e) * p[i - a] for a in range(i + 1))
    # Every curve space here has even dimension. On the diagonal the
    # deletion and the extra support dimension cancel exactly.
    pair = (-1) ** (n - r - 1) * (n - r) * N * base[k, d]
    result = (-1) ** (V - 1) * n * ordinary + pair
    require(Q(row["bar_Omega"]) == result, "first pair", row, result)


def quartic_collision_tangent():
    """Hom(I, R/I) using the pair syzygies of the one nonplanar ideal."""
    from five_points import rank

    # Variables in order x,z,y. Each generator can map to any standard monomial.
    generators = ((2, 0, 0), (0, 2, 0), (1, 0, 1), (0, 1, 1), (0, 0, 2))
    basis = ((0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0), (0, 0, 1))
    columns = []
    for g in generators:
        for value in basis:
            col = []
            for i, a in enumerate(generators):
                for b in generators[:i]:
                    product = tuple(max(x, z) - y + t for x, z, y, t in zip(a, b, g, value))
                    col.extend(
                        (int(g == a) - int(g == b)) * int(product == term) for term in basis
                    )
            columns.append(col)
    return len(columns) - rank(columns)


def independent_cubic_point():
    """Evaluate the other subspace count at integers and interpolate at q=1."""

    def value(q):
        s = 4

        def onto(b, n):
            result = 1
            for i in range(n):
                result *= q**b - q**i
            return result

        def mu(n, a):
            choices = 1 if a in (0, n) else sum(q**i for i in range(n))
            return choices * (-1) ** a * q ** comb(a, 2)

        stable = {0: 1}
        unmarked = {0: 1}
        for n in range(1, 4):
            T = U = 0
            for a in range(n + 1):
                for b in range(n + 1):
                    x = n - a
                    y = n - b
                    mult = mu(n, a) * mu(n, b)
                    U += mult * q ** (s * x * y)
                    T += mult * q ** (b + s * x * y)
                    if y:
                        T += mult * (q**n - q**b) * q ** ((s * y - 1) * x)
            if n == 3:
                p = (q * q + q + 1) ** 2
                L = onto(s, 2)
                U -= p * q**s * L * L
                T -= p * (
                    q**s * L * L
                    + (q * q - 1) * q**s * L * (q ** (s - 1) - 1) * (q**s - q)
                    + (q**3 - q * q) * q ** (s - 1) * onto(s - 1, 2) * L
                )
            den = onto(n, n) ** 2
            unmarked[n] = Q(U, den)
            stable[n] = Q(T, den) - sum(
                q ** ((s - 2) * a * (n - a)) * unmarked[a] * stable[n - a] for a in range(1, n + 1)
            )
            require(stable[n].denominator == 1, "framed class", q, n)
        return int(stable[3])

    # Reduced presentation has degree 18, with three extra sample points.
    row = [value(q) for q in range(2, 24)]
    result = 0
    for i in range(19):
        result += (-1) ** i * row[0]
        row = [b - a for a, b in pairwise(row)]
    require(not any(row), "marked class degree")
    return result


def cubic_log(s):
    """Independent rank-three logarithm by subspace exclusion.

    Only the coefficient of (q-1)^5 in a common polynomial numerator
    survives. Its denominator has leading coefficient (3!)^2.
    """

    def product(*terms):
        a = (1,)
        for b in terms:
            w = [0] * (len(a) + len(b) - 1)
            for i, x in enumerate(a):
                for j, y in enumerate(b):
                    w[i + j] += x * y
            a = tuple(w)
        return a

    def add(*terms):
        return tuple(sum(a[i] for a in terms if i < len(a)) for i in range(max(map(len, terms))))

    def q(n):
        return (0,) * n + (1,)

    def onto(b, n):
        if b < n:
            return (0,)
        return product(*(add(q(b), product((-1,), q(j))) for j in range(n)))

    def both(n):
        # Enforce full target, then remove common source kernels by Mobius inversion.
        return add(
            *(
                product(
                    ((-1) ** a,),
                    q(comb(a, 2)),
                    (1,) if a in (0, n) else (1,) * n,
                    onto(s * (n - a), n),
                )
                for a in range(n + 1)
            )
        )

    p = (1, 1, 1)
    forbidden = product(p, p, q(s), onto(s, 2), onto(s, 2))
    good = add(both(3), product((-1,), forbidden))
    ratio = product(q(2), p)
    triple = product(q(3), (1, 1), p)
    numerator = add(
        good,
        product((-1,), q(2 * (s - 2)), both(1), both(2), ratio, ratio),
        product((Q(1, 3),), q(3 * (s - 2)), both(1), both(1), both(1), triple, triple),
    )
    expansion = [sum(a * comb(j, i) for j, a in enumerate(numerator)) for i in range(6)]
    require(not any(expansion[:5]), "cubic logarithm has higher poles", s)
    return Q((-1) ** (s + 1) * expansion[5], 36)


def cubic_chord_fixed_points():
    """Coordinate planes of quadrics and of residual columns on X8."""
    from itertools import combinations, combinations_with_replacement, product

    variables = range(4)
    normals = (0, 1)
    quadrics = [q for q in combinations_with_replacement(variables, 2) if q[0] < 2]
    independent = sum(not set(p).intersection(q) for p, q in combinations(quadrics, 2))
    regular = aux = 0
    for H in normals:
        for W in combinations(variables, 2):
            # Quotient the first column by H in each entry and by
            # the residual shear of the second column.
            B, D = (H, next(x for x in W if x != H)) if H in W else W
            omit = (1, D) if B == H else (0, B)
            for j, t in product(range(2), variables):
                if t == H or (j, t) == omit:
                    continue
                if H in W and j == 1:
                    if W != normals:
                        aux += 1
                else:
                    regular += 1
    require((independent, regular, aux) == (7, 48, 8), "chord fixed points")
    return independent + regular + aux


def audit_factors(name, k, c, r, d, h, first, part, seen, tally):
    """Invert the point contribution after reading the exported coefficients.

    At fixed d, different ranks with the ordinary support factor should give
    the same curve factors. Exceptional presentations need not have this form.
    """
    if r == 1:
        return
    e = {"X5": -200, "X6": -204, "X8": -296}[name]
    rows = part[floor(first) :]
    V = int(rows[0]["chi"])
    p = inverse_points(e, len(rows))
    reduced = []
    if r == 2 and d == k:
        from marked_square import fixed_log

        require(len(rows) >= 3 and rows[2]["cell"] == "S2", "square grading", rows)
        distinct, same, vertical = fixed_log((2 * k + c) // 12)
        v = {2: 4, 3: e, 5: 0}[k]
        expected = distinct * e * (e - 1) / 2 + same * e + v * vertical
        require(Q(rows[2]["bar_Omega"]) == expected, "square residue", rows[2])
        tally["two marks"] += 1
        require(len(rows) == 4 and rows[3]["cell"] == "S3", "middle third loss", rows)
        # Eliminate the hyperplane integral and the fibre strata algebraically.
        b = e * (e - 1) * (e - 2) // 6
        if k == 5:
            want = -14 * h[0][3] - 63 * (b + e) - 84 * e * (e - 1)
        else:
            ram = 10 * e * e + 60 if k == 3 else 40 * e
            want = 5 * h[0][3] - 20 * b - 35 * e * (e - 1) - 45 * e - ram + 20 * int(k == 3)
        require(
            Q(rows[3]["bar_Omega"]) == want and int(rows[3]["Omega"]) == want,
            "three marks",
            rows[3],
        )
        tally["three marks"] += 1
        return
    for i, row in enumerate(rows):
        if row["cell"] == "Y":
            if (k, r, d) == (2, 10, 2):
                require(
                    i == 11 and len(rows) == 13 and rows[-1]["cell"] == "Y",
                    "octic graph pair",
                    row,
                )
                # Check both after loading the cubic sector.
                break
            audit_first_pair(k, c, r, d, i, V, h, e, row)
            tally["first pair"] += 1
            for j in range(i + 1, len(rows)):
                require(rows[j]["cell"] == "Y", "unverified pair tail", row)
                if k == 5 and d == 3 and j > i + 1:
                    require(r >= 6 and j == r + 1, "cubic extension", rows[j])
                    continue
                if d == 2 and j > i + 1:
                    require(
                        (k == 5 and 5 <= r and j <= 2 * r - 2 + min(2, r - 5))
                        or (k == 3 and 7 <= r and j <= (7 if r == 7 else r + 1)),
                        "degree two range",
                        rows[j],
                    )
                    continue
                if d == 1 and j > i + 1:
                    require(
                        r >= {5: 5, 3: 7, 2: 9}[k]
                        and j
                        <= 2 * r
                        - {5: -1 if r == 5 else -2, 3: 4 if r == 7 else 1, 2: 7 - int(r == 10)}[k],
                        "line range",
                        rows[j],
                    )
                    # Checked after loading the adjacent degree-two sector.
                    continue
                if d == 0 and j >= 2 * r + {5: 2, 3: 0, 2: -4}[k] and j >= r + 4:
                    require(
                        r >= {5: 5, 3: 7, 2: 8}[k]
                        and j <= 2 * r + {5: 4, 3: 2 if r == 7 else 3, 2: 2 * r - 19}[k],
                        "neutral two-curve range",
                        rows[j],
                    )
                    # Reconstructed after the ordinary degree-two sector is loaded.
                    continue
                audit_first_pair(k, c, r, d, j, V, h, e, rows[j])
                tally["marked pair" if j == i + 1 else "longer graph pairs"] += 1
            break
        if (k, r, d, i) == (2, 2, 1, 1):
            N = abs(h[1][1]) // 2
            require(Q(row["bar_Omega"]) == N * (6 * e + 22), "octic graph plane", row)
            tally["octic graph plane"] += 1
            break
        if k == 2 and r in (5, 6) and d == 0 and i == 2 * r - 4:
            target = -(V - i) * inverse_points(-e, i + 1)[i] - 36 * (V - 4 * r + 4)
            if r == 6:
                target -= Q((V - 2 * r - 2) * h[1][1] ** 2, 4)
            require(
                row["cell"] == "J" and Q(row["bar_Omega"]) == target == int(row["Omega"]),
                "octic neutral pencil",
                row,
            )
            tally["octic neutral pencil"] += 1
            break
        if r == 4 and d == 0 and k != 5 and i == 2 * k:
            s = (16 * k + 2 * c) // 12
            graph = h[1][1] ** 2 if k == 3 else 0
            matrix = Q(s, 4) - Q(s * (s - 1) ** 2, 2)
            target = (
                matrix
                - (V - i) * inverse_points(-e, i + 1)[i]
                - 36 * (V - 6 * k)
                - Q((V - 10) * graph, 4)
            )
            require(Q(row["bar_Omega"]) == target, "neutral quartic", row)
            require(Q(row["multicover"]) == Q((-1) ** (s - 1) * s, 4), "quartic cover", row)
            tally["neutral quartic"] += 1
            if k == 2:
                j = i + 1
                require(len(rows) == j + 1, "missing marked quartic", row)
                marked = rows[j]
                require(quartic_collision_tangent() == 3 * j, "nonplanar collision tangent")
                framed = comb(s - 1, 2) * (2 * s - 1)
                target = -(V - j) * inverse_points(-e, j + 1)[j] - e * (
                    framed + 72 * (V - 6 * k - 1)
                )
                require(
                    Q(marked["bar_Omega"]) == target == int(marked["Omega"]),
                    "marked quartic",
                    marked,
                )
                tally["marked neutral quartic"] += 1
            break
        if r == 3 and d == 0 and i == k:
            from low_rank import neutral_cubic

            s = (2 * k + c) // 12
            target = (-1) ** (V - 1) * (V - i) * inverse_points(-e, i + 1)[i] + cubic_log(s)
            if k == 5:
                target += 3 * h[1][1] ** 2
            require(Q(row["bar_Omega"]) == target == neutral_cubic(k), "neutral cubic", row)
            require(Q(row["multicover"]) == Q(h[0][0], 9), "cubic cover", row)
            tally["neutral cubic"] += 1
            if k != 5:
                j = i + 1
                require(len(rows) == j + 1, "missing marked cubic", row)
                marked = rows[j]
                target = -(V - j) * inverse_points(-e, j + 1)[j] - e * independent_cubic_point()
                require(
                    Q(marked["bar_Omega"]) == target == int(marked["Omega"]),
                    "marked cubic",
                    marked,
                )
                tally["marked neutral cubic"] += 1
            break
        if (k, r, d, i) == (5, 2, 0, 4):
            target = (V - i) * inverse_points(-e, i + 1)[i] + 5 * h[0][1] + h[1][1] ** 2
            require(
                Q(row["bar_Omega"]) == target and row["cell"] == "J", "quintic neutral four", row
            )
            tally["quintic neutral four"] += 1
            break
        if r == 2 and d == 0 and i == 3 and k in (2, 3):
            excess = 20 if k == 3 else 30 * e
            target = (-1) ** (V - 1) * ((V - i) * inverse_points(-e, i + 1)[i] + excess)
            require(Q(row["bar_Omega"]) == target, "neutral net", row)
            tally["neutral net"] += 1
            break
        if (k, r, d, i) in ((5, 3, 7, 2), (3, 4, 4, 2)):
            break  # additional term in the opposite orientation
        if row["cell"] not in ("D", "F", "H", "Q", "J", "I", "B", "P", "R"):
            break
        require(V > i, "support dimension", row)
        reduced.append(Q(row["bar_Omega"]) * (-1) ** (V - 1) / (V - i))
        b = sum(p[i - j] * a for j, a in enumerate(reduced))
        require(b.denominator == 1, "curve factor", row, b)
        if (d, i) in seen:
            other_rank, other = seen[d, i]
            require(b == other, "different factors at fixed degree", other_rank, other, row, b)
            tally["cross-rank"] += 1
        else:
            seen[d, i] = (r, b)
        tally["inverse"] += 1
        if d == 0:
            require(b == int(not i), "neutral factor", row, b)
        elif d == 1:
            s = (2 * k + c) // 12
            N = Q(abs(h[1][1]), s - 2)
            require(b == (i + 1) * N, "graph factor", row, b)
        elif (k, d) in ((5, 2), (5, 3), (3, 2)):
            require(b == ideal_curve_factor(k, d, i, h, e), "ideal factor", row, b)
            tally["local product"] += 1
        elif d == k + 1 and i == 2:
            s = (2 * k + c) // 12
            N = abs(h[1][1]) // (s - 2)
            extra = {5: 5 * e + 18, 3: 4 * e + 14, 2: 3 * e + 16}[k]
            expected = (-1) ** (s - 2) * (s - 3) * h[1][3] - N * extra
            require(b == expected, "two marks on graph pencil", row, b, expected)
            tally["graph pencil"] += 1
        elif d == 2 * k + 1 and i == 2:
            s = (2 * k + c) // 12
            N = abs(h[1][1]) // (s - 2)
            width = k + s
            ordinary = (-1) ** (width - 1) * (width - i) * h[1][3]
            extra = (s - 1) * (width - 2) * e + 2 * s * (width - 1) + 10 * int(k == 2)
            expected = ordinary + (-1) ** (s + width) * N * extra
            require(b == expected, "two marks on graph quadric", row, b, expected)
            tally["graph quadric"] += 1
        elif k == 5 and (d, i) in ((11, 3), (16, 4), (21, 5)):
            a = i - 1
            width = comb(a + 3, 3)
            q = width - 1
            N = h[1][1] // 3
            p2 = (e * e + 5 * e) // 2
            two = (3 * q - 8) * p2 + e * e + (8 * q - 3) * e + 15 * q
            ordinary = (-1) ** (width + a - 3) * (width - 3) * h[1][1 + i]
            require(
                b == ordinary + (-1) ** (width + a + 5) * N * two, "two points on graph", row, b
            )
            tally["two points on graph"] += 1
        elif (k, d, i) == (2, 7, 3):
            N = -h[1][1] // 2
            contact = 3 * 2
            expected = 8 * h[1][4] - N * (24 * e + 72 + contact + cubic_chord_fixed_points())
            require(b == expected, "octic space cubics", row, b, expected)
            tally["octic space cubics"] += 1
        elif k in (5, 3) and (d, i) in ((3 * k + 1, 3), (4 * k + 1, 4)):
            s = (2 * k + c) // 12
            N = abs(h[1][1]) // (s - 2)
            # Independent low width from the Euler polynomial of a
            # hyperplane section. This is the factor after removing
            # the point convolution from all the exported grades.
            width = s + k * i * (i - 1) // 2
            extra = (s - 1) * (width - 2) * e + 2 * s * (width - 1)
            expected = (-1) ** (width + i - 3) * (width - 2) * h[1][i + 1]
            expected += (-1) ** (s + width + i) * N * extra
            require(b == expected, "one point on a graph column", row, b, expected)
            tally["next graph"] += 1
        elif k == 5 and d == 7 and i == 2:
            N = abs(h[1][1]) // 3
            C = -h[2][2] // 2
            extra = (4 * e + 15) * C - (4 * e + 36) * comb(N, 2) - (e + 18) * N
            require(b == -2 * h[2][4] + extra, "degree seven", row, b)
            tally["quintic seven"] += 1
        elif d == k and i == 3:
            s = (2 * k + c) // 12
            p3 = inverse_points(-e, 4)[3]
            expected = (s - 3) * (-1) ** (s - 1) * h[0][3] - comb(s - 2, 2) * p3 + 4 * int(k == 3)
            require(expected == b, "pencil third term", row, b, expected)
            tally["pencil"] += 1
        elif (k, d, i) == (5, 5, 4):
            N = abs(h[1][1]) // 3
            expected = h[0][4] - inverse_points(-e, 5)[4] + 4 * e + 3 * N * N
            require(expected == b, "pencil fourth term", row, b, expected)
            tally["quintic fourth pencil"] += 1
        elif k == 3 and d in (6, 9) and i == 3:
            from pencil_marks import primitive_unit

            unit = primitive_unit(k)
            graphs = h[0][3] + unit
            width = {6: 7, 9: 13}[d]
            marked = (width - 3) * unit + 12
            projected = {6: 3, 9: 46}[d]
            expected = -marked + (width - 3) * graphs - projected
            require(b == expected, "vertical triple", row, b, expected)
            tally["triple"] += 1
        elif k == 2 and d == 2 and 4 <= i <= 10:
            from branch_lines import graph_conics, incidence_series

            n = abs(h[1][1]) // 2
            graphs = graph_conics()[2]
            pairs = comb(n, 2) - n // 2
            doubled = sum((j + 1) * (i - 4 - 2 * j) for j in range((i - 5) // 2 + 1))
            expected = (
                incidence_series(10)[i]
                - (i - 2) * graphs
                + pairs * comb(i - 1, 3)
                + 2 * n * doubled
            )
            require(expected == b, "octic curve support and point factors", row, b, expected)
            tally["octic pencil"] += 1
        elif (k, d, i) == (3, 11, 4):
            N = -h[1][1] // 2
            expected = 13 * h[1][5] - 26 * N * N - 44 * N
            require(b == expected, "sextic elliptic and graph flags", row, b, expected)
            tally["sextic eleven"] += 1
        elif k == 5 and (d, i) in ((13, 3), (14, 4)):
            N = h[1][1] // 3
            C = -h[2][2] // 2
            target = (
                10 * h[2][5] + (20 * N + 35) * C if d == 13 else -12 * h[1][5] + (24 * C - 104) * N
            )
            require(b == target, "plane cubic or quartic", row, b, target)
            tally["plane residual"] += 1
        elif k == 5 and (d, i) in ((17, 3), (22, 4)):
            N = h[1][1] // 3
            width = comb(i + 3, 3) + i - 3
            target = (-1) ** (width + i - 1) * width * h[2][i + 2] + (-1) ** (
                width + 1
            ) * 3 * width * N * N
            require(b == target, "ordered line flag", row, b, target)
            tally["ordered lines"] += 1
        elif (k, d, i) == (5, 18, 4):
            # Signed primitive term plus the moving hyperplane incidence.
            # The two curve multiplicities come from independent primitive entries.
            N = h[1][1] // 3
            C = -h[2][2] // 2
            expected = -22 * h[2][6] + 2 * (20 + 3 - 1) * N * C
            require(b == expected, "conic flag and residual line", row, b, expected)
            tally["conic flag"] += 1
        elif row["cell"] == "H":
            genus = Q(r * d, 2) + Q(d * d, 2 * k * r) - first
            dim = (2 * k + c) // 12 + genus - d
            require(dim.denominator == 1 and dim > i, "primitive dimension", row)
            h1 = h[min(d % k, -d % k)]
            j0 = next(j for j, value in enumerate(h1) if value)
            target = (-1) ** (int(dim) - 1) * (dim - i) * h1[j0 + i]
            require(b == target, "primitive reduction", row, b, target)
            tally["primitive"] += 1


def audit_two_sides(k, c, h, genus, seen, paired, tally):
    """Reconstruct the simple two-orientation formula from other ranks.

    Positive saturation gains, simultaneous missing evaluations and the
    equal-slope square need different formulas, as detailed in the notes.
    Rank two has planes of sections. Audit them in audit_matrices.
    """
    e = {5: -200, 3: -204, 2: -296}[k]
    for r, d, i, observed in paired:
        if r == 2:
            continue
        if (
            (r - 1) * (Q(k, 2) - Q(d, r)) >= 1
            and (k, r, d) != (3, 4, 4)
            and (k, r, d) != (2, 4, 2)
        ):
            continue
        if k == 2 and i == 2 and (r, d) in ((3, 3), (4, 3), (4, 4)):
            continue
        if r == 10 and d == 5 * k - 1 and i == 4:
            # The complementary degree exceeds the representative range.
            # Use the primitive series and support dimensions in audit_matrices.
            continue
        p = inverse_points(-e, i + 1)
        value = 0
        for excess, x in enumerate((d, k * r - d)):
            P = genus[x]
            V = (2 * k * r**3 + c * r) // 12 - r * x + P
            L = (2 * k + c) // 12 + P - x
            h1 = h[min(x % k, -x % k)]
            j0 = next(j for j, v in enumerate(h1) if v)
            for j in range(i + 1):
                B = seen[x, j][1]
                if excess:
                    B -= (-1) ** (L - 1) * (L - j) * h1[j0 + j]
                value += (-1) ** (V - 1) * (V - i) * p[i - j] * B
        require(value == observed, "complementary term", k, r, d, i, value, observed)
        tally["two orientations"] += 1


def audit_matrices(k, c, h, rows, tally):
    """Transport the ordinary term from rank ten. Use the exceptional
    projective bundle's base and smoothing dimension for the added term.
    """
    s = (2 * k + c) // 12
    N = abs(h[1][1]) // (s - 2)

    def width(t):
        val = lambda j: (2 * k * j**3 + c * j) // 12 if j else 1
        return val(t) - val(t - 1)

    for (r, d, i), row in rows.items():
        if row["cell"] == "V":
            require(k == 2 and r in (3, 4) and d == 3 and i == 2, "ordinary octic forms", row)
            other = rows[10, d, i]
            x, y = int(row["chi"]), int(other["chi"])
            ordinary = (-1) ** ((x - y) % 2) * Q(x, y) * Q(other["bar_Omega"])
            # Line choices from the primitive series. Integrate over
            # the two pencil types or the five possible image ranks.
            if r == 3:
                determinant = comb(4, 2) * (5 + 6) + 6 + 2 * 8
                correction = (2 * (-296) + 2) * 4 * x + 2 * (5 * (x + 1) - 4 * x)
                correction += 4 * x - 4 * 3 + 2 * (x - 2)
            else:
                determinant = sum(j * b for j, b in enumerate((1, 6, 20, 2, 29), 13))
                rank = width(3) + width(2) + s + 1
                correction = 32 * (-296) * rank + 2 * 20 * (rank + 1)
                correction += 2 * (3 * rank - 2 * 3) + 2 * (rank + 1) + 2 * (rank + 1 - 3)
            correction += determinant + 2 * (s - 1) * ((s - 2) + 2 + 2) + 2
            total = ordinary + (-1) ** x * N * correction
            require(total == Q(row["bar_Omega"]), "degree three and rank ten", row, total)
            tally["ordinary degree three"] += 1
            continue
        if row["cell"] == "S4":
            require((k, r, d, i) == (2, 4, 4, 2), "square charge", row)
            other = rows[10, d, i]
            x, y = int(row["chi"]), int(other["chi"])
            ordinary = (-1) ** ((x - y) % 2) * Q(x, y) * Q(other["bar_Omega"])
            total = ordinary - Q(6545, 4) - 15 * x
            require(total == Q(row["bar_Omega"]), "rank-four square", row, total)
            tally["rank-four square"] += 1
            continue
        if row["cell"] != "G":
            continue
        if (
            k in (3, 5)
            and r in (3, 4)
            and i == 2
            and k * r - d == 2 * k + 1
            or (k, r, d, i) == (2, 3, 1, 2)
        ):
            other = rows[10, d, i]
            x, y = int(row["chi"]), int(other["chi"])
            ordinary = (-1) ** ((x - y) % 2) * Q(x, y) * Q(other["bar_Omega"])
            e = {2: -296, 3: -204, 5: -200}[k]
            z = s - 2
            if r == 3:
                rank = 2 * (s + width(2) - 3) - z
                ec = comb(s, 2) * (rank - 1)
                marks = (ec + (rank - 1) * comb(s - 1, 2)) * e + 2 * ec
                if k == 2:
                    # Two lost generator incidences and vertical fibres.
                    marks += 2 * (comb(s, 2) + comb(s - 1, 2)) + (s - 2)
                    # Proper loci with a prescribed line or point.
                    lift = x + 2 - (s - 1) * (comb(s, 2) - s)
                    marks += 2 * lift + 2 * (s - 1) * (lift - 3) + (s - 2) * (lift - 1)
                parity = rank - 1
            else:
                q = width(2) - 1
                rank = q + width(3) + width(2) + s - 4
                marks = rank * ((2 * s - 1) * q * e - (s - 1) * e + 2 * s * q)
                parity = s + q + rank
            total = ordinary + (-1) ** parity * N * marks
            require(total == Q(row["bar_Omega"]), "marked graph and rank ten", row, total)
            tally["marked graph matrices"] += 1
            continue
        if k == 5 and (r, d, i) in ((6, 13, 3), (8, 18, 4)):
            other = rows[10, d, i]
            x, y = int(row["chi"]), int(other["chi"])
            ordinary = (-1) ** ((x - y) % 2) * Q(x, y) * Q(other["bar_Omega"])
            # Integrate through full sections, then the two possible
            # saturation gains. The deleted determinants are restored
            # here by the dual primitive section counts.
            M = (2 * k * (r - 1) ** 3 + c * (r - 1)) // 12 - r
            q = width(i) - i - 1
            low = width(i) - 3 * i - 1
            total = ordinary
            for equal in (True, False):
                if equal:
                    strata = [
                        (i - 4 + j, weight)
                        for j, weight in enumerate((4, -4, 3))
                        if i - 4 + j >= 0
                    ]
                else:
                    strata = [(i - 1, 1)]
                exc = sum((n + 1) * w for n, w in strata)
                missed = sum((n + 1) * w * (low + n) for n, w in strata)
                full = (3 * (width(i) + i - 3) - exc) * q
                one = 3 * M * q
                zero = exc * (2 * i if equal else i + 1)
                if equal:
                    zero -= sum(n * (n + 1) * w for n, w in strata)
                require(zero + missed == exc * q, "paired zero-gain subtraction", row)
                count = N if equal else N * (N - 1)
                total -= count * (full + one + zero + missed)
            require(Q(row["bar_Omega"]) == total, "complementary ordered lines", row, total)
            tally["complementary ordered lines"] += 1
            continue
        if (k, r, d, i) in ((5, 3, 3, 2), (5, 4, 8, 2)):
            other = rows[10, d, i]
            x, y = int(row["chi"]), int(other["chi"])
            ordinary = (-1) ** ((x - y) % 2) * Q(x, y) * Q(other["bar_Omega"])
            C = -h[2][2] // 2
            # Reconstruct the quotient rank from dimensions at the
            # ordinary, special conic and ribbon loci.
            if r == 3:
                conic_rank = (x - 1) - 2 * (s - 2) + 1
                pair_rank = 2 * (15 - 3) - (s - 2)
                total = ordinary - comb(s, 2) * conic_rank * C + comb(s - 2, 2) * pair_rank * N * N
            else:
                conic_rank = 5 + x - 1 - (s - 1 + 7) + 1
                pair_rank = conic_rank + 2
                total = ordinary + s * 8 * conic_rank * C - (s - 2) * 7 * pair_rank * N * N
            require(total == Q(row["bar_Omega"]), "degree twelve and rank ten", row, total)
            tally["conic and pair matrices"] += 1
            continue
        if (k, r, d, i) in ((5, 3, 7, 2), (3, 3, 4, 2)):
            other = rows[10, d, i]
            x, y = int(row["chi"]), int(other["chi"])
            ordinary = (-1) ** ((x - y) % 2) * Q(x, y) * Q(other["bar_Omega"])
            if k == 5:
                C = -h[2][2] // 2
                T = h[2][3] - 198 * C - comb(N, 2)
                root = 5 * T - 6 * N * C
            else:
                C = h[1][2] - 202 * N
                root = -4 * C + 2 * N * N
            total = ordinary + (-1) ** x * (x - 1) * root
            require(total == Q(row["bar_Omega"]), "rank-three relation and rank ten", row, total)
            tally["pencil matrices"] += 1
            continue
        if (k, r, d, i) == (5, 2, 3, 2):
            other = rows[10, d, i]
            x, y = int(row["chi"]), int(other["chi"])
            ordinary = (-1) ** ((x - y) % 2) * Q(x, y) * Q(other["bar_Omega"])
            C = -h[2][2] // 2
            e = -200
            total = ordinary + (20 * e + 30) * C - (20 * e + 60) * comb(N, 2) - (5 * e + 30) * N
            require(total == Q(row["bar_Omega"]), "rank-two cubic targets", row)
            tally["rank-two marked cubic"] += 1
            continue
        if r == 2 and d == k - 1 and i == 2:
            other = rows[10, d, i]
            x, y = int(row["chi"]), int(other["chi"])
            ordinary = (-1) ** ((x - y) % 2) * Q(x, y) * Q(other["bar_Omega"])
            e = {5: -200, 3: -204, 2: -296}[k]
            jump = {5: 30 * e + 45, 3: 16 * e + 26, 2: 12 * e + 34}[k]
            require(Q(row["bar_Omega"]) == ordinary + N * jump, "two-point line", row)
            tally["rank-two line"] += 1
            continue
        if (k, r, d, i) == (3, 2, 1, 2):
            other = rows[10, d, i]
            x, y = int(row["chi"]), int(other["chi"])
            ordinary = (-1) ** ((x - y) % 2) * Q(x, y) * Q(other["bar_Omega"])
            C = h[1][2] - 202 * N
            total = ordinary + 6 * C - 4 * comb(N, 2) - Q(9, 2) * N
            require(total == Q(row["bar_Omega"]), "rank-two elliptic", row)
            tally["rank-two elliptic"] += 1
            continue
        if k == 5 and r == 2 and (d, i) in ((2, 2), (3, 1)):
            other = rows[10, d, i]
            x, y = int(row["chi"]), int(other["chi"])
            ordinary = (-1) ** ((x - y) % 2) * Q(x, y) * Q(other["bar_Omega"])
            C = -h[2][2] // 2
            pairs = comb(N, 2)
            T = h[2][3] - 198 * C - pairs
            delta = 10 * T - 6 * N * C if d == 2 else 15 * C - 18 * pairs - Q(21, 4) * N
            require(Q(row["bar_Omega"]) == ordinary + delta, "rank-two targets", row)
            tally["rank-two targets"] += 1
            continue
        if (k, r, d, i) == (2, 5, 5, 2):
            other = rows[10, d, i]
            x, y = int(row["chi"]), int(other["chi"])
            ordinary = (-1) ** ((x - y) % 2) * Q(x, y) * Q(other["bar_Omega"])
            # Euler weight per support dimension. Compute the graph
            # fibre from the dimensions and Euler characteristics, independently of
            # the explicit marked determinants in octic_five.
            e = -296
            z = s - 2
            q = width(2) - 1
            base = s * q
            free = e * ((s - 1) * q + base - s + 1)
            total = ordinary - N * x * (free + 2 * base + 2 * (s - 1) + 2 + z)
            require(total == Q(row["bar_Omega"]), "middle octic and rank ten", row, total)
            tally["middle degree five"] += 1
            continue
        if (k, r, d, i) == (2, 3, 3, 1):
            other = rows[10, d, i]
            x, y = int(row["chi"]), int(other["chi"])
            ordinary = (-1) ** ((x - y) % 2) * Q(x, y) * Q(other["bar_Omega"])
            total = ordinary - (2 * s - 3) * x * N
            require(total == Q(row["bar_Omega"]), "middle pencil and rank ten", row, total)
            tally["middle pencil"] += 1
            continue
        if k == 2 and i == 2 and d % 2 == 0:
            # At the two even complementary degrees the other rank
            # supplies the entire low factor, including its lost values.
            require((r, d) in ((3, 2), (4, 2), (5, 4), (6, 6)), "cover matrix", row)
            other = rows[10, d, i]
            x, y = int(row["chi"]), int(other["chi"])
            ordinary = (-1) ** ((x - y) % 2) * Q(x, y) * Q(other["bar_Omega"])
            a = r - d // 2
            # Dimension of the singular family plus one, then remove
            # the ordinary deformation parameters to recover the fibre.
            lost = 1 if r < 5 else 2
            dim = (3 + 2 + width(d // 2) - 1) + (x + 2 - 1 - 3 - lost) + 1
            base = 8 if a == 2 else 12
            total = ordinary + (-1) ** dim * (dim - base + 1) * (15 if a == 2 else 58)
            require(total == Q(row["bar_Omega"]), "even cover and rank ten", row, total)
            tally["cover matrices"] += 1
            continue
        elliptic = k == 3 and 3 * r - d == 8 and i == 2
        a = 2 if elliptic else i + 1
        b = r - a
        h0 = 2 if elliptic else 1
        require(d == k * b - h0, "matrix charge", row)
        x = int(row["chi"])
        if r == 10:
            require(k in (2, 3, 5) and i == 4 and a == b == 5, "primitive matrix charge", row)
            low = width(b) - b - 1
            e = {5: -200, 3: -204, 2: -296}[k]
            pts = inverse_points(-e, i + 1)
            ordinary = (
                (-1) ** (x + i + low)
                * x
                * sum((low - j) * h[1][j + 1] * pts[i - j] for j in range(i + 1))
            )
            if k == 2:
                # Before removing the one free point on the first graph
                # family, compute both losses at once from the line trace.
                w = width(4)
                combined = s * (w - 1) * (e + 2) + (s - 1) * (w - 2) * e
                ordinary += (-1) ** (x - 1 + s + w) * x * N * combined
        else:
            other = rows[10, d, i]
            y = int(other["chi"])
            ordinary = (-1) ** ((x - y) % 2) * Q(x, y) * Q(other["bar_Omega"])
        ground = 2 * (s - 4) if b == 1 else s + width(b) - b - 5
        if elliptic and b > 1:
            ground = width(b) - 2 * b
        dim = ground + x - i + 1 - 2 * int(elliptic)
        if b == 1:
            base, degree = comb(s, 2), 2 * (s - 2)
        else:
            t = width(b) if b < a else width(a) - h0
            base, degree = s * t, s + t - 2
        total = ordinary + (-1) ** dim * N * base * (dim - degree + 1)
        require(
            Q(row["bar_Omega"]) == total, "matrix dimension and ordinary coefficient", row, total
        )
        tally["elliptic matrices" if elliptic else "graph matrices"] += 1


def audit_quintic_charges(h, rows, tally):
    """Use only CSV values, including subtraction of earlier marked rows."""
    from coefficients import short_curves, small_conics, twisted_cubics
    from quintic_pairs import next_charged

    e = -200
    p = inverse_points(-e, 23)
    inv = inverse_points(e, 3)
    N = abs(h[1][1]) // 3

    def recover(r, d, i):
        # This helper is used only below the second positive pair.
        V = int(rows[r, d, 0]["chi"])
        row = rows[r, d, i]
        f = r + 2 - d
        u = (-1) ** (V - 1) * Q(row["bar_Omega"])
        if i >= f:
            require(d in (2, 3) and i - f <= 1, "too many earlier pair terms", row)
            u -= (
                (-1) ** d
                * N
                * (V - i - r)
                * sum((t + 1) * recover(r, d + 1, i - f - t) for t in range(i - f + 1))
            )
        else:
            require(row["cell"] not in ("Y", "G"), "source for marked subtraction", row)
        value = u / (V - i)
        require(value.denominator == 1, "degree projection", row, value)
        return value

    for r in range(5, 11):
        dual = [sum(inv[t - v] * recover(r, 2, v) for v in range(t + 1)) for t in range(3)]
        for d in range(1, 4 if r >= 6 else 3):
            V = int(rows[r, d, 0]["chi"])
            lo, hi = {
                1: (2 * r, 2 * r + 2 - int(r == 5)),
                2: (2 * r - 2, min(2 * r, 3 * r - 7)),
                3: (r - 1, r + 1),
            }[d]
            for i in range(lo, hi + 1):
                row = rows[r, d, i]
                q = int(row["chi"])
                require(q == V - i, "quintic width", row)
                if d == 1:
                    a = N * sum((j + 1) * p[i - j] for j in range(i + 1))
                else:
                    a = sum(p[i - j] * ideal_curve_factor(5, d, j, h, e) for j in range(i + 1))
                b = i - r - 2 + d
                one = N * sum((j + 1) * recover(r, d + 1, b - j) for j in range(b + 1))
                two = 0
                if d != 3:
                    t = i - 2 * r - 2 + 2 * d
                    two = sum(dual[j] * recover(r, d + 2, t - j) for j in range(t + 1))
                expect = (-1) ** (V - 1) * (q * a + (-1) ** d * (q - r) * one + (q - 2 * r) * two)
                require(
                    Q(row["bar_Omega"]) == expect, "quintic degree reconstruction", row, expect
                )
                if d == 3 and i <= r:
                    direct = next_charged(
                        r,
                        d,
                        i,
                        small_conics(5),
                        twisted_cubics(),
                        short_curves(5, 4),
                        short_curves(5, 2),
                    )
                    require(direct == expect, "quartic overlap", row)
                tally["quintic cross-sector checks"] += 1


def audit_pencil_poles(k, h, rows, tally):
    """Remove one ordinary point product from each square of a curve series."""
    from coefficients import intersection, point_degree, small_conics
    from marked_poles import projected

    e = -296 if k == 2 else -204
    N = abs(h[1][1]) // 2
    p = inverse_points(-e, 24)
    inv = inverse_points(e, 6)
    for r in range(8 if k == 2 else 7, 11):
        first = 2 * r - 4 if k == 2 else 2 * r + 2 - int(r == 7)
        last = first + (1 if k == 3 else 2 * r - 15)
        V = int(rows[r, 0, 0]["chi"])
        for i in range(first, last + 1):
            q = V - i
            row = rows[r, 0, i]
            b = i - r - 2
            total = q * p[i] + (q - r) * N * N * sum(
                p[b - j] * comb(j + 3, 3) for j in range(b + 1)
            )
            for d in range(2, k + 1):
                a = i - ({2: 2 * r - 4, 3: 3 * r - 6}[k] if d == k else 2 * r)
                if a < 0:
                    continue
                vals = []
                for j in range(a + 1):
                    source = rows[r, d, j]
                    require(source["cell"] not in ("Y", "G"), "pencil source", source)
                    u = int(source["chi"])
                    vals.append((-1) ** (u + j - 1) * Q(source["bar_Omega"]) / u)
                    require(vals[-1].denominator == 1, "ideal before pole", source)
                total += (q - d * r) * sum(
                    vals[v] * vals[w] * inv[a - v - w]
                    for v in range(a + 1)
                    for w in range(a + 1 - v)
                )
            expect = (-1) ** (V - 1) * total
            require(
                q == int(row["chi"]) and Q(row["bar_Omega"]) == expect,
                "pencil pole from two adjacent series",
                row,
                expect,
            )
            if i == first:
                old = projected(
                    k, r, i, point_degree, small_conics(k) if k == 3 else 0, intersection(k, k)
                )
                require(old == expect, "unmarked pencil overlap", row, old)
            tally["pencil pole checks"] += 1


def audit_octic_twos(h, rows, tally):
    """Recover the graph pole from the adjacent marked degree-three rows."""
    from branch_lines import graph_conics, incidence_series

    N = abs(h[1][1]) // 2
    C = graph_conics()[2]
    U = comb(N, 2) - N // 2
    p = inverse_points(296, 13)
    pencil = incidence_series(12)
    B = []
    for j in range(13):
        doubled = sum((s + 1) * (j - 4 - 2 * s) for s in range((j - 5) // 2 + 1))
        B.append(pencil[j] - max(0, j - 2) * C + U * comb(max(0, j - 1), 3) + 2 * N * doubled)
    V = int(rows[10, 2, 0]["chi"])
    for i in (11, 12):
        row = rows[10, 2, i]
        ordinary = sum(B[u] * p[i - u] for u in range(i + 1))
        higher = 0
        for j in range(i - 10):
            other = rows[10, 3, j]
            require(other["cell"] in ("F", "J"), "degree-three source", other)
            higher += Q(other["bar_Omega"]) * (i - 10 - j) / int(other["chi"])
        expect = (-1) ** (V - 1) * (V - i) * ordinary - N * (V - i - 10) * higher
        require(
            higher.denominator == 1 and Q(row["bar_Omega"]) == expect,
            "octic ribbon and cubic comparison",
            row,
            expect,
        )
        tally["octic degree-two checks"] += 1


def audit_sextic_charges(h, rows, tally):
    """Use independent degree-one, degree-two and degree-three entries."""
    from coefficients import intersection, point_degree, small_conics
    from sextic_pairs import projected

    e = -204
    p = inverse_points(-e, 23)
    inv = inverse_points(e, 4)
    N = abs(h[1][1]) // 2

    def plain(r, d, i):
        V = int(rows[r, d, 0]["chi"])
        row = rows[r, d, i]
        require(row["cell"] not in ("G", "Y"), "ordinary source", row)
        mass = (-1) ** (V - 1) * Q(row["bar_Omega"]) / (V - i)
        require(mass.denominator == 1, "ordinary sextic integral", row)
        return mass

    for r in range(7, 11):
        two = [plain(r, 2, i) for i in range(r - 2)]
        count = 3 + int(r >= 8)
        cubic = [plain(r, 3, i) for i in range(count)]
        dual = [sum(two[l] * inv[i - l] for l in range(i + 1)) for i in range(count)]
        # Subtract the graph and pencil at i=r-2 and, when needed,
        # the incidence with one extra mark at i=r-1.
        W = int(rows[r, 2, 0]["chi"])
        for a in range(1 + int(r >= 8)):
            f = r - 2 + a
            term = rows[r, 2, f]
            line = N * sum((j + 1) * cubic[a - j] for j in range(a + 1))
            value = (-1) ** (W - 1) * Q(term["bar_Omega"]) - (W - f - r) * line
            two.append(value / (W - f))
            require(two[-1].denominator == 1, "pencil subtraction", term)
        for d in (0, 1):
            V = int(rows[r, d, 0]["chi"])
            lo = 2 * r - 4 * d
            hi = lo + ({0: 1, 1: 0}[d] if r == 7 else 2 + d)
            for i in range(lo, hi + 1):
                row = rows[r, d, i]
                q = int(row["chi"])
                t = i - lo
                b = i - r - 2 + 2 * d
                if d:
                    a = N * sum((j + 1) * p[i - j] for j in range(i + 1))
                    y = N * sum((j + 1) * two[b - j] for j in range(b + 1))
                    z = sum(dual[j] * cubic[t - j] for j in range(t + 1))
                else:
                    a = p[i]
                    y = N * N * sum(comb(j + 3, 3) * p[b - j] for j in range(b + 1))
                    z = sum(dual[j] * two[t - j] for j in range(t + 1))
                pencils = cubic[0] ** 2 if not d and i == 3 * r - 6 else 0
                expect = (-1) ** (V - 1) * (
                    q * a + (q - r) * y + (q - 2 * r) * z + (q - 3 * r) * pencils
                )
                require(
                    q == V - i and Q(row["bar_Omega"]) == expect,
                    "sextic reconstruction",
                    row,
                    expect,
                )
                if not d and i == 2 * r:
                    old = projected(r, d, i, point_degree, small_conics(3), intersection(3, 3))
                    require(old == expect, "neutral overlap", row, old)
                tally["sextic degree checks"] += 1


def audit_neutral_twos(k, c, h, rows, tally):
    """Recover both degree-two factors from independent ordinary-sector rows."""
    from coefficients import point_degree
    from pair_projection import double_neutral

    e = {5: -200, 3: -204, 2: -296}[k]
    N = abs(h[1][1]) // ((2 * k + c) // 12 - 2)
    for r in range(5 if k == 5 else 7, 11):
        low = 2 * r + {5: 2, 3: 0, 2: -4}[k]
        high = low + (2 if k == 5 else int(k == 3 and r >= 8))
        p = inverse_points(-e, high + 1)
        V = int(rows[r, 0, 0]["chi"])
        W = int(rows[r, 2, 0]["chi"])
        ideal = []
        for u in range(high - low + 1):
            term = rows[r, 2, u]
            require(term["cell"] not in ("Y", "G"), "two-curve cross-check source", term)
            value = (-1) ** (W - 1) * Q(term["bar_Omega"]) / (W - u)
            require(value.denominator == 1, "ordinary degree two integral", term)
            ideal.append(value)
        for j in range(low, high + 1):
            row = rows[r, 0, j]
            q = int(row["chi"])
            b = j - r - 2
            # The second ideal excludes free points. Remove one point
            # product from the square of the first ideal series.
            two = ideal[0] ** 2
            if j == low + 1:
                two = 2 * ideal[0] * ideal[1] - e * two
            if j == low + 2:
                two = (
                    2 * ideal[0] * ideal[2]
                    + ideal[1] ** 2
                    - 2 * e * ideal[0] * ideal[1]
                    + (e * e - p[2]) * two
                )
            one = N**2 * sum(comb(u + 3, 3) * p[b - u] for u in range(b + 1))
            expect = (-1) ** (V - 1) * (q * p[j] + (q - r) * one + (q - 2 * r) * two)
            require(
                q == V - j and Q(row["bar_Omega"]) == expect,
                "neutral from degree two",
                row,
                expect,
            )
            if (k, r) == (2, 7):
                require(
                    double_neutral(k, r, j, point_degree) == expect, "split pencil overlap", row
                )
            tally["neutral degree-two checks"] += 1


def audit_long_lines(k, c, h, rows, tally):
    """Get the complete degree-two contribution from a different charge."""
    from charged_pairs import line as projected_line
    from coefficients import point_degree, small_conics

    e = {5: -200, 3: -204, 2: -296}[k]
    N = abs(h[1][1]) // ((2 * k + c) // 12 - 2)
    for r in range({5: 5, 3: 7, 2: 9}[k], 11):
        V = int(rows[r, 1, 0]["chi"])
        W = int(rows[r, 2, 0]["chi"])
        low = r + {5: 1, 3: 0, 2: -2}[k]
        high = 2 * r - {5: 1, 3: 5, 2: 7 - int(r == 10)}[k]
        ordinary = inverse_points(-e, high + 1)
        for _ in range(2):
            for j in range(1, high + 1):
                ordinary[j] += ordinary[j - 1]
        for i in range(low, high + 1):
            row = rows[r, 1, i]
            x = int(row["chi"])
            b = i - low
            target = 0
            for a in range(b + 1):
                other = rows[r, 2, a]
                require(other["cell"] not in ("Y", "G"), "missing ordinary degree two", other)
                target += Q(other["bar_Omega"]) * (b - a + 1) / (W - a)
            require(target.denominator == 1 and x == V - i, "degree-two integral", row)
            expect = N * ((-1) ** (V - 1) * x * ordinary[i] + (-1) ** (r + 1) * (x - r) * target)
            require(Q(row["bar_Omega"]) == expect, "degree-one from degree-two", row, expect)
            if b < 2:
                value = projected_line(k, r, i, point_degree, small_conics(k) if k != 2 else 0)
                require(value == expect, "degree-one overlap", row)
            tally["charged projection checks"] += 1


def audit_long_twos(k, c, h, rows, tally):
    """Reconstruct marked degree-three ideals from the neighbouring sector."""
    if k == 2:
        return
    from charged_pairs import degree_two
    from coefficients import intersection, point_degree, small_conics, twisted_cubics
    from pencil_marks import three_marks_check

    e = {5: -200, 3: -204}[k]
    N = abs(h[1][1]) // ((2 * k + c) // 12 - 2)
    for r in range(5 if k == 5 else 7, 11):
        V = int(rows[r, 2, 0]["chi"])
        W = int(rows[r, 3, 0]["chi"])
        low = r if k == 5 else r - 2
        high = 2 * r - 3 if k == 5 else (7 if r == 7 else r + 1)
        p = inverse_points(-e, high + 1)
        for i in range(low, high + 1):
            row = rows[r, 2, i]
            x = int(row["chi"])
            ordinary = sum(ideal_curve_factor(k, 2, a, h, e) * p[i - a] for a in range(i + 1))
            b = i - low
            target = 0
            for a in range(b + 1):
                other = rows[r, 3, a]
                require(other["cell"] not in ("Y", "G"), "missing ordinary degree three", other)
                target += Q(other["bar_Omega"]) * (b - a + 1) / (W - a)
            require(target.denominator == 1 and x == V - i, "degree-three integral", row)
            expect = (-1) ** (V - 1) * x * ordinary + N * (-1) ** (r + 1) * (x - r) * target
            require(Q(row["bar_Omega"]) == expect, "degree-two from degree-three", row, expect)
            if b < 2:
                pencil = intersection(k, k) + [three_marks_check(k, h[0][3])] if k == 3 else []
                value = degree_two(
                    k,
                    r,
                    i,
                    point_degree,
                    small_conics(k),
                    twisted_cubics() if k == 5 else 0,
                    pencil,
                )
                require(value == expect, "degree-two overlap", row)
            tally["degree-two projection checks"] += 1


def check_model(root, name, k, c, grade):
    path = root / name
    h = check_primitive(read(path / f"{name}_primitive_j{grade}.csv"), name, k, c, grade)
    rows = read(path / f"{name}.csv")
    sectors = read(path / f"{name}_coverage.csv")
    series = [(r, d) for r in range(1, 11) for d in range(k * r // 2 + 1)]
    require(len(sectors) == len(series), "sector count", name)
    offset, indices = 0, {}
    seen, tally = {}, Counter()
    genus, paired = {}, []
    supported = {}
    for (r, d), cov in zip(series, sectors):
        n = int(cov["computed"])
        first = Q(cov["first_E"])
        P = Q(r * d, 2) + Q(d * d, 2 * k * r) - first
        require(P.denominator == 1 and genus.setdefault(d, int(P)) == P, "genus threshold", cov)
        polar = ceil(-exponent(k, c, r, d, 0))
        require(0 < n <= polar, "prefix length", cov)
        part = rows[offset : offset + n]
        offset += n
        nz = good = 0
        conditional, marked = [], []
        for j, row in enumerate(part):
            z = int(row["Omega"])
            q = exponent(k, c, r, d, j)
            E = q + Q(k * r**3 + c * r, 24)
            charge = Q(k * r * r, 2) - d
            chi = Q(k * r**3, 6) + Q(c * r, 12) - Q(r * d, 2) + Q(d * d, 2 * k * r) - E
            require(q < 0 and chi.denominator == 1, "lattice", row)
            correction = cover_sum(row, k, c, indices)
            match(
                row,
                X=name,
                r=r,
                d=d,
                mu=-d % (k * r),
                conjugate=d,
                j=j,
                E=E,
                q_power=q,
                qhat0=-q,
                q1=charge,
                chi=chi,
                Omega=z,
                multicover=correction,
                bar_Omega=z + correction,
            )
            indices[r, d, j] = z
            if r == 1:
                require(z == h[d][j], "rank-one overlap", row)
            require((row["cell"] == "Z") == (E < first), "bound", row)
            require(E >= first or (z == 0 and correction == 0), "zero", row)
            i = j - floor(first)
            if i >= 0:
                supported[r, d, i] = row
            if row["cell"] in ("M", "V", "G"):
                paired.append((r, d, i, z + correction))
            if row["cell"] in ("Q", "H", "J", "Y", "G", "V"):
                marked.append(str(j))
            cond = row["scope"].startswith("conditional")
            if cond:
                conditional.append(str(j))
            if z + correction:
                nz += 1
                good += int(not cond)
        require(r == 1 or nz > 0, "no supported term", cov)
        available = nz if r > 1 else sum(bool(x) for x in h[d])
        if r == 1:
            good = available
        match(
            cov,
            X=name,
            r=r,
            d=d,
            mu=-d % (k * r),
            last_E=part[-1]["E"],
            last_j=n - 1,
            zeros=n - nz,
            nonzero_polar=nz,
            all_polar=polar,
            uncomputed=polar - n,
            first_uncomputed_j=n if n < polar else "",
            first_supported_j=floor(first),
            last_available_j=n - 1 if r > 1 else grade,
            nonzero_available=available,
            needed_for_three=max(0, 3 - available),
            three_terms="yes" if available >= 3 else "short",
            nonzero_without_extra_assumptions=good,
            three_without_extra_assumptions="yes" if good >= 3 else "short",
            qualified_grades=" ".join(conditional),
            marked_incidence_grades=" ".join(marked),
        )
        require(cov["reason"] and cov["section_test"], "missing reason", cov)
        if n < polar:
            info = cov["reason"].split(" / ", 2)
            require(
                len(info) == 3 and all(info) and info[0] == f"i={n - floor(first)}",
                "first open loss",
                cov,
            )
            require("outside the tested window" not in info[2], "missing test", cov)
        else:
            require(
                cov["reason"] == ("primitive expansion" if r == 1 else "end of polar window"),
                "complete sector",
                cov,
            )
        require(good >= 3, "fewer than three nonzero terms without extra hypotheses", cov)
        if d == 0 and r == 3:
            require(n > k, "neutral cubic missing", cov)
        if (k, r, d) == (2, 7, 0):
            require(n >= 11, "octic graph and pencil grade", cov)
        if d == 0 and (k, r) in ((3, 4), (2, 4), (2, 5), (2, 6)):
            require(
                n >= {(3, 4): 7, (2, 4): 6, (2, 5): 7, (2, 6): 9}[k, r],
                "neutral interval missing",
                cov,
            )
        if not d and r >= {5: 4, 3: 6, 2: 9}[k]:
            top = 10 if (k, r) == (3, 6) else 2 * r + {5: 1, 3: -1, 2: -5}[k]
            require(n > top, "longer neutral prefix", cov)
            from coefficients import point_degree
            from pair_projection import neutral as project

            for j in (r + 2, r + 3):
                require(
                    project(k, r, j, point_degree) == Q(part[j]["bar_Omega"]),
                    "graph projections and the direct jump counts",
                    part[j],
                )
        # Regression floors for the refined minimal-equation test.
        if k in (3, 5) and r == 10 and d == 5 * k:
            require(n > floor(first) + 6, "sixth loss at rank ten", cov)
        if k in (3, 5) and d == 4 * k and r >= 8:
            require(n > floor(first) + 5, "fifth loss in degree four times k", cov)
        if (k, r) == (5, 10) and d in (19, 23):
            require(n > floor(first) + 4, "fourth loss from minimality", cov)
        audit_factors(name, k, c, r, d, h, first, part, seen, tally)
    require(offset == len(rows), "extra rows", name)
    from check_rank_two import audit

    audit(
        name,
        k,
        c,
        h,
        rows,
        indices,
        read(path / f"{name}_rank2_constraint.csv"),
        exponent,
        cover_sum,
    )
    audit_two_sides(k, c, h, genus, seen, paired, tally)
    audit_matrices(k, c, h, supported, tally)
    if k == 5:
        audit_quintic_charges(h, supported, tally)
    if k == 3:
        audit_sextic_charges(h, supported, tally)
    if k == 2:
        audit_octic_twos(h, supported, tally)
    if k in (2, 3):
        audit_pencil_poles(k, h, supported, tally)
    audit_neutral_twos(k, c, h, supported, tally)
    audit_long_lines(k, c, h, supported, tally)
    audit_long_twos(k, c, h, supported, tally)
    print(name, dict(tally))
    print(
        name,
        len(series),
        "sectors verified.",
        dict(sorted(Counter(row["cell"] for row in rows).items())),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", required=True, type=Path)
    parser.add_argument("--grade", default=1000, type=int)
    args = parser.parse_args()
    from five_points import point_five, rank

    # Subtracting the first pivot can create or remove a later pivot.
    require(
        rank([[1, 1], [1, 1]]) == 1 and rank([[1, 1], [1, 0]]) == 2, "rank after a pivot update"
    )
    require(point_five(), "five-point tangent dimensions")
    from line_ideals import DEPTH, edge_check
    from low_rank import check_fibre_relations

    require(check_fibre_relations(), "rank-two projection relations")
    checked = sum(edge_check(edge) for edge in DEPTH)
    print(checked, "fixed curve ideal signs checked.")
    from charged_pairs import verify_leg

    print(verify_leg(22), "one-leg partitions at length 22 by nested layers.")
    print(neutral_normal_checks(), "neutral divisor and direction tests.")
    print(octic_pencil_checks(), "octic pencil specializations and the skew determinant checked.")
    print(split_contact_checks(), "polynomial commutator entries at split contacts.")
    from itertools import product

    from graph_two import check_potential, point_actions

    require(check_potential() == 192, "line-sheaf trace derivatives")
    local = 0
    for p in (2, 3, 5):
        counts = point_actions(p)
        # Nonzero commuting nilpotents select one common kernel line.
        # There are p choices for Z, p^2-1 normal action pairs on that
        # line and p^3 pairs of images with one linear constraint.
        unit = (p + 1) * (p * p - 1) * p**3
        require(
            counts == (p**4, (p * p - 1) * p**4, (p - 1) * unit, unit),
            "two-point actions",
            p,
            counts,
        )
        local += sum(counts)
    print(local, "two-point actions and 192 trace derivatives checked.")
    from quintic_flags import miss_checks, net_rank, plane_pairings

    require(plane_pairings() == 156, "plane residual pairings and local signs")
    require(miss_checks() == 583, "residual line pairings and local multiplicities")
    require(net_rank() == (26, 4), "common factor modulo the hyperplane")
    from six_marks import compare
    from two_marks import incidence, trace_polynomial

    require(compare() == 252, "mixed length pairs")
    print(compare(), "pairs of rectangular commuting blocks through length six.")
    checks = sum(incidence(a, b) for a, b in product(range(3, 6), range(5, 8)))
    print(checks, "two-mark multiplicity checks and", trace_polynomial(), "trace monomials.")
    from line_marks import tangent_cones

    print(tangent_cones(), "graded dimension checks for repeated and split marks.")
    from octic_five import ribbon_chart, vertical_chart

    require(vertical_chart() + ribbon_chart() == 15, "octic local charts")
    print("All 15 polynomial identities for the octic double fibre and ribbon hold.")
    from branch_lines import graph_conics, strata
    from pencil_marks import pencil_euler, primitive_unit

    w = (2, 31, 537, 7133, 117913)
    require(graph_conics() == graph_conics(w[:4]), "conic excess")
    require(strata() == strata(w[:4]), "branch root profile")
    for k in (5, 3, 2):
        require(primitive_unit(k) == primitive_unit(k, w), "primitive marks", k)
        for n in range(6 if k == 2 else 4):
            require(pencil_euler(k, n) == pencil_euler(k, n, w), "pencil torus weights", k, n)
    print("Pencil, branch and conic integrals reproduced at independent weights.")
    for name, (k, c) in PARAMETERS.items():
        check_model(args.data, name, k, c, args.grade)
    from coverage_report import first_terms

    preview = first_terms(args.data, args.grade)
    if args.grade == 1000:
        page = Path(__file__).with_name("FIRST_TERMS.md")
        require(page.read_text(encoding="utf-8") == preview, "first three terms report")
    print(
        "All 300 sectors have three consecutive nonzero terms, with powers and multicovers checked."
    )
    from check_tables import check as check_tables

    mentions, unique = check_tables(args.data)
    print(mentions, "documented results matched", unique, "distinct MSW coefficients.")
    with TemporaryDirectory() as folder:
        # Generate in a new process, using no installed packages or input files.
        subprocess.run(
            [
                sys.executable,
                "-B",
                "-S",
                str(Path(__file__).resolve().with_name("build.py")),
                "--grade",
                str(args.grade),
                "--output",
                folder,
            ],
            cwd=folder,
            check=True,
        )
        files = sorted(Path(folder).glob("*/*.csv"))
        require(len(files) == 12, "file count")
        for path in files:
            expected = args.data / path.relative_to(folder)
            require(filecmp.cmp(expected, path, shallow=False), "export mismatch", expected)
    print("All twelve CSV files reproduced byte for byte.")


if __name__ == "__main__":
    main()
