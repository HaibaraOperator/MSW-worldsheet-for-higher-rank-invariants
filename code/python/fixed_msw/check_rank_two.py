"""Independent Rankin-Cohen and class-number checks on the rank-two relation."""

from collections import defaultdict
from fractions import Fraction as Q
from math import ceil, comb, floor, gcd, isqrt

from five_points import rank


def require(ok, *where):
    if not ok:
        raise ArithmeticError(where)


def bracket_matrix(k, c):
    """Use Rankin-Cohen brackets and one larger denominator than rank_two.py."""
    N = 8 * k + 2 * c + 24 * (k // 4 + 1)
    n = ceil(Q(N, 24))

    def prod(a, b):
        return [sum(a[j] * b[i - j] for j in range(i + 1)) for i in range(n + 1)]

    def e(w):
        return [1] + [
            (240 if w == 4 else -504) * sum(i ** (w - 1) for i in range(1, j + 1) if not j % i)
            for j in range(1, n + 1)
        ]

    def eta(power):
        out = [1] + [0] * n
        for m in range(1, n + 1):
            for _ in range(abs(power)):
                if power > 0:
                    for j in range(n, m - 1, -1):
                        out[j] -= out[j - m]
                else:
                    for j in range(m, n + 1):
                        out[j] += out[j - m]
        return out

    def choose(x, j):
        r = Q(1)
        for b in range(j):
            r = r * (x - b) / (b + 1)
        return r

    e4, e6, disc, den = e(4), e(6), eta(24), eta(-N)
    columns = []
    for i in range(k + 1):
        beta = N // 2 - 2 - 2 * i
        b = (beta // 2) % 2
        # Triangular scalar basis, with Delta instead of high powers of E6.
        for t in range((beta - 6 * b) // 12 + 1):
            a = (beta - 6 * b - 12 * t) // 4
            scalar = [1] + [0] * n
            for f in [e4] * a + [e6] * b + [disc] * t:
                scalar = prod(scalar, f)
            scalar = [0] * t + scalar[: n + 1 - t]
            column = {}
            factors = [
                (-1) ** j * choose(Q(1, 2) + i - 1, i - j) * comb(beta + i - 1, j)
                for j in range(i + 1)
            ]
            for d in range(k + 1):
                p = Q(d * d, 4 * k)
                v = [Q(0)] * (n + 1)
                for r in range(-n - 1, n + 2):
                    y = 2 * k * r + d
                    u = Q(y * y, 4 * k)
                    offset = int(u - p)
                    for m in range(n + 1 - offset):
                        v[m + offset] += scalar[m] * sum(
                            f * u**j * m ** (i - j) for j, f in enumerate(factors)
                        )
                for j, x in enumerate(prod(v, den)):
                    power = p - Q(N, 24) + j
                    if power < 0:
                        grade = floor(p) + j - k // 4 - 1
                        column[d, grade] = x
            columns.append(column)
    return {key: [col[key] for col in columns] for key in columns[0]}


def check_weights(k, c, w):
    # Eliminate the forbidden auxiliary grades, keeping them available to
    # absorb linear combinations of the physical principal rows.
    mat = bracket_matrix(k, c)
    aux = [v for (_, j), v in mat.items() if j < 0]
    size = len(mat[0, 0])
    require(set(w) == {a for a in mat if a[1] >= 0} and size == len(mat) - 1, "principal slots")
    require(rank(mat.values()) == size and rank(aux) == len(aux), "bracket dimension", k)
    linear = [sum(a * mat[key][i] for key, a in w.items()) for i in range(size)]
    require(rank(aux + [linear]) == len(aux), "constraint on bracket columns", k)
    require(
        gcd(*w.values()) == 1 and w[0, max(j for d, j in w if d == 0)] > 0,
        "primitive constraint",
        k,
    )


def class_numbers(bound):
    """Enumerate both signs of b and identify the boundary only once."""
    H = [Q(0)] * (bound + 1)
    H[0] = Q(-1, 12)
    for a in range(1, isqrt(bound // 3) + 1):
        for b in range(-a + 1, a + 1):
            for c in range(a, (bound + b * b) // (4 * a) + 1):
                if c == a and b < 0:
                    continue
                H[4 * a * c - b * b] += (
                    Q(1, 3) if a == b == c else Q(1, 2) if a == c and b == 0 else Q(1)
                )
    # Kronecker-Hurwitz sums include both endpoints and H(0).
    for n in range(1, bound // 4 + 1):
        m = isqrt(4 * n)
        left = sum(H[4 * n - t * t] for t in range(-m, m + 1))
        right = sum(2 * d - min(d, n // d) for d in range(1, n + 1) if n % d == 0)
        require(left == right, "class number sum", n)
    return H


def particular(k, c, h, exponent):
    """Contract directly at fractional q powers, before shifting to grades."""
    floor1 = exponent(k, c, 1, 0, 0)
    H = class_numbers(ceil(-8 * k * floor1))
    out = {}
    for d in range(k + 1):
        bottom = exponent(k, c, 2, d, 0)
        for j in range(ceil(-bottom)):
            out[d, j] = Q(0)
        mu = d + k  # conjugate to k-d
        for a in range(k):
            for b in range(k):
                if (a + b - mu) % k:
                    continue
                residue = mu - 2 * b
                x, y = min(a, k - a), min(b, k - b)
                base = exponent(k, c, 1, x, 0) + exponent(k, c, 1, y, 0)
                # First the small rescaling of tau with the roots-of-unity
                # filter, then the k-fold rescaling if the residue lifts.
                terms = defaultdict(Q)
                for D, v in enumerate(H):
                    if (D + residue**2) % (4 * k) == 0:
                        terms[Q(D, 4 * k)] += v / 2
                    if not residue % k and not (D + (residue // k) ** 2) % 4:
                        terms[Q(k * D, 4)] += k * v / 2
                for power, v in terms.items():
                    for i in range(ceil(-base - power)):
                        for j in range(ceil(-base - power - i)):
                            grade = base + power + i + j - bottom
                            require(grade.denominator == 1, "fractional grade", k, d, grade)
                            out[d, int(grade)] += (-1) ** mu * v * h[x][i] * h[y][j]
    return out


def audit(name, k, c, h, records, indices, rows, exponent, cover_sum):
    weights = {(int(r["d"]), int(r["j"])): int(r["weight"]) for r in rows}
    require(len(weights) == len(rows), "duplicate entry", name)
    check_weights(k, c, weights)
    anomaly = particular(k, c, h, exponent)
    direct = {(int(r["d"]), int(r["j"])): Q(r["bar_Omega"]) for r in records if r["r"] == "2"}
    rhs = sum(weights[key] * v for key, v in anomaly.items())
    remainder = rhs - sum(weights[key] * v for key, v in direct.items())
    lost = [key for key, w in weights.items() if key not in direct and w]
    if not lost:
        require(remainder == 0, "inconsistent principal part", name)
    for row in rows:
        d, j = int(row["d"]), int(row["j"])
        q = exponent(k, c, 2, d, j)
        require(
            row["X"] == name and int(row["r"]) == 2 and Q(row["q_power"]) == q,
            "rank-two slot",
            row,
        )
        require(
            Q(row["relation_rhs"]) == rhs
            and Q(row["unfixed_rhs"]) == remainder
            and Q(row["anomaly_part"]) == anomaly[d, j],
            "modular anomaly",
            row,
        )
        flux = 2 * k - d
        chi = Q(c, 12) - q + Q(flux * flux, 4 * k)
        require(chi.denominator == 1, "Euler characteristic", row)
        corr = cover_sum(dict(row, q1=flux, chi=int(chi)), k, c, indices)
        require(Q(row["multicover"]) == corr, "constraint cover", row)
        require(row["bar_Omega_direct"] == str(direct.get((d, j), "")), "direct entry", row)
        if lost == [(d, j)]:
            rat = Q(row["bar_Omega_modular"])
            require(
                rat == int(row["Omega_modular"]) + corr
                and weights[d, j] * rat == remainder
                and row["status"] == "conditional on rank-two modular anomaly",
                "modular prediction",
                row,
            )
        else:
            status = "direct" if (d, j) in direct else "underdetermined"
            require(
                row["status"] == status and row["bar_Omega_modular"] == row["Omega_modular"] == "",
                "unexpected prediction",
                row,
            )
    print(
        name,
        len(rows),
        "rank-two slots checked by brackets and class numbers.",
        max(len(lost) - 1, 0),
        "remaining parameters.",
    )
