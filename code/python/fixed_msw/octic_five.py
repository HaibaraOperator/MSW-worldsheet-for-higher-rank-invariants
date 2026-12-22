"""Degree five on the double octic. Exact local identities for two marks.

No geometric data are read. The sheet coordinate is normalized so that
the graph is z=0. Near a vertical length-two algebra z*z=u+v*z.
"""

from functools import cache

from geometry import MODELS, P, lines, m, sign, support


class Polynomial(dict):
    """Sparse integral polynomial, with tuples of variable indices as keys."""

    def __add__(self, other):
        out = Polynomial(self)
        for t, k in other.items():
            value = out.get(t, 0) + k
            if value:
                out[t] = value
            elif t in out:
                del out[t]
        return out

    def __neg__(self):
        return Polynomial({t: -k for t, k in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        out = Polynomial()
        for s, c in self.items():
            for t, k in other.items():
                key = tuple(sorted(s + t))
                out[key] = out.get(key, 0) + c * k
        return Polynomial({t: k for t, k in out.items() if k})


def symbols(n):
    return [Polynomial({(i,): 1}) for i in range(n)]


@cache
def vertical_chart():
    """Reduce all four syzygies, including when either branch coefficient
    vanishes. Scale the three entries a,b,z' by the same local unit.
    """
    x, y, j, l, a, b, h, k, c, D, G, v = symbols(12)
    one = Polynomial({(): 1})
    zero = Polynomial()
    u = a * x + b * y

    def times(f, g):
        return (f[0] * g[0] + u * f[1] * g[1], f[0] * g[1] + f[1] * g[0] + v * f[1] * g[1])

    def add(f, g):
        return f[0] + g[0], f[1] + g[1]

    def sub(f, g):
        return f[0] - g[0], f[1] - g[1]

    X, Y, A, B = (x, j), (y, l), (a, h), (b, k)
    Z = (zero, one)
    Zp = (a * j + b * l + h * x + k * y - v, one + h * j + k * l)
    r = a * D + b * c
    gamma = (r, G)
    beta = (y * G + l * r - v * c, l * G + c)
    f = (x * G + j * r - v * D, j * G + D)
    q = x * c - y * D
    actual = [
        sub(times(Z, Zp), add(times(X, A), times(Y, B))),
        sub(times(Y, gamma), times(Z, beta)),
        sub(times(X, gamma), times(Z, f)),
        sub(times(X, beta), times(Y, f)),
        sub(add(times(A, f), times(B, beta)), times(Zp, gamma)),
    ]
    expected = [
        (zero, zero),
        (-a * q, zero),
        (b * q, zero),
        ((a * j + b * l - v) * q, q),
        ((a * k - h * b) * q, zero),
    ]
    if actual != expected:
        raise ArithmeticError("Two-mark elimination")
    return len(actual) * 2


@cache
def ribbon_chart():
    """Check all four syzygies of two skew lines and their flat ribbon."""
    A, B, a, b, c = symbols(5)
    delta = b * b - a * c
    x = B * a - A * b
    y = B * b - A * c
    P = x * x - delta * A * A
    Q = x * y - delta * A * B
    U = y * y - delta * B * B
    L = x * B - y * A
    if (P, Q, U) != (L * a, L * b, L * c):
        raise ArithmeticError("Degenerating net")
    if y * a - x * b != delta * A or y * b - x * c != delta * B:
        raise ArithmeticError("Ribbon deformations")
    return 5


def check_degree(r):
    if r not in range(6, 11):
        raise ValueError(r)
    if vertical_chart() != 10 or ribbon_chart() != 5:
        raise ArithmeticError("Chart checks")

    def plane(n):
        return n * (n - 3) // 2

    goals = [P(2, 5) - i for i in range(3)]
    if goals != [7, 6, 5] or [plane(5 - q) + plane(q) + 4 * q for q in range(3)] != [5, 5, 7]:
        raise ArithmeticError("Degree-five filtration")
    # Euler characteristic of the residual line determines its twist.
    for p0, twists in ((-1, [-2, -1, 0]), (-2, [-4, -3, -2])):
        if [2 * p0 + 8 - t - 1 for t in goals] != twists:
            raise ArithmeticError("Residual line")
    if any(2 * P(2, j) >= r * j for j in range(1, 6)):
        raise ArithmeticError("Ordinary embedding")
    V = support(2, r, 5)
    s = m(2, 1)
    g = s - 2 - 1 + (m(2, 2) - s - 1)
    u = s - 1 + (m(2, 2) - 3 - (s - 2) - 1)
    n = g + V - 1
    # Ground, first loss, coprime pair, and skew/ribbon dimensions.
    U = u + V - 2
    T = s + (m(2, 2) - s) - 2 + V - 3
    L = 8 + 3 - 5 + V - 3
    if U != n or T != n or L != n - 2:
        raise ArithmeticError("CM dimensions")
    # One mark on the moved curve, or two on the ground curve.
    if (
        U + 2 + 1 - 4 + 1 != T
        or U + 2 + 1 - 6 + 1 != L
        or n + 4 + 1 - 4 + 1 != U + 2
        or n + 4 + 1 - 8 + 1 != L
    ):
        raise ArithmeticError("Smoothing dimensions")
    return n


def excess(r):
    n = check_degree(r)
    e = MODELS[2][2]
    # Ground: two marks killing the unit, one, or neither.
    ground = 2 * 3 * 2 + (2 * (e + 4 - 4) - 4 + 4) + (4 - 2)
    # First loss: points on the intersection and the residual graph.
    intersection = (6 - 2) * 3 * e - 2 * e
    graph = 2 * 5 + 2 * 3 * (5 - 2) - 4 - 4 + 4 * 3
    # A disjoint complete intersection, and unordered transversals.
    disjoint = 2
    skew = 2 * 2 // 2
    return (
        sign(n - (support(2, r, 5) - 1))
        * lines(2)
        * (ground + intersection + graph + disjoint + skew)
    )


@cache
def vertical_cubic():
    """Rank three. Check the two relations of a marked dual ideal
    before and after elimination over a length-two fibre algebra.
    """
    x, y, j, l, rho, g, a, b = symbols(8)
    one = Polynomial({(): 1})
    zero = Polynomial()
    u = (zero, one)
    v = (rho, one)

    def mul(f, h):
        return (f[0] * h[0] + x * f[1] * h[1], f[0] * h[1] + f[1] * h[0] + (j - rho) * f[1] * h[1])

    beta = (a - (j - rho) * g, g)
    A = (x * g, a)
    B = (-y * g - l * a - j * b, b)
    if mul(u, v) != (x, j) or mul(u, beta) != A:
        raise ArithmeticError("Local coordinates on the double cover")
    first, second = mul((y, l), beta), mul(v, B)
    q = (y - rho * l) * (a - j * g) + (x - rho * j) * (b + l * g)
    if first[0] + second[0] != q or first[1] + second[1] != zero:
        raise ArithmeticError("Vertical cubic relation")
    return True


def marked_cubic():
    """Rank three, degree one, loss two. Check the independent resolution
    and Schubert incidence count in the complementary degree-five series.
    """
    from fractions import Fraction
    from math import comb

    from bounds import primitive_bound

    k, r, D = 2, 3, 5
    s, e = m(k, 1), MODELS[k][2]
    n = support(k, r, 1) - 1
    lim = (r - 1) * (Fraction(D, r) - Fraction(k, 2))
    if not 1 < lim < 2 or [
        support(k, r, D) - 2 - m(k, r - 1) + (r - 1) * j - P(k, j) - primitive_bound(k, 1 - j)
        for j in range(2)
    ] != [-2, -1]:
        raise ArithmeticError("Proper octic section")
    if check_degree(10) <= 0 or not vertical_cubic():
        raise ArithmeticError("Graph and pair checks")
    # The rows of the resolution span a four-plane of alternating forms.
    # Require it to contain the form with radical the projected line.
    wedge = comb(s, 2)
    dim = (s - 1) * (wedge - s)
    ext_defect = 1 - (4 - 4 * 2 + 3)
    if dim + ext_defect != s * (wedge - s) or ext_defect != 2:
        raise ArithmeticError("Alternating resolution incidence")
    # At twist 2 the four generators contribute 16, lose four linear
    # syzygies and two graph restrictions. In the two proper cases the
    # maps into the plane torsion have dimensions 3 and 1.
    W = 4 * s - 4 - 2
    s1 = W - (s - 1)
    s0 = W - (s - 1 - 2)
    q = m(k, 2) - 3
    if (
        dim + W - 1 != n
        or W != support(k, r, D) - 2
        or s1 != q
        or s0 != m(k, 2) - 1
        or (1 + 2 + s1 - 1, 1 + 2 + s0 - 1) != (9, 11)
    ):
        raise ArithmeticError("Proper lift dimensions")
    extra = 2 * W + 2 * (s - 1) * s1 + (s - 2) * (s - 3) * s0
    z = s - 2
    rank = 2 * q - z
    if (
        2 * (s - 2) + rank - 1 != n
        or 1 + 2 * (s - 3) + rank != n
        or n + 5 - 6 + 1 != dim + W - 1
        or n + 3 - 4 + 1 != n
    ):
        raise ArithmeticError("Marked germ dimensions")
    # beta=0, beta nonzero away from the conjugate locus, beta nonzero
    # on that locus. At the latter each of the two equations is aH=0.
    A, B = comb(s - 1, 2), comb(s, 2)
    marked = A * rank * e + (B * (rank - 1) - A) * e + 2 * (A * rank + (B - A) * rank)
    # Off the conjugate graph: when both linear entries vanish the
    # quadrics lose two degrees of freedom, otherwise one.
    if marked != A * rank * e + (A * (rank - 2) + (B - A) * (rank - 1)) * e + 2 * B * rank:
        raise ArithmeticError("Blowup fibres")
    restore = 2 * comb(z, 2) + (s - 2)
    coprime = 2 * (A - comb(z, 2))
    return sign(n) * lines(k) * (marked + restore + coprime + extra)


@cache
def low_vertical_pair():
    """Rank five. The unit on the canonical side has value 1.
    Write u^2=x+(j-rho)u. Compare the remaining two coefficients.
    """
    x, j, rho, p, q, A, B, R, S, d = symbols(10)
    f1 = j * R + d * S
    f0 = A * q + B * p + (j - rho) * (B * q - f1)
    if (
        A * p + x * B * q - x * f1 != p * A + x * (q * B - j * R - d * S)
        or A * q + B * p + (j - rho) * B * q - f0 - (j - rho) * f1
    ):
        raise ArithmeticError("Vertical graph pair, canonical chart")
    # At distinct mixed marks l cuts the first projected point.
    # Lift A on its graph by l times a cubic. On the other graph the
    # obstruction is read after division by the first graph equation.
    l, u, c, Z, H, F, f, g, t, h, Y = symbols(11)
    value = l * Z - u * c
    displaced = (H + t * F) * value - t * f * Z + Y * f * g
    ideal = (H + t * F) * (-u * c) + ((H + t * F) * l - t * f) * Z + Y * f * g
    if displaced != ideal:
        raise ArithmeticError("Moving support")
    if F * value - l * F * Z != -u * F * c:
        raise ArithmeticError("Mixed evaluation")
    # In the split chart eliminate any cross term t*s*h with one
    # nonzero gradient and one freely variable gradient.
    s, t, h, L1, L2, L3, d1, d2, d3, z1, z2, z3, C1, C2, C3 = symbols(15)

    def det(p):
        return L1 * (d2 * z3 - d3 * z2) + p * (d3 * z1 - d1 * z3) + L3 * (d1 * z2 - d2 * z1)

    source = det(L2) + t * L2 + s * (C1 * z1 + C2 * z2 + C3 * z3) + t * s * h
    dest = (
        det(L2 + s * h)
        + t * (L2 + s * h)
        + s * ((C1 - h * d3) * z1 + C2 * z2 + (C3 + h * d1) * z3)
    )
    if source != dest:
        raise ArithmeticError("Mixed reverse directions")
    return True


def marked_middle_five():
    """Rank and degree both five. Count actual marked determinant fibres
    and the additional CM targets. No primitive-series input is needed.
    """
    from math import comb

    from bounds import middle

    k = 2
    r = D = 5
    if not middle(k, r, D, 2) or not low_vertical_pair() or check_degree(10) <= 0:
        raise ArithmeticError("Middle degree-five evaluation")
    if any(2 * P(k, t) >= r * t for t in range(1, D + 1)):
        raise ArithmeticError("Embedding on the quintic support")
    s, e = m(k, 1), MODELS[k][2]
    z = s - 2
    W = support(k, r, D) - 2
    torsion = m(k, 3) - m(k, 2) - 4
    h = m(k, 2) - 3 - z
    n = (z - 1) + (m(k, 2) - s - 1) + W + 1
    if r * (m(k, r - 1) - 2) <= (r - 1) * W or r * (m(k, 2) - m(k, 1)) >= W:
        raise ArithmeticError("Boundary slopes")
    # First target. Ordinary and conjugate mark, before deleting
    # determinants. The second column is generated everywhere.
    J = m(k, 4) - 5 + m(k, 3) - m(k, 2)
    if J != W + 1 or (s - 1) + (h - 1) + (J - 1) != n:
        raise ArithmeticError("First target")
    zero = (s - 1) * h * e
    nonzero = (s * h - s + 1) * e
    conjugate = 2 * s * h
    gross = (J - 1) * (zero + nonzero + conjugate)
    # After the zero determinants only the punctual restoration and
    # one new direction over the complement of the line remain.
    ground = z * torsion
    restore = ground * (2 + (s - 3))
    # Coprime target and the two-line resolution.
    new = m(k, 4) + m(k, 3) - 6 - m(k, 2)
    coprime = 2 * ((s - 1) * new - z * torsion)
    skew_rank = 4 * m(k, 3) - 4 * m(k, 2) + m(k, 1) - 4
    skew = 2 * skew_rank + z * (s - 3) * (skew_rank - torsion)
    if (
        new != W
        or 1 + (s - 2) + h + (new - 1) != n
        or skew_rank != W
        or skew_rank - torsion != m(k, 4) - 2
        or (s - 1) * (comb(s, 2) - s) + skew_rank - 1 != n - 2
    ):
        raise ArithmeticError("Additional targets")
    # One mark on the moved curve and two on the ground curve.
    for marks, rank, dim in ((1, 4, n), (1, 6, n - 2), (2, 4, n + 2), (2, 8, n - 2)):
        if n + 2 * marks + 1 - rank + 1 != dim:
            raise ArithmeticError("Transverse pairing")
    return sign(n) * lines(k) * (gross + restore + coprime + skew)
