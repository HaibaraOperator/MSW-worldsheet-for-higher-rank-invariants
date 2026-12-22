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
