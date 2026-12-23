"""Fixed-locus computations for the length-five point potential.

For weights (+1,-1,0) the third matrix pairs with the commutator of
the first two. Check its Jacobian at each representative in the notes.
All pairs below list (source, target) in a five-dimensional basis.
"""

from fractions import Fraction
from functools import cache
from itertools import product


def rank(columns):
    pivots = {}
    for col in columns:
        v = list(map(Fraction, col))
        for j in range(len(v)):
            # Use the current entry after every reduction.
            a = v[j]
            if not a:
                continue
            if j not in pivots:
                pivots[j] = [x / a for x in v]
                break
            v = [x - a * y for x, y in zip(v, pivots[j])]
    return len(pivots)


def arrows(weights, d):
    return [(i, j) for i, j in product(range(5), repeat=2) if weights[j] - weights[i] == d]


def comm(A, B):
    return [
        sum(((i, m) in A) * ((m, j) in B) - ((i, m) in B) * ((m, j) in A) for m in range(5))
        for i, j in product(range(5), repeat=2)
    ]


def fixed_dimension(weights, X, Y):
    plus = arrows(weights, 1)
    minus = arrows(weights, -1)
    if not set(X) <= set(plus) or not set(Y) <= set(minus) or any(comm(X, Y)):
        raise ArithmeticError("Invalid fixed pair")
    columns = [comm([e], Y) for e in plus] + [comm(X, [e]) for e in minus]
    return len(columns) - rank(columns)


def triangle_free(weights):
    """The trace on the (3,-4,1) fixed space vanishes without a triangle."""
    return not any(
        i == p and j == l and q == v
        for (i, j), (l, v), (q, p) in product(*(arrows(weights, t) for t in (3, -4, 1)))
    )


@cache
def point_five():
    cases = [
        # Cyclic (1,3,1), quadratic form of rank two or three.
        ((0, 1, -1, 0, 0), [(0, 1), (2, 4)], [(0, 2), (1, 4)], 6),
        # Radical square zero, regular diagonal pencil.
        ((0, 0, 1, -1, 0), [(0, 2)], [(1, 3)], 6),
        # Jordan block of size three, or two with the same eigenvalue.
        # These tangent spaces have dimension seven. The remaining
        # equation is a product of two parameters, as shown in the notes.
        ((0, -1, -1, 0, 1), [(0, 4), (1, 3)], [(0, 2)], 7),
        ((0, -1, 0, 1, -1), [(0, 3), (1, 2)], [(0, 4)], 7),
        # Two eigenvalues with a nontrivial block.
        ((0, -1, -1, 0, 0), [(1, 4)], [(0, 2)], 6),
        # Singular pencil with no common left or right kernel.
        ((-1, 1, 0, -1, 1), [(0, 2)], [(1, 2)], 4),
        # Lengths (2,2,1), with no quotient arrow q to w under Y,Z.
        ((0, 1, 0, 0, 1), [(0, 4)], [(1, 3)], 6),
    ]
    return (
        all(fixed_dimension(w, X, Y) == dim for w, X, Y, dim in cases)
        and triangle_free((0, 3, -4, 1, 6))
        and triangle_free((0, 5, 3, 6, 1))
    )


if __name__ == "__main__":
    if not point_five():
        raise ArithmeticError("Fixed point check failed")
    print("Length-five tangent dimensions and triangle checks passed.")
