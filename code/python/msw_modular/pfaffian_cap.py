"""Elementary identities used in the X5 degree-34 calculation. See CUBIC_CAP.md."""

from itertools import product
from math import comb


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def cross(a, b):
    return tuple(a[j] * b[l] - a[l] * b[j] for j, l in [(1, 2), (2, 0), (0, 1)])


def run():
    # Each entry of the first two syzygies is at most quadratic in each
    # variable. Three values per variable verify the identities over Q.
    for data in product(range(-1, 2), repeat=9):
        l, Q, A = data[:3], data[3:6], data[6:]
        f = cross(l, Q)
        F = dot(l, A)
        rho = dot(Q, A)
        assert dot(l, f) == dot(Q, f) == 0
        assert cross(A, f) == tuple(u * rho - v * F for u, v in zip(l, Q, strict=True))
    # Pfaffian resolution in the five-variable homogeneous ring.
    degrees = [3, 3, 3, 5, 6]
    for t in range(10, 15):
        p = lambda n: comb(n + 4, 4)
        value = (
            p(t)
            - sum(p(t - a) for a in degrees)
            + sum(p(t - 10 + a) for a in degrees)
            - p(t - 10)
        )
        assert value == 34 * t - 85
    # Dimensions of the cubic net and its linear syzygies.
    assert len([a for a in degrees if a == 3]) == 3
    assert len([a for a in degrees if 10 - a == 4]) == 1
    print("X5 syzygies and degree-34 Hilbert polynomial agree")


if __name__ == "__main__":
    run()
