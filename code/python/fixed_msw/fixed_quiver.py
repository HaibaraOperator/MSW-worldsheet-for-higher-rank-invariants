"""Static equal-slope calculation. No chamber or stability variation.
Count s-tuples of a-by-b arrows over F_q via inclusion-exclusion over
flags of subspaces with positive dimension deficiency. Then integrate
the fixed-slope stack logarithm at q=1. Python >= 3.10, stdlib.
"""

from fractions import Fraction as Q
from functools import lru_cache as memo
from math import comb


def add(a, b):
    c = list(a) + [0] * max(len(b) - len(a), 0)
    for i, x in enumerate(b):
        c[i] += x
    while c and not c[-1]:
        c.pop()
    return tuple(c)


def mul(a, b):
    if not a or not b:
        return ()
    c = [0] * (len(a) + len(b) - 1)
    for j, x in enumerate(a):
        if x:
            for i, y in enumerate(b):
                c[i + j] += x * y
    return tuple(c)


def shift(a, n):
    return (0,) * n + a if a else ()


def scale(a, t):
    return tuple(t * x for x in a) if t else ()


@memo(None)
def gaussian(n, k):
    if k == 0 or k == n:
        return (1,)
    if k < 0 or k > n:
        return ()
    return add(gaussian(n - 1, k), shift(gaussian(n - 1, k - 1), n - k))


@memo(None)
def onto(n, k):
    out = (1,)
    if n < k:
        return ()
    for i in range(k):
        out = add(shift(out, n), scale(shift(out, i), -1))
    return out


@memo(None)
def unmarked(s, n):
    # Polynomial in q for semistable representations, before quotient.
    @memo(None)
    def tail(a, b):
        ans = shift((1,), s * (n - a) * n)
        for A in range(a + 1, n + 1):
            for B in range(b, A):
                count = mul(gaussian(n - a, A - a), gaussian(n - b, B - b))
                count = shift(mul(count, onto(s * (A - a), B - b)), s * (A - a) * b)
                ans = add(ans, scale(mul(count, tail(A, B)), -1))
        return ans

    return tail(0, 0)


def at_one(p, order):
    return [sum(c * comb(i, j) for i, c in enumerate(p) if i >= j and c) for j in range(order + 1)]


def times(a, b, N):
    return [sum(a[i] * b[j - i] for i in range(j + 1)) for j in range(N + 1)]


def stack_series(s, n, N):
    # Store u^n S_n for u=q-1. Strip u^(2n) from |GL_n|^2.
    t = at_one(unmarked(s, n), n + N)
    assert not any(t[:n])
    num = t[n:]
    g = at_one(onto(n, n), n + N)[n:]
    den = times(g, g, N)
    w = (2 - s) * n * n
    binom = [(-1) ** (w % 2)]
    for j in range(1, N + 1):
        binom.append(binom[-1] * (Q(w, 2) + 1 - j) / j)
    num = times(num, binom, N)
    series = []
    for j in range(N + 1):
        a = num[j] - sum(den[i] * series[j - i] for i in range(1, j + 1))
        series.append(Q(a, den[0]))
    return series


def quiver(s, R=6):
    """Returns {n: (rational, integer)}. Log at one fixed slope."""
    N = R - 1
    stacks, logs, ints, out = {}, {}, {}, {}
    for n in range(1, R + 1):
        stacks[n] = stack_series(s, n, N)
        b = stacks[n].copy()
        for i in range(1, n):
            prod = times(logs[i], stacks[n - i], N)
            for j, x in enumerate(prod):
                b[j] -= Q(i, n) * x
        assert not any(b[: n - 1]), (n, s, b)
        logs[n] = b
        rat = -b[n - 1]
        z = rat - sum(ints[n // d] * Q(1, d * d) for d in range(2, n + 1) if n % d == 0)
        assert z.denominator == 1, (n, s, z)
        ints[n] = int(z)
        out[n] = (rat, int(z))
    return out


@memo(None)
def cubic_point(s=4, n=3):
    """Euler number of stable marked matrices above a fixed point.

    The first arrow evaluates at the point. A nonzero row c kills this
    arrow and must not kill any equal-dimensional subrepresentation.
    Includes zero determinants. Also used for two quadratic generators
    on X5, X6 and X8, where evaluation uses one of 15, 11 and 10 arrows.
    """
    if (s, n) not in ((4, 1), (4, 2), (4, 3), (10, 2), (11, 2), (15, 2)):
        raise ValueError("Unsupported marked matrix size")

    @memo(None)
    def flags(a, b, v):
        # v records whether c restricts nontrivially to the old image.
        result = shift((1,), (s * n - 1) * (n - a))
        for A in range(a + 1, n + 1):
            h = A - a
            for B in range(b, A + 1):
                j = B - b
                all_images = gaussian(n - b, j)
                inside = gaussian(n - b - 1, j) if not v else ()
                for t in range(v, 2):
                    if A == B and t:
                        continue
                    image = add(all_images, scale(inside, -1)) if t else inside
                    if not image:
                        continue
                    if t and not v:
                        if j == 0:
                            raise ArithmeticError("New row but unchanged image")
                        # The first row vanishes on h prescribed columns.
                        block = add(shift((1,), (s - 1) * h), (-1,))
                        for r in range(1, j):
                            block = mul(block, add(shift((1,), s * h), shift((-1,), r)))
                    else:
                        block = onto(s * h, j)
                    block = shift(block, (s * b - v) * h)
                    ways = mul(mul(gaussian(n - a, h), image), block)
                    result = add(result, scale(mul(ways, flags(A, B, t)), -1))
        return result

    numerator = mul(add(shift((1,), n), (-1,)), flags(0, 0, 0))
    denom = mul(onto(n, n), onto(n, n))
    lead = at_one(numerator, 2 * n)
    norm = at_one(denom, 2 * n)
    if any(lead[:-1]) or any(norm[:-1]) or not norm[-1] or lead[-1] % norm[-1]:
        raise ArithmeticError("Marked matrix pole")
    return lead[-1] // norm[-1]


if __name__ == "__main__":
    for s in (1, 2, 3, 4, 5, 7):
        a = quiver(s)
        print(s, [str(x[0]) for x in a.values()], [x[1] for x in a.values()])
