"""Punctual ideals containing a plane curve, via the grading by its normal.

The finite calculation here uses reduced two-variable Groebner bases with
a positive weight. There is no symbolic-algebra dependency. See the
section on the octic pencil for the local models and stopping bounds.
"""

from fractions import Fraction as Q
from functools import cache
from itertools import combinations, pairwise

from branch_lines import partitions, punctual
from geometry import points

ONE = {(): 1}


def plus(p, q):
    r = p.copy()
    for k, v in q.items():
        r[k] = r.get(k, 0) + v
        if not r[k]:
            del r[k]
    return r


def times(p, q, sign=1):
    r = {}
    for m, a in p.items():
        for n, b in q.items():
            w = tuple(sorted(m + n))
            r[w] = r.get(w, 0) + a * b * sign
    return {k: v for k, v in r.items() if v}


def sub(p, x, value):
    total = {}
    for m, v in p.items():
        q = {tuple(t for t in m if t != x): v}
        for _ in range(m.count(x)):
            q = times(q, value)
        total = plus(total, q)
    return total


def solve(equations):
    """Eliminate an affine variable. Only make a count after complete reduction."""
    while equations:
        if any(len(p) == 1 and () in p for p in equations):
            return 0
        for p in sorted(equations, key=len):
            for m in p:
                if len(m) == 1 and all(m[0] not in n or m == n for n in p):
                    x = m[0]
                    value = {n: Q(-a, p[m]) for n, a in p.items() if n != m}
                    equations = [v for q in equations if q != p and (v := sub(q, x, value))]
                    break
            else:
                continue
            break
        else:
            for p in equations:
                vs = {s for m in p for s in m}
                if len(vs) == 1:
                    (x,) = vs
                    if len(p) == 1:
                        roots = (0,)
                    elif p.get((x, x)) == -p.get((), 0) and len(p) == 2:
                        roots = (-1, 1)
                    else:
                        continue
                    return sum(
                        solve(
                            [
                                v
                                for q in equations
                                if q != p and (v := sub(q, x, {(): z} if z else {}))
                            ]
                        )
                        for z in roots
                    )
            # A single linear equation A(y)x+B(y)=0 gives a graph
            # away from A=0 and a free affine line where A=B=0.
            if len(equations) == 1:
                p = equations[0]
                for x in sorted({s for m in p for s in m}):
                    if max(m.count(x) for m in p) == 1:
                        a = {tuple(t for t in m if t != x): v for m, v in p.items() if x in m}
                        b = {m: v for m, v in p.items() if x not in m}
                        return 1 - solve([a]) + solve([a, b] if b else [a])
            raise ArithmeticError("Unresolved flag equations", equations)
    return 1


def basis(shape, j, labels):
    """A reduced basis in x,y with y leading. Shape is the list of row widths."""
    generators = []
    for y, x in enumerate(shape + (0,)):
        if y and shape[y - 1] == x:
            continue
        terms = {(x, y): ONE}
        if j > 2:
            for v in range(y):
                a = j * (y - v)
                if a % 2 == 0 and x + a // 2 < shape[v]:
                    terms[x + a // 2, v] = {(next(labels),): 1}
        generators.append(((x, y), terms))
    return generators


def reduce_form(terms, rows):
    """Return the coefficients of the remainder as equations on basis parameters."""
    todo = {}
    for x, y, c in terms:
        todo[x, y] = plus(todo.get((x, y), {}), c)
    while todo:
        (x, y), v = todo.popitem()
        if not v:
            continue
        for (a, b), gen in rows:
            if a <= x and b <= y:
                for (u, w), c in gen.items():
                    if w < b:
                        e = x - a + u, y - b + w
                        todo[e] = plus(todo.get(e, {}), times(v, c, -1))
                break
        else:
            yield {(x, y): v}


def remainder(terms, rows):
    # Equal standard terms from different reduction paths must be combined.
    r = {}
    for singleton in reduce_form(terms, rows):
        for key, t in singleton.items():
            r[key] = plus(r.get(key, {}), t)
    return [v for v in r.values() if v]


def chart_euler(profile, j):
    """Test the Groebner and inclusion equations for one normal flag."""
    from itertools import count

    labels = count()
    ideals = [basis(shape, j, labels) for shape in profile]
    eq = []
    for rows in ideals:
        for ((a, b), p), ((c, d), q) in combinations(rows, 2):
            terms = [(x, y + d - b, v) for (x, y), v in p.items()]
            terms.extend((x + a - c, y, times(v, ONE, -1)) for (x, y), v in q.items())
            eq += remainder(terms, rows)
    factor = {1: ((1, 0, 1),), 2: ((1, 1, 1),)}.get(j, ((0, 2, 1), (j, 0, -1)))
    for i, (first, second) in enumerate(pairwise(ideals)):
        shifts = factor if i == 0 else ((0, 0, 1),)
        for _, p in first:
            terms = [
                (x + a, y + b, times(v, ONE, s)) for a, b, s in shifts for (x, y), v in p.items()
            ]
            eq += remainder(terms, second)
    return solve(eq)


@cache
def subflags(size, cap):
    if size == 0:
        return ((),)
    return tuple(
        (part,) + tail
        for a in range(1, min(size, sum(cap)) + 1)
        for part in partitions(a, a)
        if len(part) <= len(cap) and all(x <= y for x, y in zip(part, cap))
        for tail in subflags(size - a, part)
    )


def flags(size):
    for n in range(size + 1):
        for a in partitions(n, n):
            if n == size:
                yield (a,)
            else:
                for m in range(1, size - n + 1):
                    for b in partitions(m, m):
                        for tail in subflags(size - n - m, b):
                            yield (a, b) + tail


@cache
def count_flags(j, n):
    answer = 0
    for profile in flags(n):
        try:
            answer += chart_euler(profile, j)
        except ArithmeticError as error:
            raise ArithmeticError(j, n, profile, error) from error
    return answer


def check_flags(limit):
    results = {}
    for j in range(1, 6):
        series = []
        for n in range(limit + 1):
            coeff = count_flags(j, n)
            expected = sum(points(1, i) * punctual(j, n - i) for i in range(n + 1))
            if coeff != expected:
                raise ArithmeticError("Local ideal comparison", j, n, coeff, expected)
            series.append(coeff)
        results[j] = series
    return results


if __name__ == "__main__":
    print(check_flags(10))


def convolution(x, y, limit):
    return tuple(sum(x[j] * y[n - j] for j in range(n + 1)) for n in range(limit + 1))


@cache
def double_series(limit):
    """Evaluate the signed factors directly by the finite flags in X."""
    from math import comb

    from branch_lines import graph_conics, strata
    from geometry import lines
    from line_ideals import ONE as simple
    from line_ideals import TWO, product, term

    if not 0 <= limit <= 10:
        raise ValueError(limit)
    series = check_flags(limit)
    inv = tuple(points(-1, n) for n in range(limit + 1))
    normalized = {j: convolution(data, inv, limit) for j, data in series.items()}
    factors = [0] * (limit + 1)
    for pat, euler in strata().items():
        # The smooth open part has Euler number 4-2*len(pat).
        # Here that is negative, so start with a polynomial.
        power = 2 * len(pat) - 4
        local = tuple((-1) ** j * comb(power, j) for j in range(limit + 1))
        for a in pat:
            local = convolution(local, normalized[a], limit)
        for j, b in enumerate(local):
            factors[j] += b * euler
    N = lines(2)
    U = comb(N, 2) - N // 2
    C = graph_conics()[2]
    for n in range(limit + 1):
        factors[n] += (
            -C * term(simple, n - 3)
            + U * product(simple, simple, n - 4)
            + 2 * N * term(TWO, n - 5)
        )
    return tuple(factors)


def octic_high(r, i, bound):
    """Check that restrictions to every possible full scheme are onto."""
    if not 6 <= i <= r <= 10:
        raise ValueError((r, i))
    if r - 1 < bound(2, i):
        return False
    for loss in (3, 4):
        n = i - loss
        if r - 2 < bound(2, n) or r - 4 < n - 1:
            return False
    for degree in range(1, i - 3):
        n = i - 4 - degree
        for common in range(degree + 2):
            b = degree - common
            if r < b + 1 or r - 4 < common - 1:
                return False
            if n:
                gen = max(2, b + 2)
                if (
                    r - 4 < b + 1
                    or r - gen < bound(2, n)
                    or min(r + b - 4, r - 4 - common) < n - 1
                ):
                    return False
    return True
