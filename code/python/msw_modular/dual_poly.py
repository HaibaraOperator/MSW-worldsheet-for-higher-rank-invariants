"""Form the two signed contributions as integer polynomials. See DUAL.md."""

from collections import Counter

from common import MODELS
from dual_curves import atom, hyp, lin_sum
from dual_tests import limit
from incidence import points, sign, support
from shared import terms


def expand(one, rules):
    poly = Counter()
    for mon, weight in one.items():
        data = {(): weight}
        for v in mon:
            tmp = Counter()
            for term, c in data.items():
                for u, a in atom(v, rules).items():
                    z = term if u is None else tuple(sorted((*term, u)))
                    tmp[z] += c * a
            data = tmp
        poly.update(data)
    return {m: w for m, w in poly.items() if w}


def combine(*polys):
    row = Counter()
    for p in polys:
        row.update(p)
    return {m: w for m, w in row.items() if w}


def subs(row, values):
    return sum(
        v if not m else v * values[m[0]] * (1 if len(m) == 1 else values[m[1]])
        for m, v in row.items()
    )


def high_term(k, r, d, i, rules):
    D = k * r - d
    a = limit(k, r, d)
    U = support(k, r, D)
    e = MODELS[k][2]
    assert U > i
    difference = lin_sum(
        (points(e, i - l) * s, v)
        for l in range(i + 1)
        for s, v in [(1, atom((D, l), rules)), (-1, hyp(k, D, l, a, rules))]
    )
    c = sign(U - 1) * (U - i)
    return {(() if z is None else (z,)): c * w for z, w in difference.items()}


def dual(k, r, d, i, entries, known, rules):
    left = expand(terms(k, r, d, i, entries, known), rules)
    right = high_term(k, r, d, i, rules) if d else {}
    return left, right, combine(left, right)
