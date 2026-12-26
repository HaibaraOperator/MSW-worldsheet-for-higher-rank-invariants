"""Optional positive-degree GV series. Only a GV CSV is accepted. See GV_RECURSION.md."""

from collections import Counter
from math import comb

from common import name, read
from incidence import P, sign


def inputs(k, root, degree):
    records = {}
    counts = Counter()
    omitted = Counter()
    for t in read(root / name(k) / f"GV_{name(k)}.csv"):
        d, g = int(t["degree"]), int(t["genus"])
        if d > degree or g > P(k, d) + 1:
            continue
        # Skip these records before converting their numerical field.
        source = t["method"]
        if source == "wall":
            omitted[d] += 1
            continue
        if source not in {"periods", "bound", "integration", "CYCLOPS"}:
            raise ValueError(source)
        assert (d, g) not in records
        records[d, g] = int(t["GV"])
        counts[d, source] += 1
    return records, counts, omitted


def kernel(g, j):
    """Coefficient at t^(1-g+j) of the single-cover connected term."""
    if g == 0:
        return -(j + 1)
    return sign(g - 1 + j) * comb(2 * g - 2, j)


def recurse(k, records, known, degree, depth):
    """Use Q (d/dQ) Z = Z Q (d/dQ) log Z in shifted coordinates."""
    G = dict(records)
    log = {}
    series = {0: [1] + [0] * depth}
    B = {(0, i): int(i == 0) for i in range(depth + 1)}
    inferred = {}
    for d in range(1, degree + 1):
        h = P(k, d)
        assert depth >= h + 1
        connected = [0] * (depth + 1)
        # Genuine multiple covers of lower degrees, known at this point.
        for a in range(1, d):
            if d % a:
                continue
            m = d // a
            for g in range(P(k, a) + 2):
                lo = h + m * (1 - g)
                assert lo >= 0
                for j in range(lo, depth + 1, m):
                    connected[j] += a * G[a, g] * kernel(g, (j - lo) // m)
        # Disconnected terms made entirely from smaller degrees.
        extra = [0] * (depth + 1)
        for a in range(1, d):
            b = d - a
            shift = h - P(k, a) - P(k, b)
            assert shift >= 0
            for i, u in enumerate(log[a]):
                if not u or shift + i > depth:
                    continue
                for j, v in enumerate(series[b][: depth + 1 - shift - i]):
                    extra[shift + i + j] += u * v
        vals = []
        for i in range(depth + 1):
            g = h + 1 - i
            if g >= 0:
                if (d, g) not in G:
                    if (d, i) not in known:
                        raise ValueError(
                            f"Missing genus {g} and degree {d} with no geometric input"
                        )
                    # The coefficient of this genus on the current diagonal is +/-1.
                    rhs = d * sign(h) * known[d, i] - extra[i] - connected[i]
                    assert rhs % d == 0 and abs(kernel(g, 0)) == 1
                    inferred[d, g] = G[d, g] = rhs // d * kernel(g, 0)
                n = G[d, g]
                for j in range(i, depth + 1):
                    connected[j] += d * n * kernel(g, j - i)
            a, b = divmod(connected[i] + extra[i], d)
            assert not b
            vals.append(a)
            B[d, i] = sign(h) * a
        log[d] = connected
        series[d] = vals
    return B, G, inferred


def product(k, G, degree, depth):
    """Independent check by multiplying integer binomial factors, without the derivative."""
    series = [[1] + [0] * depth] + [[0] * (depth + 1) for d in range(degree)]
    genus = [P(k, d) for d in range(degree + 1)]
    for a in range(1, degree + 1):
        # Multiplicities in (1-Q^a t^b)^(-N). Build the Laurent polynomial
        # in t directly from powers of (1-t)^2/t and the genus-zero tail.
        factors = Counter()
        for b in range(1, depth + 1 - genus[a]):
            factors[b] -= b * G[a, 0]
        poly = {0: 1}
        for g in range(1, genus[a] + 2):
            later = Counter()
            for b, v in poly.items():
                factors[b] += v * G[a, g]
                later[b - 1] -= v
                later[b] += 2 * v
                later[b + 1] -= v
            poly = later
        for b, n in factors.items():
            if not n or b + genus[a] > depth:
                continue
            for d in range(degree, a - 1, -1):
                poly = series[d]
                power = 1
                for m in range(1, d // a + 1):
                    power, rem = divmod(power * (n + m - 1), m)
                    assert not rem
                    if not power:
                        break
                    base = d - a * m
                    shift = genus[d] - genus[base] + m * b
                    assert shift >= 0
                    if shift > depth:
                        continue
                    for j, v in enumerate(series[base][: depth + 1 - shift]):
                        if v:
                            poly[shift + j] += power * v
    return {
        (d, i): (-1 if genus[d] % 2 else 1) * v
        for d, t in enumerate(series)
        for i, v in enumerate(t)
    }
