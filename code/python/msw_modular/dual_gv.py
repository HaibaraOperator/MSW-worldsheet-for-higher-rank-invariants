"""Optional extended GV curve input for DUAL.md. No other reference series."""

from collections import Counter

from common import name, write
from dual_curves import extend, numbers
from gv_series import inputs, product, recurse
from incidence import P


def specialization(k, root, heights, fixed, out=None):
    first, raw_counts, omitted = inputs(k, root, 10 * k - 1)
    d0 = 5 * k - 1
    depth = 128
    start, _, _ = recurse(k, first, fixed, d0, depth)
    # Build just the upper curve diagonals by the separate fixed flag rules,
    # allowing a lower residual to be a GV curve input in this branch.
    seed = numbers(extend(k, start, heights))
    known = {z: v for z, v in fixed.items() if z[0] <= d0}
    known.update({z: v for z, v in seed.items() if z[0] > d0})
    stop = []
    for d in range(d0 + 1, 10 * k):
        top = P(k, d) + 1
        missing = [
            i
            for i in range(top + 1)
            if (d, top - i) not in first and (d, i) not in known
        ]
        if missing:
            stop.append((d, missing[0], top - missing[0]))
            break
    degree = stop[0][0] - 1 if stop else 10 * k - 1
    raw = {z: v for z, v in first.items() if z[0] <= degree}
    assert P(k, degree) + 1 <= depth
    B, full, imputed = recurse(k, raw, known, degree, depth)
    assert B == product(k, full, degree, depth)
    assert all(B[z] == value for z, value in start.items())
    audit = []
    table = []
    totals = Counter()
    for d in range(1, degree + 1):
        top = P(k, d) + 1
        gap = sorted(top - g for n, g in imputed if n == d)
        tags = [
            raw_counts[d, a] for a in ("periods", "integration", "CYCLOPS", "bound")
        ]
        assert sum(tags) + len(gap) == top + 1
        audit.append(
            (name(k), d, top, *tags, omitted[d], len(gap), " ".join(map(str, gap)))
        )
        for i in range(depth + 1):
            z = d, i
            expected = known.get(z, "")
            if i in gap:
                assert expected == B[z]
                label = "flag_input"
            elif expected == "":
                label = "series"
            elif expected == B[z]:
                label = "match"
            else:
                label = "review"
            table.append((name(k), d, i, i - P(k, d), B[z], expected, label))
            totals[label] += 1
    if out is not None:
        write(
            out / "dual_gv_sources.csv",
            "X degree genus_cap periods integration CYCLOPS bound wall_skipped inferred flag_losses",
            audit,
        )
        write(
            out / "dual_gv_curves.csv", "X degree loss exponent B flags_B status", table
        )
    print(
        name(k),
        "GV through",
        degree,
        "first missing",
        stop,
        len(raw),
        "raw",
        len(imputed),
        "top",
        totals,
        flush=True,
    )
    # Keep all higher-degree constraints with whatever residuals are known.
    rules = extend(k, B, heights)
    return rules
