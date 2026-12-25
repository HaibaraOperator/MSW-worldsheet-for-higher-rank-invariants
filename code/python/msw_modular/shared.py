"""Optional cross-rank equations for otherwise unresolved free inputs.

The geometry used in this file is stated in SHARED.md. Each incidence is tested
at just one surface polynomial. No unknown curve coefficient is filled from a
reference index or from a change in chamber.
"""

from collections import defaultdict
from math import ceil, floor

from common import ROOT, F, covers, inputs, key, lead, name, read, write
from incidence import MODELS, evaluate, points, seed, sign, signatures, start, support


def admissible(k):
    for r in range(3, 11):
        for d in range((k * r + 1) // 2):
            j0 = floor(start(k, r, d))
            for i in range(ceil(-lead(k, r, d)) - j0):
                t = signatures(k, r, d, i)
                if not t:
                    break
                for _, x, y, f, _ in t:
                    assert x == 0 or f > 0
                yield (r, d, i + j0), i, t


def curve(d, i):
    return f"b_{d}_{i}"


def terms(k, r, d, i, entries, known):
    e = MODELS[k][2]
    row = defaultdict(int)
    for _, x, y, f, _ in entries:
        b = i - f
        w = support(k, r, d) - i - r * x
        for l in range(b + 1):
            for j in range(b - l + 1):
                weight = sign(w + b - 1) * w * points(e, b - l - j)
                monomial = []
                for z in ((x, l), (y, j)):
                    if z in known:
                        weight *= known[z]
                    else:
                        monomial.append(z)
                if weight:
                    row[tuple(sorted(monomial))] += weight
    return {a: v for a, v in row.items() if v}


def compute(k, cases=None, prefix="curve", admitted=signatures):
    folder = ROOT / "basis" / name(k)
    tab = {key(z): z for z in read(folder / "polar.csv")}
    if cases is None:
        cases = list(admissible(k))
    known, _, seeds = seed(k, max(i for u, i, t in cases), inputs(k), admitted)
    anchors = {}
    rows = {}
    checks = set()
    need = set()
    choices = defaultdict(int)
    used = set()
    seedrows = {(10, d, j) for d, i, j, v in seeds}
    for u, i, t in cases:
        r, d, j = u
        z = tab[u]
        if z["bar_Omega"] != "":
            val = evaluate(k, r, d, i, t, known)
            assert val and F(z["bar_Omega"]) == val[0], (u, val)
            if u not in seedrows:
                checks.add(u)
            continue
        assert z["status"] == "free" and not list(covers(k, *u))
        row = terms(k, r, d, i, t, known)
        assert all(isinstance(x, int) for x in row.values())
        used.update(
            (a, v) for _, x, y, f, _ in t for a in (x, y) for v in range(i - f + 1)
        )
        local = {v for mon in row for v in mon}
        assert local or prefix != "curve"
        if not row:
            row = {(): 0}
        need.update(local)
        if (d, i) not in known:
            # Each pivot has nonzero diagonal. In its row every other input
            # has strictly smaller loss. A quadratic can only involve those.
            assert row[(d, i),] == sign(support(k, r, d) - 1) * (support(k, r, d) - i)
            assert all(a < i for m in row if m != ((d, i),) for _, a in m)
            if (d, i) not in anchors:
                anchors[d, i] = u
                choices[r] += 1
        rows[u] = (i, row, local)
    assert need == set(anchors)
    inputs_table = []
    factor_rows = []
    for v in sorted(used):
        if v in known:
            factor_rows.append((*v, known[v]))
    for (d, i), u in sorted(anchors.items(), key=lambda z: (z[1][0], z[0][1], z[0][0])):
        diagonal = rows[u][1][(d, i),]
        inputs_table.append((curve(d, i), d, i, *u, tab[u]["parameter"], diagonal))
    windows = []
    terms_table = []
    for u, (i, row, local) in sorted(rows.items()):
        r, d, j = u
        assert all(anchors[v][0] <= r for v in local)
        p = tab[u]["parameter"]
        coeff = curve(d, i) if anchors.get((d, i)) == u else ""
        windows.append(
            (*u, i, lead(k, r, d) + j, p, coeff, len(local), max(map(len, row)))
        )
        for mon, v in sorted(row.items(), key=lambda a: (len(a[0]), a[0])):
            terms_table.append(
                (*u, p, *[curve(*a) for a in mon], *([""] * (2 - len(mon))), v)
            )
    summary = []
    for z in read(folder / "summary.csv"):
        r = int(z["r"])
        f = int(z["free"])
        n = sum(q[0] == r for q in rows)
        drop = n - choices[r]
        comparisons = sum(v[0] == r for v in checks)
        summary.append((name(k), r, f, n, choices[r], drop, f - drop, comparisons))
        assert 0 <= drop <= f
    print(
        name(k),
        len(rows),
        "incidences",
        len(anchors),
        "anchors",
        sum(v[5] for v in summary),
        "dependent",
        len(checks),
        "checks",
        len(terms_table),
        "terms",
        flush=True,
    )
    write(
        folder / f"{prefix}_terms.csv",
        "r d j parameter left right coefficient",
        terms_table,
    )
    write(
        folder / f"{prefix}_coordinates.csv",
        "curve degree loss r d j parameter diagonal",
        inputs_table,
    )
    write(
        folder / f"{prefix}_substitutions.csv",
        "r d j loss q_power parameter pivot variables max_degree",
        windows,
    )
    write(folder / f"{prefix}_constants.csv", "d loss B", factor_rows)
    write(
        folder / f"{prefix}_counts.csv",
        "X r free incidence coordinates eliminated remaining comparisons",
        summary,
    )


if __name__ == "__main__":
    for k in [5, 3, 2]:
        compute(k)
