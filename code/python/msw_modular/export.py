"""Publish normalized equations and the status of each allowed polar slot."""

from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor

from common import (
    MODELS,
    ROOT,
    F,
    charge,
    covers,
    inputs,
    key,
    lead,
    name,
    polar,
    read,
    write,
)
from interpolate import (
    Basis,
    diagnostics,
    late_maps,
    load_rel,
    normalize,
    periods,
    select_pivots,
)


def label(r, d, j):
    return f"u_{d}_{j}" if r == 3 else f"u_{r}_{d}_{j}"


def directory(k):
    return ROOT / "basis" / name(k)


def found(k):
    model = name(k)
    folder = directory(k)
    given = inputs(k)
    known = {
        u: ("fixed", v["flag"], int(v["Omega"]), F(v["bar_Omega"]))
        for u, v in given.items()
    }
    for r, n in ((1, 1000), (2, 1000)):
        for t in read(folder / f"{model}_r{r}_j{n}.csv"):
            if F(t["q_power"]) >= 0:
                continue
            u = key(t)
            y, z = int(t["Omega"]), F(t["bar_Omega"])
            if u in known:
                assert known[u][2:] == (y, z)
            elif r == 2:
                method = ("conditional", "Q5") if k == 5 else ("modular", "M")
                known[u] = (*method, y, z)
            else:
                raise AssertionError(u)
    for filename in ("incidence.csv", "low_pencils.csv", "marked_cubic.csv"):
        if not (folder / filename).exists():
            continue
        for t in read(folder / filename):
            u = key(t)
            assert u not in known
            known[u] = ("conditional", t["flag"], int(t["Omega"]), F(t["bar_Omega"]))
    return known


def data(k, r, known):
    b = Basis(k, r)
    raw = load_rel(b)
    exclude = {u[1:] for u in known if u[0] == r} if r > 2 else {}
    p = select_pivots(b, raw, exclude)
    W = normalize(b, raw, p)
    A = late_maps(b)
    B = [
        {
            ij: sum(int(val) * row[u] for u, val in v.items() if u in row)
            for ij, v in A.items()
        }
        for row in W
    ]
    return b, p, W, B


def fold_model(k):
    known = found(k)
    model = name(k)
    folder = directory(k)
    table = []
    counts = []
    weights = []
    rhs = []
    moments = []
    theta = []
    divs = []
    coverage = []
    low = read(folder / f"{model}_r3_j100.csv")
    aff = {key(t)[1:]: t for t in low}
    low_fields = [s for s in low[0] if s.startswith("u_")]
    for r in range(1, 11):
        b, p, W, B = data(k, r, known)
        slots = polar(k, r)
        counters = Counter()
        degree = defaultdict(Counter)
        for d, j in slots:
            q1, qh, chi = charge(k, r, d, j)
            a = (r, d, j)
            eq = p.index((d, j)) + 1 if (d, j) in p else ""
            param = ""
            for lower, n in covers(k, *a):
                divs.append([*a, n, *lower])
            cov = (
                sum((F(known[u][2], n * n) for u, n in covers(k, *a)), F(0))
                if all(u in known for u, n in covers(k, *a))
                else ""
            )
            if a in known:
                kind, flag, omega, bar = known[a]
                assert bar - omega == cov, (a, bar, omega, cov)
            else:
                assert r >= 3
                omega = bar = flag = ""
                if eq:
                    kind = "dependent"
                else:
                    kind = "free"
                    param = label(r, d, j)
                    if r == 3:
                        z = aff[d, j]
                        assert int(z["Omega_constant"]) == 0
                        assert all(int(z[v]) == int(v == param) for v in low_fields)
            counters[kind] += 1
            if kind == "conditional":
                counters[flag] += 1
            degree[d][kind] += 1
            degree[d]["zero"] += int(omega == 0)
            table.append(
                [
                    model,
                    *a,
                    (-d) % (k * r),
                    -qh,
                    q1,
                    chi,
                    kind,
                    flag,
                    bar,
                    cov,
                    omega,
                    param,
                    eq,
                ]
            )
        assert counters["dependent"] == (len(p) if r > 2 else 0)
        for d, col in degree.items():
            coverage.append(
                [
                    r,
                    d,
                    (-d) % (k * r),
                    lead(k, r, d),
                    sum(col.values()) - col["zero"],
                    *[
                        col[x]
                        for x in [
                            "fixed",
                            "conditional",
                            "modular",
                            "zero",
                            "dependent",
                            "free",
                        ]
                    ],
                ]
            )
        counts.append(
            [
                model,
                r,
                b.n,
                b.N,
                b.W,
                b.size + b.aux,
                b.aux,
                len(slots),
                b.size,
                b.h,
                *[
                    counters[x]
                    for x in ["fixed", "conditional", "modular", "dependent", "free"]
                ],
                counters["IP"],
                counters["free"] + counters["IP"],
                max(0, len(slots) - counters["fixed"] - b.h),
            ]
        )
        for i in b.D:
            theta.append(
                [
                    r,
                    i,
                    b.m,
                    b.N,
                    b.w,
                    b.K,
                    b.a[i] - 3 * b.T[i],
                    b.b[i],
                    b.T[i],
                    b.top - b.T[i],
                ]
            )
        if W:
            for d, j in slots:
                v = [row[d, j] for row in W]
                if any(v):
                    weights.append([r, d, j, *v])
            for ij in periods(b):
                v = [row[ij] for row in B]
                if any(v):
                    moments.append([r, *ij, *v])
            mu = diagnostics(k, r, b.top)[1] if r <= 3 else {}
            for z, ((d, j), w, beta) in enumerate(zip(p, W, B), 1):
                direct = sum(
                    w[u] * known[r, *u][3]
                    for u in slots
                    if (r, *u) in known and u != (d, j)
                )
                exact = ""
                if r <= 3:
                    exact = sum(v * mu[ij] for ij, v in beta.items())
                    if r == 2:
                        assert exact - direct == known[r, d, j][3]
                    else:
                        assert (
                            sum(w[u] * F(aff[u]["bar_Omega_constant"]) for u in slots)
                            == exact
                        )
                        assert all(
                            sum(w[u] * int(aff[u][v]) for u in slots) == 0
                            for v in low_fields
                        )
                rhs.append(
                    [r, z, d, j, direct, exact, exact - direct if r == 2 else ""]
                )
        print(
            model,
            r,
            "fixed or inferred",
            len(slots) - counters["dependent"] - counters["free"],
            "dependent",
            counters["dependent"],
            "free",
            counters["free"],
            flush=True,
        )
    write(
        folder / "polar.csv",
        "X r d j mu q_power q1 chi status flag bar_Omega multicover Omega parameter equation",
        table,
    )
    write(folder / "covers.csv", "r d j divisor lower_r lower_d lower_j", divs)
    write(
        folder / "coverage.csv",
        "r d mu first_power polar fixed conditional modular known_Omega_zero dependent free",
        coverage,
    )
    write(
        folder / "summary.csv",
        "X r sectors eta_power scalar_weight columns auxiliary polar dimension equations fixed conditional modular dependent free IP free_without_IP free_before_new_geometry",
        counts,
    )
    write(
        folder / "theta.csv",
        "r column m eta_power theta_weight derivative_scale E4 E6 Delta last_polar_moment",
        theta,
    )
    write(
        folder / "pivots.csv",
        "r equation d j known_other_terms exact_rhs resolved_bar_Omega",
        rhs,
    )
    n = max(c[9] for c in counts)
    for path, rows, cols, letter in [
        ("weights", weights, "r d j", "w"),
        ("moments", moments, "r column u", "beta"),
    ]:
        write(
            folder / (path + ".csv"),
            cols.split() + [letter + str(i + 1) for i in range(n)],
            [v + [""] * (3 + n - len(v)) for v in rows],
        )
    return counts


if __name__ == "__main__":
    with ProcessPoolExecutor(3) as pool:
        print("total slots", sum(t[7] for m in pool.map(fold_model, MODELS) for t in m))
