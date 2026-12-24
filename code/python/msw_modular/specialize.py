"""Specialize the affine low-rank tables and retain their original reproducibility."""

from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor

from common import MODELS, ROOT, F, charge, covers, inputs, key, name, read, write

LOW = ROOT / "low" / "data"


def parameters(k, directory):
    if k != 5:
        return {}, {}
    table = read(directory / "quintic_poles.csv")
    ints = {int(t["d"]): int(t["Omega"]) for t in table}
    bars = {int(t["d"]): F(t["bar_Omega"]) for t in table}
    assert set(ints) == {0, 1, 4, 5}
    # Test only after computing all four counts separately.
    assert (
        sum(v * bars[d] for v, d in zip((25, -34, -1, 10), (0, 1, 4, 5)))
        == -679119156000
    )
    return dict(zip("xyz", (ints[0], ints[1], ints[5]))), bars


def specialize(k):
    model = name(k)
    folder = ROOT / "basis" / model
    src = LOW / model
    pars, expect = parameters(k, folder)
    giv = inputs(k)
    extra = {}
    for file in ("low_pencils.csv", "marked_cubic.csv"):
        if not (folder / file).exists():
            continue
        for row in read(folder / file):
            r, d, j = key(row)
            if r == 3:
                extra[r, d, j] = row
                pars[f"u_{d}_{j}"] = int(row["Omega"])
        giv.update(extra)
    seen = set()
    values = {}
    for r, n in ((1, 1000), (2, 1000), (3, 100)):
        path = f"{model}_r{r}_j{n}.csv"
        tab = read(src / path)
        new = []
        labels = [
            label for label in tab[0] if label.startswith("u_") and label not in pars
        ]
        for t in tab:
            _, d, j = u = key(t)
            assert u not in seen and int(t["r"]) == r
            seen.add(u)
            q = F(t["q_power"])
            assert -charge(k, *u)[1] == q
            c = sum(int(t[p]) * x for p, x in pars.items() if p in t)
            bar = F(t["bar_Omega_constant"]) + c
            omega = int(t["Omega_constant"]) + c
            cov = F(t["multicover"])
            assert bar - omega == cov
            assert cov == sum(F(values[p][1], a * a) for p, a in covers(k, *u))
            coeff = [int(t[label]) for label in labels]
            if u in giv:
                assert (
                    F(giv[u]["bar_Omega"]) == bar
                    and int(giv[u]["Omega"]) == omega
                    and not any(coeff)
                )
            if r == 2 and j == 5 and d in expect:
                assert expect[d] == bar
            values[u] = (bar, omega)
            new.append([model, r, d, t["mu"], j, q, bar, cov, omega, *coeff])
        suffix = "_constant" if labels else ""
        hdr = [
            "X",
            "r",
            "d",
            "mu",
            "j",
            "q_power",
            "bar_Omega" + suffix,
            "multicover",
            "Omega" + suffix,
            *labels,
        ]
        write(folder / path, hdr, new)
        assert len(tab) == (k * r // 2 + 1) * (n + 1)
    filename = f"modular_form_{model}.csv"
    collected = defaultdict(F)
    form = read(src / filename)
    for t in form:
        v = F(t["coefficient"])
        if t["parameter"] in pars:
            v *= pars[t["parameter"]]
            t["parameter"] = "constant"
        collected[tuple(t[a] for a in t if a != "coefficient")] += v
    write(
        folder / filename,
        list(form[0]),
        [list(t) + [v] for t, v in collected.items() if v],
    )
    amap = read(src / f"{model}_polar_map.csv")
    for t in amap:
        r, d, j = key(t)
        if k == 5 and r == 2 and d in expect and j == 5:
            t["direct_bar_Omega"] = expect[d]
            t["parameter"] = ""
            t["status"] = "conditional"
        if (r, d, j) in extra:
            assert t["parameter"] in pars
            t["direct_bar_Omega"] = extra[r, d, j]["bar_Omega"]
            t["parameter"] = ""
            t["status"] = "conditional"
        t["particular_constant"] = F(t["particular_constant"]) + sum(
            x * F(t[f"particular_{p}"]) for p, x in pars.items() if p in "xyz"
        )
    header = [
        a for a in amap[0] if a not in ["particular_x", "particular_y", "particular_z"]
    ]
    write(
        folder / f"{model}_polar_map.csv",
        header,
        [[t[a] for a in header] for t in amap],
    )
    return model, len(values), len(collected)


if __name__ == "__main__":
    with ProcessPoolExecutor(3) as pool:
        for block in pool.map(specialize, MODELS):
            print(*block)
