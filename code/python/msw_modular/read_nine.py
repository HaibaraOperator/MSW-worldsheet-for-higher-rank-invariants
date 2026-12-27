"""Evaluate rank-nine dependent integer indices in a binomial basis."""

import argparse
from collections import Counter
from fractions import Fraction
from math import comb, prod

from common import covers, key, lead, sectors
from read_six import locate
from verify_steps import label, stream


def choose(v, n):
    return comb(v, n) if v >= 0 else (-1) ** n * comb(n - 1 - v, n)


def evaluate(row, x):
    return sum(
        c * prod(choose(x.get(z, 0), e) for z, e in Counter(m).items())
        for m, c in row.items()
    )


COUNTS = {
    "X8": (3, 3971, 16730, 858, 6620, 345),
    "X6": (3, 8013, 42371, 2040, 15302, 555),
    "X5": (6, 41870, 463379, 54833, 149817, 2580),
}


def model(path):
    return path.parent.name if path.name == "modular" else path.name


def corrections(path, targets, fields):
    """Return rational multicover polynomials in the same unspecialized inputs."""
    k = {"X5": 5, "X6": 3, "X8": 2}[model(path)]
    need = {u: list(covers(k, *u)) for u in targets}
    saved = {v for V in need.values() for v, _ in V}
    coefficients = {}
    for r in {v[0] for v in saved}:
        assert r in (1, 3)
        suffix = "j100" if r == 3 else "j1000"
        for t in stream(path / f"{model(path)}_r{r}_{suffix}.csv"):
            v = key(t)
            if v in saved:
                coefficients[v] = {(): int(t["Omega_constant" if r == 3 else "Omega"])}
                coefficients[v].update(
                    {(z,): int(t[z]) for z in fields if z in t and int(t[z])}
                )
    assert coefficients.keys() == saved
    corr = {}
    for u, row in need.items():
        c = Counter()
        for v, m in row:
            for z, val in coefficients[v].items():
                c[z] += Fraction(val, m * m)
        corr[u] = dict(c)
    return corr


def load(path):
    polar = [t for t in stream(path / "polar.csv") if int(t["r"]) <= 9]
    fields = {t["parameter"]: int(t["r"]) for t in polar if t["status"] == "free"}
    targets = {key(t): t for t in polar if t["r"] == "9" and t["status"] == "dependent"}
    n, lin, quad, cub, high_count, low_count = COUNTS[model(path)]
    assert len(targets) == n
    corr = corrections(path, targets, fields)
    for u, t in targets.items():
        if t["multicover"]:
            assert not any(c for z, c in corr[u].items() if z)
            assert corr[u].get((), 0) == Fraction(t["multicover"])
        else:
            assert any(c for z, c in corr[u].items() if z)
    rows = {u: {} for u in targets}
    counts = Counter()
    for t in stream(path / "r9_pivot_family.csv"):
        u = key(t)
        a = tuple(t[z] for z in ("first", "second", "third"))
        m = tuple(z for z in a if z)
        assert (*sorted(m), *([""] * (3 - len(m)))) == a
        assert m not in rows[u] and all(z in fields for z in m)
        assert sum(fields[z] for z in m) <= 9
        rows[u][m] = int(t["coefficient"])
        counts[len(m)] += 1
    assert counts == {0: n, 1: lin, 2: quad, 3: cub}, counts
    expected = {}
    for file in ("response.csv", "response_two.csv", "response_three.csv"):
        for t in stream(path / file):
            if t["r"] != "9":
                continue
            m = (label(*(int(t["input_" + s]) for s in ("r", "d", "j"))),)
            if t.get("rank3_d"):
                m = tuple(sorted((*m, label(3, int(t["rank3_d"]), int(t["rank3_j"])))))
            assert (key(t), m) not in expected
            expected[key(t), m] = int(t["coefficient"])
    high = {
        (u, m): c
        for u, row in rows.items()
        for m, c in row.items()
        if any(6 <= fields[z] <= 8 for z in m)
    }
    assert high == expected and len(high) == high_count
    low = {(u, z) for u in targets for z, r in fields.items() if r <= 5}
    assert len(low) == low_count
    for t in stream(path / "r9_derivative_check.csv"):
        u, z = key(t), t["parameter"]
        low.remove((u, z))
        assert rows[u].get((z,), 0) == int(t["linear"])
        Fraction(t["partial"])
    assert not low
    return fields, rows


def longer(path, fields):
    """Two nonnegative orders per X8 sector in the same binomial coordinates."""
    if model(path) != "X8":
        raise ValueError("The rank-nine continuation is for X8")
    refs = {
        key(t): t for t in stream(path / "r9_origin_check.csv") if t["kind"] == "check"
    }
    assert len(refs) == 2 * len(sectors(2, 9))
    for (r, d, j), t in refs.items():
        assert r == 9 and d in sectors(2, r)
        assert 0 <= lead(2, r, d) + j == Fraction(t["q_power"]) < 2
    rows = {u: {} for u in refs}
    counts = Counter()
    for t in stream(path / "X8_r9_longer.csv"):
        u = key(t)
        cols = tuple(t[a] for a in ("first", "second", "third"))
        m = tuple(z for z in cols if z)
        assert (*sorted(m), *([""] * (3 - len(m)))) == cols
        assert m not in rows[u] and sum(fields[z] for z in m) <= 9
        c = int(t["coefficient"])
        assert c
        counts[len(m)] += 1
        rows[u][m] = c
    assert counts == {0: 20, 1: 28900, 2: 111539, 3: 5720}, counts
    corr = corrections(path, rows, fields)
    for u, row in rows.items():
        assert row[()] == int(refs[u]["Omega_origin"])
        assert corr[u].get((), 0) == Fraction(refs[u]["multicover_origin"])
        assert row[()] + corr[u].get((), 0) == Fraction(refs[u]["bar_Omega_origin"])
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("model", choices=sorted(COUNTS), nargs="?", default="X8")
    p.add_argument(
        "--rational",
        action="store_true",
        help="Append the multicover contribution and rational index",
    )
    p.add_argument(
        "--longer", action="store_true", help="Include the two extra X8 orders"
    )
    g = p.add_mutually_exclusive_group()
    g.add_argument("--set", nargs="+", default=[])
    g.add_argument("--sample", action="store_true")
    a = p.parse_args()
    path = locate(a.model)
    fields, rows = load(path)
    if a.longer:
        if a.model != "X8":
            p.error("--longer is available for X8")
        rows.update(longer(path, fields))
    corr = corrections(path, rows, fields)
    x = {}
    for arg in a.set:
        z, v = arg.split("=", 1)
        if z not in fields or z in x:
            p.error(f"Unknown or duplicate parameter {z}")
        x[z] = int(v)
    if a.sample:
        x = {z: (-1) ** i * (1 + i % 7) for i, z in enumerate(sorted(fields))}
    print("r,d,j,Omega" + (",multicover,bar_Omega" if a.rational else ""))
    for u, row in sorted(rows.items()):
        n = evaluate(row, x)
        c = evaluate(corr[u], x)
        print(*u, n, *([c, n + c] if a.rational else []), sep=",")


if __name__ == "__main__":
    main()
