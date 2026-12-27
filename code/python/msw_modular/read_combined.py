"""Evaluate a specified assignment in the combined polar system. See FIXED_DELTA.md."""

import argparse
from collections import Counter
from pathlib import Path

import read_nine
import read_ten
from common import F, covers, key, lead, polar, read, write
from read_dual import coordinates, inputs, shifts
from read_nine import evaluate as newton
from read_six import evaluate, locate

K = {"X5": 5, "X6": 3, "X8": 2}


def delta(src, rank, values, longer=False):
    """Only the shifts of fixed inputs are propagated separately."""
    if rank < 6:
        return {}
    if rank > 10:
        raise ValueError("X5 fixed-pole response is available through rank ten")
    changes = shifts(src, rank)
    D = {u: v for u, v in changes.items() if u[0] == rank}
    seen = set()
    response = read(src / f"r{rank}_fixed_delta.csv")
    if longer and rank in (6, 7):
        response.extend(read(src / f"X5_r{rank}_longer_delta.csv"))
    for t in response:
        u = key(t)
        p = t["parameter"]
        assert u[0] == rank and (u, p) not in seen and u not in changes
        seen.add((u, p))
        D[u] = D.get(u, 0) + int(t["delta_Omega"]) * (values[p] if p else 1)
    return D


def section(src, model, r, vals, extended):
    if r < 3:
        for t in read(src / f"{model}_r{r}_j1000.csv"):
            u = key(t)
            if F(t["q_power"]) < 0 or extended:
                yield u, int(t["Omega"]), F(t["bar_Omega"])
        return
    if r <= 8:
        grade = (
            extended if r <= 7 or (model == "X8" and extended == "longer") else False
        )
        for row in evaluate(src, model, vals, r, grade):
            _, a, d, j, _, q, num, _, bar, _, _ = row
            if F(q) < 0 or extended:
                yield (a, d, j), num, bar
        return
    if r in (9, 10):
        reader = read_nine if r == 9 else read_ten
        names, polys = reader.load(src)
        assert names.keys() == vals.keys()
        if model == "X8" and r == 9 and extended == "longer":
            polys.update(read_nine.longer(src, names))
        cover = reader.corrections(src, polys, names)
        for u, row in polys.items():
            v = newton(row, vals)
            yield u, v, v + newton(cover[u], vals)
        return
    raise ValueError(r)


def assignment(src, model, top, values, gv=False, extended=False):
    """All polar slots with divisor check. Every free coordinate must be supplied."""
    prefix = "combined_gv" if gv else "combined"
    k = K[model]
    if top < 1 or top > 10:
        raise ValueError("Unsupported terminal rank for the expanded family")
    vals = inputs(src, values, top, prefix)
    basis = {
        t["parameter"]: int(t["r"])
        for t in read(src / "polar.csv")
        if t["status"] == "free" and int(t["r"]) <= top
    }
    assert basis.keys() == vals.keys()
    data = {key(t): t for t in read(src / f"{prefix}_polar.csv") if int(t["r"]) <= top}
    integers = {}
    for r in range(1, top + 1):
        chosen = {z: v for z, v in vals.items() if basis[z] <= r}
        D = delta(src, r, chosen, extended == "longer") if model == "X5" else {}
        tab = {
            u: (v + D.get(u, 0), w + D.get(u, 0))
            for u, v, w in section(src, model, r, chosen, extended)
        }
        for d, j in polar(k, r):
            u = r, d, j
            t = data[u]
            if u not in tab:
                assert r >= 9 and t["status"] != "dependent"
                v = int(t["Omega"]) if t["Omega"] else chosen[t["parameter"]]
                tab[u] = (v, None)
        for u, (v, w) in sorted(tab.items()):
            assert u not in integers and u[0] == r and type(v) is int
            q = lead(k, r, u[1]) + u[2]
            c = sum((F(integers[a], m * m) for a, m in covers(k, *u)), F(0))
            assert w is None or w == v + c, (u, v, c, w)
            flag = "continued"
            if q < 0:
                t = data[u]
                flag = t["status"]
                if t["Omega"]:
                    assert int(t["Omega"]) == v and F(t["bar_Omega"]) == v + c, (
                        u,
                        t["Omega"],
                        v,
                    )
                if t["multicover"]:
                    assert F(t["multicover"]) == c
                if t["parameter"]:
                    assert v == chosen[t["parameter"]]
                if flag == "dependent" and model == "X5" and r >= 6:
                    assert u in D
            integers[u] = v
            yield model, *u, q, flag, v, c, v + c
    assert data.keys() <= integers.keys()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("model", choices=K)
    p.add_argument("rank", type=int)
    p.add_argument("--gv", action="store_true")
    p.add_argument("--extended", action="store_true")
    p.add_argument(
        "--longer",
        action="store_true",
        help="Include all extra coefficients through rank seven, and ranks eight and nine on X8",
    )
    p.add_argument("--output", type=Path)
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument(
        "--sample", action="store_true", help="Nonphysical integer test assignment"
    )
    g.add_argument("--values", type=Path, help="CSV with coordinate,value columns")
    a = p.parse_args()
    src = locate(a.model)
    prefix = "combined_gv" if a.gv else "combined"
    names = coordinates(src, a.rank, prefix)
    if a.values:
        if a.output and a.values.resolve() == a.output.resolve():
            p.error("Choose separate input and output paths")
        rows = read(a.values)
        vals = {t["coordinate"]: int(t["value"]) for t in rows}
        if len(vals) != len(rows) or vals.keys() != names.keys():
            p.error("Supply each coordinate exactly once")
    else:
        vals = {z: (-1) ** i * (1 + i % 7) for i, z in enumerate(sorted(names))}
    rows = list(
        assignment(
            src, a.model, a.rank, vals, a.gv, "longer" if a.longer else a.extended
        )
    )
    print(
        a.model,
        a.rank,
        prefix,
        "sample" if a.sample else "assignment",
        len(vals),
        Counter(z[5] for z in rows),
    )
    if a.output:
        write(
            a.output,
            "X r d j q_power status assigned_Omega assigned_multicover assigned_bar_Omega",
            rows,
        )


if __name__ == "__main__":
    main()
