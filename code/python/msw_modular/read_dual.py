"""Read the two-orientation polar tables. See DUAL.md for conventions and scope."""

import argparse
import csv

from common import F, key, read
from restricted import folder


def coordinates(src, r=10, prefix="dual", raw=False):
    """Coordinate system for the indicated terminal rank."""
    if r not in range(1, 11) or prefix not in (
        "dual",
        "dual_gv",
        "combined",
        "combined_gv",
    ):
        raise ValueError((r, prefix))
    keys = {
        t["coordinate"]: key(t)
        for t in read(src / f"{prefix}_coordinates.csv")
        if int(t["r"]) <= r and (raw or t["kind"] == "index")
    }
    if not raw:
        for t in read(src / f"{prefix}_basis.csv"):
            if int(t["through"]) == r:
                p = t["coordinate"]
                assert p not in keys
                keys[p] = key(t)
    return keys


def term_rows(path, r):
    with path.open(encoding="utf-8-sig", newline="") as fp:
        for t in csv.DictReader(fp):
            if int(t["r"]) > r:
                break
            yield t


def pieces(src, r, prefix, base=None):
    if prefix == "combined":
        removed = src / "combined_replaced.csv"
        if removed.is_file():
            changed = {key(t) for t in read(removed)}
            for t in term_rows((base or src) / "dual_terms.csv", r):
                if key(t) not in changed:
                    yield t
        else:
            yield from term_rows((base or src) / "dual_terms.csv", r)
        yield from term_rows(src / "combined_extra_terms.csv", r)
    elif prefix == "combined_gv":
        yield from term_rows(src / "combined_gv_extra_terms.csv", r)
    else:
        yield from term_rows(src / f"{prefix}_terms.csv", r)


def inputs(src, values, r=10, prefix="dual", raw=False, *, base=None):
    """Free integer indices of the original modular system, without fixed-index shifts."""
    expected = coordinates(src, r, prefix, raw)
    if values.keys() != expected.keys() or not all(
        type(v) is int for v in values.values()
    ):
        raise ValueError(
            f"Expected {len(expected)} integer coordinates through rank {r}"
        )
    result = {}
    pending = {}
    for t in read(src / f"{prefix}_polar.csv"):
        z = t["parameter"]
        if int(t["r"]) > r or not z:
            continue
        if z in values:
            result[z] = values[z]
        elif t["status"] == "numeric":
            result[z] = int(t["Omega"])
        else:
            assert t["status"] == "polynomial"
            result[z] = 0
            pending[key(t)] = z
    if not pending:
        return result
    for t in pieces(src, r, prefix, base):
        u = key(t)
        if u not in pending:
            continue
        w = int(t["coefficient"])
        for z in (t["left"], t["right"]):
            if z:
                w *= values[z]
        result[pending[u]] += w
    return result


def shifts(src, r=10, prefix="dual"):
    """Fixed changes against the main calculation. Apply them to periods as well."""
    return {
        key(t): int(t["difference"])
        for t in read(src / f"{prefix.replace('combined', 'dual')}_revisions.csv")
        if t["scope"] == "fixed" and int(t["r"]) <= r
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("model", choices=["X5", "X6", "X8"])
    p.add_argument("rank", type=int, choices=range(1, 11))
    p.add_argument("--degree", type=int)
    p.add_argument("--gv", action="store_true")
    p.add_argument(
        "--combined",
        action="store_true",
        help="include additional geometric hypotheses in COMBINED.md",
    )
    p.add_argument("--numeric", action="store_true")
    p.add_argument("--basis", action="store_true")
    p.add_argument("--raw", action="store_true")
    a = p.parse_args()
    src = folder(a.model)
    prefix = ("combined" if a.combined else "dual") + ("_gv" if a.gv else "")
    if a.basis:
        print("coordinate,r,d,j")
        for z, u in sorted(coordinates(src, a.rank, prefix, a.raw).items()):
            print(z, *u, sep=",")
        return
    print("r,d,j,q_power,status,source,Omega,multicover,bar_Omega")
    for t in read(src / f"{prefix}_polar.csv"):
        r, d, j = key(t)
        if r != a.rank or a.degree is not None and d != a.degree:
            continue
        if t["status"] == "numeric":
            assert F(t["bar_Omega"]) == int(t["Omega"]) + F(t["multicover"])
        elif a.numeric:
            continue
        print(
            r,
            d,
            j,
            *(
                t[c]
                for c in (
                    "q_power",
                    "status",
                    "source",
                    "Omega",
                    "multicover",
                    "bar_Omega",
                )
            ),
            sep=",",
        )


if __name__ == "__main__":
    main()
