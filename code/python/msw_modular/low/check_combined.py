"""Re-solve the rank-three system from the combined polar polynomials."""

import argparse
import csv
from collections import defaultdict
from pathlib import Path

import long_three as fast
import reconstruct as a
from readback import low_family

import verify as v


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            if int(row["r"]) == 3:
                yield row


def check(k, grade):
    model = v.MODELS[k][0]
    src = a.ROOT.parent / "basis" / model
    if not (src / "combined_polar.csv").exists():
        src = a.ROOT.parents[3] / "data" / model / "modular"
    h = v.primitive.expand(k, grade)
    low = v.expressions(src / f"modular_form_{model}.csv", k, 2)
    base, directions = low_family(k, src)
    M, inv, seed, F, dep, C = base

    def key(row):
        return int(row["d"]), int(row["j"])

    for mode in ("combined", "combined_gv"):
        rows = {
            key(t): t
            for t in table(src / (mode + "_polar.csv"))
            if t["parameter"] and t["status"] != "input"
        }
        terms = defaultdict(list)
        replaced = {key(t) for t in table(src / "combined_replaced.csv")}
        for tag in (
            [mode + "_extra_terms", "dual_terms"]
            if mode == "combined"
            else [mode + "_extra_terms"]
        ):
            for t in table(src / (tag + ".csv")):
                u = key(t)
                if tag == "dual_terms" and u in replaced:
                    continue
                assert u in rows and rows[u]["status"] == "polynomial"
                assert not t["right"]
                terms[u].append((t["left"], int(t["coefficient"])))
        curve = {x for v0 in terms.values() for x, _ in v0 if x}
        sols = v.expressions(src / f"modular_form_r3_{mode}.csv", k, 3)
        for selected in [None, *sorted(curve)]:
            known = seed.copy()
            free = F.copy()
            dirs = directions.copy()
            for u, t in rows.items():
                free.remove(u)
                del dirs[t["parameter"]]
                if t["status"] == "numeric":
                    known[u] = v.Q(t["bar_Omega"])
                else:
                    assert terms[u]
                    known[u] = v.Q(t["multicover"]) + sum(
                        p * (1 if not y else -7 if y == selected else 0)
                        for y, p in terms[u]
                    )
            _, calculated, _ = v.rank_three.affine(
                k, grade, h, low, (M, inv, known, free, dep, C), dirs
            )
            expected = sols.copy()
            # A reduced coordinate can be the primitive index itself, even
            # when the raw coefficients use a combination of several curves.
            # Evaluate that combination in every independent specialization.
            for u, t in rows.items():
                name = t["parameter"]
                if name in expected:
                    assert t["status"] == "polynomial" and terms[u]
                    raw = known[u] - v.Q(t["multicover"])
                    expected["constant"] = [
                        r + raw * b
                        for r, b in zip(
                            expected["constant"], expected.pop(name), strict=True
                        )
                    ]
            for y in sorted(curve.intersection(expected)):
                w = -7 if y == selected else 0
                expected["constant"] = [
                    r + w * b
                    for r, b in zip(expected["constant"], expected.pop(y), strict=True)
                ]
            assert expected == calculated, (model, mode, selected)
        print(
            model,
            mode,
            len(sols) - 1,
            "directions verified,",
            len(curve) + 1,
            "exact solves",
            flush=True,
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--grade", type=int, default=42)
    p.add_argument("--library", type=Path)
    args = p.parse_args()
    fast.install(args.library)
    for k in (2, 3, 5):
        check(k, args.grade)
