"""Regenerate the specialized homogeneous coefficients from the rank-three linear system."""

import argparse
from pathlib import Path

import long_three as fast
import reconstruct as a
from readback import low_family

import verify as v


def check(k, grade):
    model = v.MODELS[k][0]
    src = a.ROOT.parent / "basis" / model
    if not (src / "boundary_polar.csv").exists():
        src = a.ROOT.parents[3] / "data" / model / "modular"
    h = v.primitive.expand(k, grade)
    low = v.expressions(src / f"modular_form_{model}.csv", k, 2)
    base, directions = low_family(k, src)
    earlier = [
        t
        for t in v.read(src / "boundary_polar.csv")
        if t["r"] == "3" and t["parameter"] and t["status"] == "numeric"
    ]
    for mode in {
        5: ("fixed", "fibre", "gv", "dual", "frame"),
        3: ("fixed", "gv", "dual", "frame", "frame_gv"),
        2: ("fixed", "dual", "frame", "frame_gv"),
    }[k]:
        if mode in ("dual", "frame", "frame_gv"):
            extra = [
                t | {"curve": ""}
                for t in v.read(src / "dual_polar.csv")
                if t["source"] == "cubic" and t["r"] == "3"
            ]
            if mode != "dual":
                extra.extend(v.read(src / f"{mode}.csv"))
        else:
            extra = v.read(src / f"cubic_{mode}.csv") if k != 2 else []
        curve = {t["curve"] for t in extra if t["curve"]}
        assert len(curve) <= 1
        sols = v.expressions(src / f"modular_form_r3_{mode}.csv", k, 3)
        for x in [0, -7] if curve else [0]:
            M, inv, seed, F, dep, C = base
            known = seed.copy()
            free = F.copy()
            dirs = directions.copy()
            for t in earlier + extra:
                u = int(t["d"]), int(t["j"])
                free.remove(u)
                del dirs[t["parameter"]]
                if "bar_Omega" in t:
                    known[u] = v.Q(t["bar_Omega"])
                else:
                    assert t["Omega"] == "" or t["constant"] == t["Omega"]
                    known[u] = v.Q(t["constant"]) + v.Q(t["multiplier"]) * x
            _, computed, _ = v.rank_three.affine(
                k, grade, h, low, (M, inv, known, free, dep, C), dirs
            )
            reduced = sols.copy()
            for b in curve:
                reduced["constant"] = [
                    u + x * y
                    for u, y in zip(reduced["constant"], reduced.pop(b), strict=True)
                ]
            assert reduced == computed
        print(
            model,
            mode,
            len(sols) - 1,
            "directions, exact expression verified",
            flush=True,
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--grade", type=int, default=40)
    p.add_argument("--library", type=Path)
    args = p.parse_args()
    fast.install(args.library)
    for k in (2, 3, 5):
        check(k, args.grade)
