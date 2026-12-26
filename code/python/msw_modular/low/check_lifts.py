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
        5: (
            "fixed",
            "fibre",
            "gv",
            "dual",
            "frame",
            "extended",
            "extended_gv",
            "point",
            "point_gv",
            "alternating",
            "alternating_gv",
            "two_curve",
            "two_curve_gv",
            "two_points",
            "two_points_gv",
            "third_equal",
            "third_equal_gv",
        ),
        3: (
            "fixed",
            "gv",
            "dual",
            "frame",
            "frame_gv",
            "extended",
            "extended_gv",
            "sextic_pencil_open",
            "sextic_pencil_open_gv",
            "sextic_pencil_restored",
            "sextic_pencil_restored_gv",
        ),
        2: (
            "fixed",
            "dual",
            "frame",
            "frame_gv",
            "extended",
            "extended_gv",
            "graph_mark",
            "graph_mark_gv",
            "quotients",
            "quotients_gv",
            "middle",
            "middle_gv",
        ),
    }[k]:
        if mode.startswith("sextic_pencil_") or mode in (
            "dual",
            "frame",
            "frame_gv",
            "extended",
            "extended_gv",
            "point",
            "point_gv",
            "alternating",
            "alternating_gv",
            "two_curve",
            "two_curve_gv",
            "two_points",
            "two_points_gv",
            "third_equal",
            "third_equal_gv",
            "graph_mark",
            "graph_mark_gv",
            "quotients",
            "quotients_gv",
            "middle",
            "middle_gv",
        ):
            extra = [
                t | {"curve": ""}
                for t in v.read(src / "dual_polar.csv")
                if t["source"] == "cubic" and t["r"] == "3"
            ]
            if mode.startswith(
                (
                    "extended",
                    "sextic_pencil_",
                    "point",
                    "alternating",
                    "two_curve",
                    "two_points",
                    "third_equal",
                    "graph_mark",
                    "quotients",
                    "middle",
                )
            ):
                suffix = "_gv" if mode.endswith("_gv") else ""
                frame = "frame" if k == 5 else f"frame{suffix}"
                case = "degree_four" if k == 5 else "degree_two"
                extra.extend(v.read(src / f"{frame}.csv"))
                extra.extend(v.read(src / f"{case}{suffix}.csv"))
                if mode.startswith("sextic_pencil_"):
                    extra.extend(v.read(src / f"{mode}.csv"))
                if mode.startswith(("graph_mark", "quotients", "middle")):
                    extra.extend(v.read(src / f"graph_mark{suffix}.csv"))
                if mode.startswith(("quotients", "middle")):
                    extra.extend(v.read(src / f"octic_quotients{suffix}.csv"))
                if mode.startswith("middle"):
                    extra.extend(v.read(src / "octic_middle.csv"))
                if k == 5:
                    extra.extend(v.read(src / f"commuting_cubic{suffix}.csv"))
                    if mode.startswith(
                        (
                            "point",
                            "alternating",
                            "two_curve",
                            "two_points",
                            "third_equal",
                        )
                    ):
                        extra.extend(v.read(src / f"pencil_point{suffix}.csv"))
                    if mode.startswith(
                        ("alternating", "two_curve", "two_points", "third_equal")
                    ):
                        extra.extend(v.read(src / f"alternating{suffix}.csv"))
                    if mode.startswith(("two_curve", "two_points", "third_equal")):
                        extra.extend(v.read(src / f"two_curve_frames{suffix}.csv"))
                    if mode.startswith(("two_points", "third_equal")):
                        extra.extend(v.read(src / f"two_points{suffix}.csv"))
                    if mode.startswith("third_equal"):
                        extra.extend(v.read(src / f"third_equal{suffix}.csv"))
            elif mode != "dual":
                extra.extend(v.read(src / f"{mode}.csv"))
        else:
            extra = v.read(src / f"cubic_{mode}.csv") if k != 2 else []
        curve = {t[z] for t in extra for z in ("curve", "curve_2") if t.get(z)}
        sols = v.expressions(src / f"modular_form_r3_{mode}.csv", k, 3)
        for active in [None, *sorted(curve)]:
            x = {c: (-7 if c == active else 0) for c in curve}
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
                    known[u] = (
                        v.Q(t["constant"])
                        + v.Q(t["multiplier"]) * x.get(t["curve"], 0)
                        + v.Q(t.get("multiplier_2", "0")) * x.get(t.get("curve_2"), 0)
                    )
            _, computed, _ = v.rank_three.affine(
                k, grade, h, low, (M, inv, known, free, dep, C), dirs
            )
            reduced = sols.copy()
            for b in curve:
                reduced["constant"] = [
                    u + x[b] * y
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
