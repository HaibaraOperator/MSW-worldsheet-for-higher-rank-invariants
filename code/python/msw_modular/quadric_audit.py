"""Compare two complete working directories before and after QUADRIC_CUTS.md."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path

from common import key, name, read, write
from restricted import folder


def run(k, prior, recent, dest):
    x = name(k)
    src = folder(x)
    out = dest / x if dest else src
    before = prior / x
    after = recent / x if recent else src

    def tables(data, tag):
        A = {key(t): t for t in read(data / f"{tag}_polar.csv")}
        Q = defaultdict(Counter)
        for t in read(data / f"{tag}_extra_terms.csv"):
            Q[key(t)][t["left"], t["right"]] += int(t["coefficient"])
        return A, Q

    rows = []
    for gv in (False, True):
        tag = "combined_gv" if gv else "combined"
        A, U = tables(before, tag)
        B, V = tables(after, tag)
        assert A.keys() == B.keys()
        for z, t in B.items():
            a = A[z]
            assert t["q_power"] == a["q_power"] and t["parameter"] == a["parameter"]
            if t == a and U.get(z) == V.get(z):
                continue
            if t["Omega"] != a["Omega"]:
                assert gv and t["Omega"] and t["source"] == "quadric_cuts"
                kind = "revision" if a["Omega"] else "added"
            elif U.get(z) != V.get(z):
                kind = "polynomial"
            else:
                assert a["source"] != t["source"] or a["multicover"] != t["multicover"]
                kind = "source" if a["source"] != t["source"] else "cover"
            delta = int(t["Omega"]) - int(a["Omega"]) if kind == "revision" else ""
            rows.append(
                (
                    x,
                    *z,
                    t["q_power"],
                    "GV" if gv else "geometry",
                    kind,
                    a["source"],
                    t["source"],
                    a["Omega"],
                    t["Omega"],
                    delta,
                )
            )
    write(
        out / "quadric_cuts_changes.csv",
        "X r d j q_power branch outcome old_source new_source old_Omega new_Omega difference",
        rows,
    )
    print(x, Counter((t[5], t[6]) for t in rows), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--before", type=Path, required=True)
    p.add_argument("--after", type=Path)
    p.add_argument("--dest", type=Path)
    a = p.parse_args()
    for k in (2, 3, 5):
        run(k, a.before, a.after, a.dest)
