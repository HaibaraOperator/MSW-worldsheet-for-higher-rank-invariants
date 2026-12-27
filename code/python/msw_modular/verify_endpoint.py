"""Independently enumerate sections, including the endpoint twists."""

import argparse
from collections import Counter
from pathlib import Path

from common import key, name, read
from restricted import folder
from verify_paired import inspect, sections

TOTAL = {2: (4, 9, 208, 228), 3: (11, 42, 803, 988), 5: (25, 162, 2498, 3943)}
SPECIAL = {2: (7, 2), 3: (36, 26), 5: (327, 674)}


def run(k, src):
    tag = "endpoint_axes"
    inspect(k, src, tag, TOTAL)
    sections(k, src, tag, endpoint=True)
    need = {key(t) for t in read(src / f"{tag}_polar.csv") if t["status"] != "check"}
    seen = set()
    freq = Counter()
    for t in read(src / f"{tag}_sections.csv"):
        l, v = int(t["twist"]), int(t["v"])
        assert v >= k
        if l == 0 or k * l > v:
            seen.add(key(t))
            freq[int(l > 0)] += 1
            assert int(t["euler"]) > int(t["direct"]) + int(t["dual"])
            assert int(t["max_z"]) == (v + k if l == 0 else k * l)
    assert seen == need and (freq[0], freq[1]) == SPECIAL[k]
    print(
        name(k), len(need), freq[0], "zero twists", freq[1], "upper twists", flush=True
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--dest", type=Path)
    p.add_argument("--k", nargs="+", type=int, choices=(2, 3, 5), default=(2, 3, 5))
    a = p.parse_args()
    for k in a.k:
        run(k, folder(name(k)) if a.dest is None else a.dest / name(k))
