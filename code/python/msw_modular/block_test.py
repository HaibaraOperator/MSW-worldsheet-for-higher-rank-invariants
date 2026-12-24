"""Compare the general Taylor calculation to the specialized pair/triple engines."""

import sys

from charges import check
from common import ROOT, F, name, read
from direct4 import expansion
from export import directory
from fourblock import states
from unequal import lattice11, triple_h


def validate(k):
    file = ROOT / "basis" / "extra" / f"{name(k)}_checks_7.csv"
    rows = read(file)
    needed = {(s, 1, 1) for s in range(1, 9)}
    for s in range(3, 8):
        needed.update(((s, 2, 1), (s, 1, 1, 1)))
    for q in rows:
        r = tuple(int(q[t]) for t in ("a", "b", "c", "e") if q[t])
        needed.remove(r)
        n = len(r)
        assert int(q["physical_orbits"]) == len(states(k, r))
        assert q["X"] == name(k) and F(q["window"]) == F(k * sum(r), 8) + F(
            3 * n - 5, 24
        )
        assert list(map(int, q["checked_powers"].split())) == list(
            range(1 - n, n - 1, 2)
        )
    assert not needed
    (directory(k) / "block_checks.csv").write_bytes(file.read_bytes())


def compare(k, lib):
    check(k, lib)
    for h in (False, True):
        lattice11.select_alternate(h)
        for s in (1, 2, 3):
            a = expansion(k, (s, 1, 1), 3, lib)
            assert a == triple_h(k, s, 3), (k, s, h)
            b = expansion(k, (s, 1), 3, lib)
            for V, x in b.items():
                z = min(V[0], k * s * (s + 1) - V[0])
                p, f = lattice11._pair(k, s, z, 9)
                assert x == {p + i: v for i, v in enumerate(f) if v and p + i <= 3}, (
                    k,
                    s,
                    h,
                    V,
                )
    print(name(k), "agrees with specialized sums", flush=True)


if __name__ == "__main__":
    for k in (2, 3, 5):
        compare(k, sys.argv[1])
        validate(k)
