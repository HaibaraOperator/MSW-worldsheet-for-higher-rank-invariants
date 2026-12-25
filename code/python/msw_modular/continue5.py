"""Additional rank-five orders. Two circles, with both gauges for the homogeneous maps."""

import argparse

from common import ROOT, integral, key, lead, name, read, sectors, write
from export import directory, found, label
from flint import arb, ctx
from four import cover, lower
from next_two import compute
from unequal import lattice11

from continue4 import tails
from contour import real


def file5(k):
    return ROOT / "basis" / "extra" / f"{name(k)}_r5_extended.csv"


def extend(k, stop, lib):
    ctx.prec = 1050
    known = found(k)
    orig = read(directory(k) / f"{name(k)}_r5_first7.csv")
    R = {key(z)[1:]: z for z in orig}
    fields = list(orig[0])[9:]
    low = lower(k)
    closed = tails(k, 5, stop, "fine", 7)
    test = tails(k, 5, stop, "middle", 7)
    lattice11.select_alternate(True)
    target, U, D, E, _ = compute(k, stop, library=lib)
    lattice11.select_alternate(False)
    assert compute(k, stop, library=lib)[:4] == (target, U, D, E)
    print(name(k), len(target), "affine rows", flush=True)
    extra = []
    errors = [0.0, 0.0]
    for u, w, y, z in zip(target, U, D, E, strict=True):
        d, j = u
        c = cover(k, (5, d, j), low)
        if u in closed:
            x = closed[u] - real(c)
            n = int((x + arb(1) / 2).floor().unique_fmpz())
            e = float(abs(x - n).upper())
            trial = float(abs(test[u] - real(c) - n).upper())
            errors = [max(errors[0], e), max(errors[1], trial)]
            assert e < 1e-10 and trial < 0.1, (k, u, e, trial)
        else:
            n = int(R[u]["Omega_constant"])
        coeff = {}
        for r, weights in ((3, z), (4, y), (5, w)):
            for a, p in weights.items():
                if (r, *a) not in known and p:
                    coeff[label(r, *a)] = integral(p)
        assert not (coeff.keys() - set(fields))
        out = [name(k), 5, d, (-d) % (5 * k), j, lead(k, 5, d) + j, n + c, c, n] + [
            coeff.get(a, 0) for a in fields
        ]
        if u in R:
            assert list(map(str, out)) == list(R[u].values()), (k, u)
        if u in closed:
            extra.append(out)
    assert len(extra) == (stop - 7) * len(sectors(k, 5))
    write(file5(k), list(orig[0]), extra)
    print(name(k), "rank-five extra", len(extra), "distance", errors, flush=True)


def all5(k):
    return read(directory(k) / f"{name(k)}_r5_first7.csv") + read(file5(k))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("k", type=int, nargs="+")
    p.add_argument("--depth", type=int, default=25)
    p.add_argument("--bands", default="bands.dll")
    a = p.parse_args()
    for k in a.k:
        extend(k, a.depth, a.bands)
