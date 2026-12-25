"""Test the rank 8–10 projector on previously reconstructed lower series."""

from tempfile import TemporaryDirectory

from common import F, key, name, read
from interpolate import Inverse, decompose
from read_upper import Formula
from upper_forms import build, folder, symbol


def verify(k, r):
    with TemporaryDirectory() as tmp:
        build(k, r, tmp)
        f = Formula(k, r, tmp)
    src = folder(k)
    h = {4: 10, 5: 7, 6: 4, 7: 4}[r]
    path = src / f"{name(k)}_r{r}_first{h}.csv"
    jet = {key(t)[1:]: F(t["bar_Omega_constant"]) for t in read(path)}
    poly, mu = decompose(Inverse(f.b, f.pivots), jet)
    x = {z: 0 for z in f.required if z.startswith("u_")}
    x.update({symbol(i, t): v for (i, t), v in mu.items()})
    p, m, values = f.evaluate(x)
    assert p == {u: v for u, v in poly.items() if v} and m == mu
    assert all(jet[u] == b for u, (b, c, y) in values.items())
    print(
        name(k),
        r,
        len(p),
        len(mu),
        "reconstructed raw polynomial and moments",
        flush=True,
    )


if __name__ == "__main__":
    import sys

    for k in (2, 3, 5):
        for r in map(int, sys.argv[1:] or [4, 5, 6]):
            verify(k, r)
