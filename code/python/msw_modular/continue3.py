"""Extend the rank-three affine multipliers by homogeneous interpolation."""

from common import ROOT, F, integral, key, name, polar, read, write
from export import data, directory, found
from interpolate import Inverse


def extend(k):
    model = name(k)
    p = directory(k)
    src = read(p / f"{model}_r3_j100.csv")
    rows = {key(t)[1:]: t for t in src}
    fields = list(src[0])[9:]
    b, pivots, _, _ = data(k, 3, found(k))
    iv = Inverse(b, pivots, max(200 - b.off[d] for d in b.D))
    out = {}
    for a in fields:
        values = {u: int(rows[u][a]) for u in polar(k, 3) if u not in pivots}
        X = iv.expand(iv.inverse(values))
        assert all(not v for (d, j), v in X.items() if j < 0)
        assert all(X[u] == int(t[a]) for u, t in rows.items())
        out[a] = X
    calc = []
    for t in read(ROOT / "basis" / "extra" / f"{model}_r3_j200.csv"):
        u = key(t)[1:]
        z = list(t.values()) + [str(integral(out[a][u])) for a in fields]
        assert F(z[6]) == F(z[7]) + int(z[8])
        if u in rows:
            assert z == list(rows[u].values())
        else:
            calc.append(z)
    assert len(calc) == 100 * len(b.D)
    dest = p / f"{model}_r3_extended.csv"
    if dest.exists():
        assert calc == [list(t.values()) for t in read(dest)]
    write(dest, list(src[0]), calc)
    print(model, len(calc), len(fields), "verified", flush=True)


if __name__ == "__main__":
    for k in (2, 3, 5):
        extend(k)
