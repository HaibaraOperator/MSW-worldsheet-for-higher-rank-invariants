"""Two additional nonnegative orders on X5, needed by the rank-six projection."""

from flint import arb, ctx

from check_period import real
from common import ROOT, F, integral, key, lead, name, read, write
from export import directory, found
from four import cover, lower
from four_bounds import interval
from response import maps


def fourth(k, extra=True):
    src = directory(k)
    t = read(src / f"{name(k)}_r4_first10.csv")
    if k == 5 and extra:
        t += read(src / "X5_r4_next2.csv")
    return t


def build(trial=False):
    k = 5
    ctx.prec = 192
    src = directory(k)

    def table(z):
        a = read(ROOT / "basis" / "extra" / f"X5_r4_{z}.csv")
        return {key(x)[1:]: x for x in a}

    lo = table("130_76")
    hi = lo if trial else table("296_256")
    known = found(k)
    low = lower(k)
    base = fourth(k, False)
    B = {key(x)[1:]: x for x in base}
    fields = list(base[0])
    target, U, D, _M = maps(k, 4, known, 12)
    assert set(target) == set(lo) == set(hi)

    def value(row, prev, z):
        p = list(map(int, z.split("_")[1:]))
        a, y = (prev, p) if len(p) == 2 else (row, p[1:])
        return integral(a.get(tuple(y), 0))

    rows = []
    for u, t, w in zip(target, U, D, strict=True):
        h = hi[u]
        assert all(lo[u][a] == b for a, b in h.items() if a != "residual")
        assert F(lo[u]["residual"]) < F(1, 10**15)
        if not trial:
            assert F(h["residual"]) < F(1, 10**40)
        d, j = u
        x = int(h["Omega_candidate"])
        c = cover(k, (4, d, j), low)
        assert c == F(h["multicover"])
        assert sum(v * F(B[a]["bar_Omega_constant"]) for a, v in t.items()) - c == F(
            h["polar_contribution"]
        )
        terms = [(-lead(k, 4, i) - l, abs(real(v))) for (i, l), v in t.items()] + [
            (-lead(k, 4, d) - j, arb(1))
        ]
        assert interval(terms, F(98, 100), F(5, 3)) < 10**60
        assert interval(terms, F(63, 100), F(7, 5)) < 10**60
        q = ["X5", 4, d, (-d) % 20, j, lead(k, 4, d) + j, x + c, c, x]
        q.extend(value(t, w, a) for a in fields[9:])
        if u in B:
            assert list(map(str, q)) == [B[u][a] for a in fields]
        else:
            assert 10 <= q[5] < 12
            rows.append(q)
    assert len(rows) == 22
    out = src / "X5_r4_next2.csv"
    if trial:
        out = ROOT / "basis" / "extra" / out.name
    write(out, fields, rows)
    print("X5 rank 4 additional rows", len(rows))


if __name__ == "__main__":
    import sys

    build("--trial" in sys.argv)
