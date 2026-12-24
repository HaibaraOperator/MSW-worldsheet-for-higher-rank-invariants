"""Check the inequalities in FOUR.md using upper enclosures in Arb."""

from flint import arb, ctx

from common import ROOT, F, key, lead, name, read
from export import directory, found
from panels import real
from principal import Basis
from response import maps


def finite(k, r):
    if r < 3:
        file = directory(k) / f"{name(k)}_r{r}_j1000.csv"
    else:
        file = ROOT / "basis" / "extra" / f"{name(k)}_r3_j200.csv"
    jet = {key(t)[1:]: F(t["bar_Omega"]) for t in read(file) if int(t["j"]) <= 200}
    assert len(jet) == 201 * (1 + k * r // 2)
    return jet


def bound(t, Y):
    return sum(v * (-arb.pi() * 2 * real(a) * Y).exp() for a, v in t)


def interval(t, a, b):
    upper = bound(t, real(a)).max(bound(t, real(b)))
    return upper.upper()


def tail(L, y):
    a = -arb.pi() * 2 * real(y)
    return ((a * real(L)).exp() / (1 - a.exp())).upper()


def check(k):
    ctx.prec = 192
    # All-component sums bound the largest individual component on each strip.
    for r in [1, 2, 3]:
        terms = [
            (lead(k, r, d) + j, abs(real(x))) for (d, j), x in finite(k, r).items()
        ]
        high = interval(terms, F(4, 5), 4)
        outer = interval(terms, F(63, 100), F(7, 5))
        inner = interval(terms, F(433, 500), 1)
        assert high < 10 ** [0, 26, 66, 132][r]
        assert outer < 10 ** [0, 11, 27, 54][r]
        assert inner < 10 ** [0, 8, 20, 40][r]
        assert min(lead(k, r, d) + 201 for d in range(k * r // 2 + 1)) > 189
        M = 10 ** [0, 30, 70, 145][r]
        assert M * tail(189, F(4, 5) - F(1, 4)) < 1
        assert M * tail(189, F(63, 100) - F(1, 4)) < 1
        assert M * tail(189, F(433, 500) - F(1, 4)) < arb("1e-160")
    known = found(k)
    targets, upper, _, _ = maps(k, 4, known, 10)
    assert len(targets) == Basis(k, 4).h + 10 * (2 * k + 1)
    for z, row in zip(targets, upper):
        terms = [(-lead(k, 4, d) - j, abs(real(c))) for (d, j), c in row.items()]
        terms += [(-lead(k, 4, z[0]) - z[1], arb(1))]
        assert interval(terms, F(98, 100), F(5, 3)) < 10**51
        assert interval(terms, F(63, 100), F(7, 5)) < 10**51
        assert min(1 - lead(k, 4, d) for d in range(2 * k + 1)) > 12
    assert 40 * tail(12, F(38, 100)) < arb("1e-9")
    assert tail(12, F(3, 100)) < 7
    # Derivative and eta bounds of the normalized V-series.
    for r in (2, 3, 4):
        b = Basis(k, r)
        assert b.n <= 11 and b.K <= 480 and max(b.p) <= F(5, 2)
        assert max(abs(b.N - 24 * t) for t in b.T) <= 64
    q = (-arb.pi() * 2 * real(F(433, 500))).exp()
    assert 10**92 * (4 * q) ** 201 / (1 - 4 * q) < arb("1e-210")
    assert 4 * (-arb.pi() * 140).exp() < arb("1e-189")
    t = arb(6) / 4**256
    assert 10**22 * t < arb("1e-130")
    assert 10**35 * t + 2 * 10**12 * arb("1e-130") < arb("1e-117")
    assert 10**54 * t + 2 * 10**12 * arb("1e-117") + 4 * 10**25 * arb("1e-130") < arb(
        "1e-98"
    )
    assert 8 * arb(10) ** 130 / 2**560 < arb("1e-36")
    print(name(k), "analytic bounds passed", flush=True)


if __name__ == "__main__":
    for k in (2, 3, 5):
        check(k)
