"""Check the finite inequalities used to recover the rank-six origins."""

from flint import arb, ctx

from check_period import real
from common import F, lead, name, sectors
from export import found
from four_bounds import interval, tail
from jacobi import kernels, parts
from principal import Basis
from reduce_two import span
from response import coupling, maps


def constraints(k):
    ctx.prec = 192
    b = Basis(k, 6)
    assert b.n <= 16 and b.K <= 720 and max(b.p) <= F(15, 4)
    assert max(abs(b.N - 24 * t) for t in b.T) <= 84
    q = (-2 * arb.pi() * real(F(433, 500))).exp()
    assert 10**140 * (4 * q) ** 201 / (1 - 4 * q) < arb("1e-170")
    assert len(parts(15 * k)) <= 3
    den, G = kernels(15 * k, 200)
    for a, H in G:
        assert a >= -1
        terms = [
            (a + j, abs(real(F(2 * int(x), den))))
            for j, x in enumerate(H.coeffs())
            if x
        ]
        assert interval(terms, F(63, 100), F(7, 5)) < 10**8
    for y in (F(433, 500), F(63, 100)):
        rho = 4 * (-2 * arb.pi() * real(y)).exp()
        assert 2 * 10**60 * rho**201 / (1 - rho) < arb(
            "1e-193" if y > F(4, 5) else "1e-95"
        )
    t, U, _, _ = maps(k, 6, found(k), 4)
    for z, row in zip(t, U):
        terms = [(-lead(k, 6, d) - j, abs(real(v))) for (d, j), v in row.items()] + [
            (-lead(k, 6, z[0]) - z[1], arb(1))
        ]
        assert interval(terms, F(98, 100), F(5, 3)) < 10**21
        assert interval(terms, F(63, 100), F(7, 5)) < 10**21
    assert min(1 - lead(k, 6, d) for d in sectors(k, 6)) > 29
    assert 80 * tail(29, F(38, 100)) < arb("1e-26")
    assert tail(29, F(3, 100)) < 1
    print(name(k), "dual and basis checked", flush=True)


def distribution(k, r, H):
    den, M = H
    limits = {4: [87, 38, 30], 5: [31, 11, 9]}[r]
    logs = []
    for lo, hi in [(F(4, 5), 4), (F(63, 100), F(7, 5)), (F(433, 500), 1)]:
        values = []
        for (d, v), p in M.items():
            a = lead(k, 6, d) - lead(k, r, v)
            assert a + 253 >= 215, (k, d, v, a)
            t = [
                (a + j, abs(real(F(int(x), den))))
                for j, x in enumerate(p.coeffs())
                if x
            ]
            if t:
                values.append(interval(t, lo, hi))
        assert all(v < 10 ** limits[len(logs)] for v in values)
        logs.append(max(float(v) for v in values))
    print(name(k), r, logs, flush=True)
    return logs


def matrices(k, lib):
    distribution(k, 5, coupling(k, 6, 252))
    distribution(k, 4, span(k, 4, 252, lib, True))
    assert 80 * tail(215, F(4, 5) - F(1, 4)) < arb("1e-310")
    assert 10**100 * tail(215, F(63, 100) - F(1, 4)) < arb("1e-120")
    assert 10**100 * tail(215, F(433, 500) - F(1, 4)) < arb("1e-259")
    assert 4 * (-arb.pi() * 172).exp() < arb("1e-233")
    # Uniform bounds, also valid for the 288 point panel integrals.
    e = arb(6) / 4**256
    assert 10**22 * e < arb("1e-130")
    assert 10**35 * e + 2 * 10**12 * arb("1e-130") < arb("1e-117")
    assert 10**54 * e + 2 * 10**12 * arb("1e-117") + 4 * 10**25 * arb("1e-130") < arb(
        "1e-98"
    )
    assert 10**72 * e + 4 * 10**12 * arb("1e-98") + 2 * 10**26 * arb(
        "1e-117"
    ) + 2 * 10**45 * arb("1e-130") < arb("1e-80")
    assert 10**90 * e + 2 * 10**12 * arb("1e-80") + 10**27 * arb(
        "1e-98"
    ) + 10**46 * arb("1e-117") + 10**60 * arb("1e-130") < arb("1e-62")
    assert 10**20 * arb("1e-80") + 10**32 * arb("1e-98") + arb("1e-62") < arb("1e-59")
    assert 8 * arb(10) ** 150 / 2**656 < arb("1e-45")
    print(name(k), "rank 6 bounds passed", flush=True)


if __name__ == "__main__":
    import sys

    for k in (2, 3, 5):
        constraints(k)
        matrices(k, sys.argv[1])
