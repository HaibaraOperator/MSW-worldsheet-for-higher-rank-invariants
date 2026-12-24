"""Data-dependent inequalities for the reduced rank-five integral in FIVE.md."""

from flint import arb, ctx

from check_period import real
from common import F, lead, name, sectors
from export import found
from four_bounds import check as check_lower
from four_bounds import interval, tail
from jacobi import kernels, parts
from principal import Basis
from response import maps


def check(k):
    check_lower(k)
    ctx.prec = 192
    b = Basis(k, 5)
    assert b.n <= 13 and b.K <= 600 and max(b.p) <= F(25, 8)
    assert max(abs(b.N - 24 * t) for t in b.T) <= 64
    q = (-2 * arb.pi() * real(F(433, 500))).exp()
    assert 10**120 * (4 * q) ** 201 / (1 - 4 * q) < arb("1e-210")
    for y in (F(433, 500), F(63, 100)):
        rho = 4 * (-2 * arb.pi() * real(y)).exp()
        assert 2 * 10**50 * 10**4 * rho**201 / (1 - rho) < arb(
            "1e-205" if y > F(4, 5) else "1e-100"
        )
    assert len(parts(10 * k)) <= 3
    den, G = kernels(10 * k, 200)
    for a, H in G:
        assert a >= -1
        terms = [
            (a + j, abs(real(F(2 * int(x), den))))
            for j, x in enumerate(H.coeffs())
            if x
        ]
        assert interval(terms, F(63, 100), F(7, 5)) < 10**8
    t, U, _, _ = maps(k, 5, found(k), 7)
    for z, row in zip(t, U):
        terms = [(-lead(k, 5, d) - j, abs(real(v))) for (d, j), v in row.items()]
        terms.append((-lead(k, 5, z[0]) - z[1], arb(1)))
        assert interval(terms, F(98, 100), F(5, 3)) < 10**33
        assert interval(terms, F(63, 100), F(7, 5)) < 10**33
    assert min(1 - lead(k, 5, d) for d in sectors(k, 5)) > 19
    assert 50 * tail(19, F(38, 100)) < arb("1e-15")
    assert tail(19, F(3, 100)) < 1
    assert 4 * (-arb.pi() * 160).exp() < arb("1e-216")
    err = arb(6) / 4**256
    assert 10**72 * err + 2 * 10**12 * arb("1e-98") + 2 * 10**25 * arb(
        "1e-117"
    ) + 2 * 10**44 * arb("1e-130") < arb("1e-80")
    assert 10**20 * arb("1e-98") + arb("1e-80") < arb("1e-77")
    assert 8 * arb(10) ** 136 / 2**600 < arb("1e-43")
    print(name(k), "reduced integral bounds passed", flush=True)


if __name__ == "__main__":
    for k in (2, 3, 5):
        check(k)
