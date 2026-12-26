"""Contraction and truncation tests for the continued series, see CONTINUE.md."""

from functools import cache
from math import ceil

from flint import arb, ctx

from check_period import real
from common import F, key, lead, name, sectors
from read_six import locate, records


def options(k, r):
    if r == 4:
        return 320, 78, 296, 160, 8, 1112
    if r == 5:
        return 384, 79, 278, 165, 8, 1208
    if r == 6:
        return {
            5: (492, 79, 332, 204, 8, 1320),
            3: (432, 79, 278, 173, 8, 1216),
            2: (432, 79, 255, 156, 8, 1184),
        }[k]
    raise ValueError(r)


def T(d, b):
    return (-2 * arb.pi() * d * b).exp() / (1 - (-2 * arb.pi() * d).exp())


def exponent(x):
    if x.is_zero():
        return "-inf"
    return int(x.upper().log_base(10).upper().floor().unique_fmpz()) + 1


def root(k):
    return locate(name(k))


def start(r):
    return {4: 10, 5: 7, 6: 4, 7: 4}[r]


@cache
def jets(k, r):
    stem = name(k)
    s = "j1000" if r <= 2 else "j100" if r == 3 else f"first{start(r)}"
    f = root(k) / f"{stem}_r{r}_{s}.csv"
    return {
        key(z)[1:]: F(z["bar_Omega" if r <= 2 else "bar_Omega_constant"])
        for z in records([f])
        if r > 3 or int(z["j"]) <= 100
    }


def cutoff(k, r):
    return start(r) if r > 3 else 101 - ceil(-lead(k, r, 0))


def finite(k, r, low, high):
    D = sectors(k, r)
    a = jets(k, r)
    ends = [101 if r <= 3 else ceil(-lead(k, r, d)) + start(r) for d in D]
    assert len(a) == sum(ends)
    bound = arb(0)
    for h in (low, high):
        q = (-2 * arb.pi() * h).exp()
        for d, n in zip(D, ends, strict=True):
            m = arb(0)
            for j in reversed(range(n)):
                m = m * q + real(abs(a[d, j]))
            x = m * (-2 * arb.pi() * h * real(lead(k, r, d))).exp()
            bound = bound.max(x)
    return bound


def bilinear(r, x, y):
    return sum((x[a] * y[r - a] for a in range(1, r)), arb(0))


@cache
def global_bound(k, r, quarter=False):
    b = arb(1) / 4 if quarter else arb(2) / 5
    lower = b / (b * b + arb(1) / 4)
    hence = finite(k, r, lower, 1 / b)
    norm = arb(k * r).sqrt()
    tail = norm * T(lower - b, cutoff(k, r))
    assert tail < arb(1) / 100
    prev = {a: sum(global_bound(k, a, quarter)) for a in range(1, r)}
    A = 500 * bilinear(r, prev, prev)
    B = (norm * (hence + A) + A) / (1 - tail)
    return B, A


def finite_panels(k, r, low, high, n, cut, levels, higher):
    y = {}
    eps = {}
    for a in range(1, r):
        if a < 4:
            M = global_bound(k, a, True)[0]
            d = low - arb(1) / 4
            y[a] = finite(k, a, low, high) + M * T(d, cutoff(k, a))
            eps[a] = M * T(d, 201 - ceil(-lead(k, a, 0)))
        else:
            G = global_bound(k, a)[0]
            B = arb(2) / 5
            R, alpha, m = higher[a]
            assert low >= alpha or abs(low - alpha) < arb("1e-30")
            eps[a] = arb(m).sqrt() * R + G * T(low - B, m + start(a))
            rep = root(k) / f"{name(k)}_r{a}_circle_fine.csv"
            tail = arb(0)
            rows = 0
            for t in records([rep]):
                assert abs(alpha - real(F(t["height"]))) < arb("1e-30")
                tail += abs(arb(int(t["mantissa"])) * arb(2) ** int(t["exponent"]))
                rows += 1
            assert rows == m * len(sectors(k, a))
            y[a] = finite(k, a, low, high) + tail + eps[a]
    y[r] = eps[r] = arb(0)
    err = {}
    realmax = {}
    complexmax = {}
    for a in range(1, r + 1):
        D = k * a * (a // 2) * ((a + 1) // 2)
        if a == 1:
            err[a] = eps[a]
            realmax[a] = complexmax[a] = y[a]
            continue
        assert 4**levels >= D * cut
        B = arb(D).sqrt() / (4 * arb.pi())
        ell = (1 + 2 * (arb(D) * cut).sqrt() / a) * B * 2
        realpath = (1 + arb(D).sqrt()) * B
        gaussian = 8 * B * (-arb.pi() * cut).exp()
        deriv = ell * bilinear(a, complexmax, complexmax)
        complexmax[a] = y[a] + 2 * deriv
        cross = bilinear(a, realmax, realmax)
        realmax[a] = y[a] + realpath * cross
        error = 2 * bilinear(a, err, realmax) + bilinear(a, err, err)
        err[a] = eps[a] + 6 * deriv / arb(4) ** n + gaussian * cross + realpath * error
    return err[r]


def circle(k, r, opt, higher):
    m, h, n, cut, levels, stopping = opt
    h = arb(h) / 100
    delta = h / (h * h + arb(1) / 4) - h
    a = start(r)
    rho = (-2 * arb.pi() * delta * a).exp() / (1 - (-4 * arb.pi() * delta).exp()).sqrt()
    assert rho < 1
    B = global_bound(k, r)[0]
    alias = 2 * arb(k * r).sqrt() * B * T(h - arb(2) / 5, m + a)
    R = arb(m * k * r).sqrt() * arb(stopping)
    residual = finite_panels(k, r, h, 1 / h, n, cut, levels, higher)
    total = (R + alias + 2 * arb(k * r).sqrt() * residual) / (1 - rho)
    print(
        name(k),
        r,
        "M,alias,quadrature,scaled,unscaled",
        *map(
            exponent,
            (
                B,
                alias,
                residual,
                total,
                total
                * (
                    2 * arb.pi() * h * {4: 45, 5: 25, 6: 15 if k == 5 else 11, 7: 9}[r]
                ).exp(),
            ),
        ),
        "rho",
        float(rho),
        flush=True,
    )
    higher[r] = total, h, m
    return total


def check(k, r, higher):
    """Test each integer separately against the unscaled error bound."""
    m, y, n, cut, lev, bits = options(k, r)
    p = root(k)
    stem = f"{name(k)}_r{r}"
    obs = arb(0)
    row = list(records([p / f"{stem}_circle_residual.csv"]))
    assert len(row) == m // 2 + 1
    for i, t in enumerate(row):
        assert [
            int(t[z]) for z in ["k", "r", "i", "m", "n", "cut", "levels", "bits"]
        ] == [
            k,
            r,
            i,
            m,
            n,
            cut,
            lev,
            bits,
        ]
        obs = obs.max(arb(int(t["mantissa"])) * arb(2) ** int(t["exponent"]))
    B = circle(k, r, (m, y, n, cut, lev, obs), higher)
    exact = {
        key(t): F(t["bar_Omega_constant"])
        for t in records([p / f"{stem}_extended.csv"])
    }
    maximum = arb(0)
    for t in records([p / f"{stem}_circle_fine.csv"]):
        u = key(t)
        assert F(t["height"]) == F(y, 100)
        if u not in exact:
            continue
        _, d, j = u
        exponent0 = lead(k, r, d) + j
        assert start(r) <= exponent0 < {4: 45, 5: 25, 6: 15 if k == 5 else 11}[r]
        value = arb(int(t["mantissa"])) * arb(2) ** int(t["exponent"])
        scale0 = (2 * arb.pi() * real(exponent0 * F(y, 100))).exp()
        error = abs(value * scale0 - real(exact.pop(u))) + B * scale0
        maximum = maximum.max(error)
        assert error < arb(1) / 2, (u, error)
    assert not exact
    print(name(k), r, "worst upper bound", maximum.upper().str(7), flush=True)


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--k", type=int, nargs="+", default=[2, 3, 5])
    p.add_argument("--stop", type=int, choices=(4, 5, 6), default=5)
    a = p.parse_args()
    ctx.prec = 1024
    for k in a.k:
        high = {}
        for r in range(4, a.stop + 1):
            check(k, r, high)
