"""Evaluate the exact modular families at ranks 8–10.

The caller must supply every active polar coordinate and raw moment. These
arguments describe a specialization, not necessarily the physical solution.
Use --check for nonphysical round-trip tests or --list for argument names.
"""

import argparse
from collections import defaultdict
from pathlib import Path

from flint import fmpq, fmpz

from common import F, key, lead, name, polar, read, write
from interpolate import Inverse, periods, physical, rat, recip, scaled
from principal import Basis, Poly, Q, Z, frac, mono
from upper_forms import folder, symbol


def pullback(b, X, Y, v):
    """Compute W^{-1} v as a series with a common denominator."""
    n = b.n
    W = b.block(b.top)
    assert Q(W[0]) * X == Q([[int(i == d) for d in b.D] for i in b.D])
    A, B = X.numer_denom()
    nums, den = scaled(
        v.get(physical(b, d, t), 0) for t in range(b.cut + 1) for d in b.D
    )
    g = []
    scale = fmpz(1)
    for t in range(b.cut + 1):
        rhs = Z(n, 1, nums[n * t : n * t + n]) * scale
        for j in range(t):
            rhs -= W[t - j] * g[j]
        z = A * rhs
        if any(z[i, 0] % B for i in b.D):
            z, h = (Q(z) / B).numer_denom()
            scale *= h
            g = [u * h for u in g]
        else:
            z = Z(n, 1, [z[i, 0] // B for i in b.D])
        g.append(z)
    den *= scale
    # Each column is independent after multiplying the normalized series
    # by W^{-1}. Extract the Laurent coefficients using d log(1/J).
    L = b.top
    S = mono(3, 0, -24, L)
    U = recip(L)
    D = Poly([1]) - S.derivative().left_shift(1).mul_low(U, L + 1)
    inverse = [D]
    powers = [Poly([1])]
    for h in range(1, b.cut + 1):
        inverse.append(inverse[-1].mul_low(U, L + 1))
        powers.append(powers[-1].mul_low(S, L + 1))
    early = {}
    generated = [Z(n, 1) for _ in range(L + 1)]
    for t in range(b.cut + 1):
        c = Z(n, 1)
        z = inverse[b.cut - t]
        for h in range(t + 1):
            c += g[h] * z[t - h]
        for i in b.D:
            if c[i, 0]:
                early[i, t] = fmpq(c[i, 0], den)
        for s in range(t, L + 1):
            generated[s] += c * powers[b.cut - t][s - t]
    # Use only the independent tail rows. Subtract the early response.
    residual = {}
    for t in range(b.cut + 1, L + 1):
        value = Z(n, 1)
        for s in range(t + 1):
            value += W[t - s] * generated[s]
        for d in b.D:
            u = physical(b, d, t)
            residual[u] = rat(v.get(u, 0)) - fmpq(value[d, 0], den)
    for col, y in Y.items():
        c = sum((a * residual[z] for z, a in y.items()), fmpq(0))
        if c:
            early[col] = c
    return early


class Formula:
    def __init__(self, k, r, path=None, extra=0):
        self.b = b = Basis(k, r)
        assert (r in (8, 9, 10) or path is not None) and extra >= 0
        src = folder(k) if path else folder(k, f"r{r}_polar_terms.csv")
        self.path = base = Path(path) / name(k) if path else src
        self.pivots = [key(t)[1:] for t in read(src / "pivots.csv") if int(t["r"]) == r]
        assert len(self.pivots) == b.h
        self.prec = b.top + extra
        self.mom = {symbol(*z): z for z in periods(b, self.prec)}
        self.required = set(self.mom)
        self.terms = defaultdict(dict)
        for t in read(base / f"r{r}_polar_terms.csv"):
            w, d, j = key(t)
            z = t["source"]
            assert w == r and F(t["q_power"]) == lead(k, r, d) + j
            a, c, v = [
                F(t[keyname])
                for keyname in (
                    "bar_coefficient",
                    "cover_coefficient",
                    "Omega_coefficient",
                )
            ]
            assert a == v + c and z not in self.terms[d, j]
            assert ((d, j) in self.pivots) == (t["status"] == "dependent")
            assert (
                z == "polar_constant"
                or z.startswith("u_")
                or (z in self.mom and (d, j) in self.pivots)
            )
            self.terms[d, j][z] = (a, c)
            if z.startswith("u_"):
                self.required.add(z)
        assert set(self.terms) == set(polar(k, r))
        self.X = Q(b.n, b.n)
        self.Y = defaultdict(dict)
        for t in read(base / f"r{r}_dual.csv"):
            i, d = int(t["column"]), int(t["d"])
            h = b.T[i] - int(t["J_power"])
            w = rat(F(t["coefficient"]))
            if t["stage"] == "leading":
                assert h == b.cut and not t["j"]
                self.X[i, d] = w
            else:
                assert t["stage"] == "tail" and (i, h) in b.tail_cols
                u = (d, int(t["j"]))
                assert u not in self.pivots and u in self.terms
                self.Y[i, h][u] = w
        assert set(self.Y) == set(b.tail_cols)
        self.fixed = defaultdict(dict)
        for t in read(base / f"modular_form_r{r}.csv"):
            i = int(t["column"])
            h = b.T[i] - int(t["J_power"])
            z = t["source"]
            assert z == "polar_constant" or (z in self.mom and h > b.cut)
            assert 0 <= h <= b.T[i] and (i, h) not in self.fixed[z]
            self.fixed[z][i, h] = rat(F(t["coefficient"]))

    def evaluate(self, values, verify=True):
        need = self.required - set(values)
        bad = set(values) - self.required
        if need or bad:
            raise ValueError(
                f"Missing {len(need)} inputs, unexpected {len(bad)}. See --list."
            )
        x = {z: F(w) for z, w in values.items()}
        if any(z.startswith("u_") and v.denominator != 1 for z, v in x.items()):
            raise ValueError("Nonintegral polar coordinate")
        x["polar_constant"] = F(1)
        v = {}
        full = {}
        for u, a in self.terms.items():
            b = sum((x[z] * y for z, (y, _) in a.items()), F())
            c = sum((x[z] * y for z, (_, y) in a.items()), F())
            full[u] = (b, c, b - c)
            if u not in self.pivots:
                v[u] = b - a.get("polar_constant", (0, 0))[0]
        p = defaultdict(fmpq, pullback(self.b, self.X, self.Y, v))
        for z, g in self.fixed.items():
            for u, y in g.items():
                p[u] += rat(x[z]) * y
        mu = {u: x[z] for z, u in self.mom.items()}
        if verify:
            inv = Inverse(self.b, self.pivots, self.prec)
            series = inv.expand(p, mu)
            assert all(series[u] == a for u, (a, _, _) in full.items())
            assert all(y == 0 for (_, j), y in series.items() if j < 0)
            direct = inv.inverse(
                {u: y for u, (y, _, _) in full.items() if u not in self.pivots}, mu
            )
            assert {u: y for u, y in p.items() if y} == direct
        return {u: frac(y) for u, y in p.items() if y}, mu, full

    def test(self):
        from random import Random

        for seed in (127, 639):
            rng = Random(seed)

            def forced(rng=rng):
                return rng.choice((-1, 1)) * rng.randrange(1, 40)

            x = {
                z: F(forced(), rng.randrange(2, 32)) if z in self.mom else forced()
                for z in sorted(self.required)
            }
            self.evaluate(x)
        print(
            name(self.b.k),
            self.b.r,
            len(self.terms),
            "polar rows",
            len(self.required) - len(self.mom),
            "input indices",
            len(self.mom),
            "raw moments. Two exact tests passed.",
            flush=True,
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--k", type=int, nargs="+", default=[2, 3, 5])
    parser.add_argument(
        "--r", type=int, nargs="+", choices=[8, 9, 10], default=[8, 9, 10]
    )
    parser.add_argument("--dir")
    parser.add_argument(
        "--extra",
        type=int,
        default=0,
        help="Additional common orders beyond the polar plateau",
    )
    parser.add_argument("--out", default="specialized")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--list", action="store_true")
    mode.add_argument("--inputs", help="CSV with source,value for one model and rank")
    a = parser.parse_args()
    if a.inputs and len(a.k) * len(a.r) != 1:
        parser.error("Select one k and r")
    for k in a.k:
        for r in a.r:
            f = Formula(k, r, a.dir, a.extra)
            target = Path(a.out) / name(k)
            if a.check:
                f.test()
            elif a.list:
                write(
                    target / f"r{r}_required.csv",
                    "source value",
                    [(z, "") for z in sorted(f.required)],
                )
            else:
                vals = read(a.inputs)
                assignment = {t["source"]: F(t["value"]) for t in vals}
                if len(vals) != len(assignment):
                    raise ValueError("Duplicate inputs")
                p, m, full = f.evaluate(assignment)
                write(
                    target / f"r{r}_assigned_polynomial.csv",
                    "column J_power coefficient",
                    [(i, f.b.T[i] - t, w) for (i, t), w in sorted(p.items())],
                )
                s = Inverse(f.b, f.pivots, f.prec).expand(p, m)
                write(
                    target / f"r{r}_assigned_series.csv",
                    "d j q_power bar_Omega",
                    [
                        (d, j, lead(k, r, d) + j, w)
                        for (d, j), w in sorted(s.items())
                        if j >= 0
                    ],
                )
