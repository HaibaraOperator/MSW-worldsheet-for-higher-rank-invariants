"""Certify how many uniform nonnegative orders determine each combined chart one rank at a time."""

import argparse
from collections import Counter, defaultdict
from math import ceil
from pathlib import Path
from time import perf_counter

from flint import fmpz

from common import F, key, name, read, write
from cusp_basis import load
from order_rank import PRIME, check_exact, joint, series, widths
from principal import Basis
from read_dual import pieces
from read_six import locate

MODES = ("combined", "combined_gv")


def eliminate(v, pivots):
    out = defaultdict(F)
    for a, w in v.items():
        if w:
            out[a] += F(w)
    for a, row in pivots.items():
        t = out.pop(a, 0)
        if t:
            for b, x in row.items():
                out[b] -= t * x
    return {a: x for a, x in out.items() if x}


def add_pivot(w, pivots, a):
    assert a not in pivots and w[a]
    pivots[a] = {z: x / w[a] for z, x in w.items() if z != a}


class Charts:
    def __init__(self, src, mode):
        self.mode = mode
        self.info = {int(t["r"]): t for t in read(src / f"{mode}_summary.csv")}
        self.proof = read(src / f"{mode}_basis.csv")
        self.poly = {
            key(t)
            for t in read(src / f"{mode}_polar.csv")
            if t["status"] == "polynomial"
        }
        self.linear = {u: {} for u in self.poly}
        self.factors = defaultdict(set)
        self.pairs = defaultdict(set)
        for t in pieces(src, 10, mode):
            u = key(t)
            if u not in self.poly:
                continue
            a, b = t["left"], t["right"]
            if b:
                assert a and int(t["coefficient"])
                self.factors[u].update((a, b))
                self.pairs[u].add((a, b))
            elif a:
                assert a not in self.linear[u]
                self.linear[u][a] = int(t["coefficient"])
        assert all(self.linear[u] or self.factors[u] for u in self.poly)
        self.tests = {r: self.solve(r) for r in range(2, 11)}

    def solve(self, r):
        """Verify the triangular choices, then eliminate the remaining linear relations over Q."""
        ready = set()
        pivots = {}
        linear_rows = set()
        for t in self.proof:
            if int(t["through"]) != r:
                continue
            u = key(t)
            a = t["pivot"]
            assert u[0] <= r and u in self.poly
            assert self.factors[u] <= ready
            row = {z: x for z, x in self.linear[u].items() if z not in ready}
            if t["method"] == "triangular":
                assert not pivots and row == {a: F(t["diagonal"])} and row[a]
                assert a == t["coordinate"]
                ready.add(a)
            else:
                assert t["method"] == "linear"
                w = eliminate(row, pivots)
                assert w[a] == F(t["diagonal"])
                add_pivot(w, pivots, a)
                linear_rows.add(u)
        for u in self.poly:
            if u[0] <= r:
                assert self.factors[u] <= ready
                assert (set(self.linear[u]) <= ready) == (u not in linear_rows)
        assert len(ready) + len(pivots) == int(self.info[r]["cumulative_curve_rank"])
        return ready, pivots

    def directions(self, r):
        """Curve responses at rank r after all strictly lower primitive coefficients are fixed."""
        known, pivots = self.tests[r - 1]
        cur = sorted(u for u in self.poly if u[0] == r)
        axes = defaultdict(dict)
        special = set()
        for u in cur:
            w = eliminate(
                {z: x for z, x in self.linear[u].items() if z not in known}, pivots
            )
            for z, x in w.items():
                axes[z][u[1:]] = x
            for a, b in self.pairs[u]:
                # Even the exceptional rows are affine at fixed lower values.
                assert a in known or b in known
                if a not in known or b not in known:
                    special.add(u[1:])
        # These unit vectors also cover any change in the exceptional linear coefficients.
        A = {}
        basis = []
        occ = Counter(z for g in axes.values() for z in g)
        candidates = [*axes.values(), *({z: F(1)} for z in sorted(special))]
        for raw in sorted(candidates, key=len):
            w = eliminate(raw, A)
            if w:
                add_pivot(w, A, min(w, key=lambda z: (occ[z], z[1], z[0])))
                basis.append(raw)
        d = int(self.info[r]["cumulative_curve_rank"]) - int(
            self.info[r - 1]["cumulative_curve_rank"]
        )
        assert d == len(A), (r, d, len(A), len(special))
        assert len(cur) == int(self.info[r]["polynomial"])
        return d, basis, len(special)


def run(k, r, src, chart, p, exact):
    clock = perf_counter()
    X = name(k)
    b = Basis(k, r)
    m, pivots, A, _ = load(src, b)
    flags = [int(d in dict(pivots)) for d in b.D]
    h = widths(src, b, m)
    N = sum(h)
    d, axes, extra = chart.directions(r)
    assert N + d == int(chart.info[r]["remaining"])
    curves = [{(m[z] + b.off[z] - j, z): v for (z, j), v in w.items()} for w in axes]
    B = ceil((N + d) / b.n)
    assert B == ceil((N + len(curves)) / b.n)
    L = max([max(h)] + [i + 1 for w in curves for i, z in w]) + B + 2
    Y = series(b, m, A, L, p)
    if exact:
        check_exact(b, m, A, Y, L, p)
    q, u, v, selected, minor = joint(b, flags, h, Y, p, curves)
    print(
        X,
        r,
        chart.mode,
        "curves",
        d,
        len(axes),
        extra,
        "orders",
        B,
        "ranks",
        u,
        v,
        round(perf_counter() - clock, 2),
        flush=True,
    )
    if q != B or u != (B - 1) * b.n or v != N + len(curves):
        raise ArithmeticError((X, r, p, "inconclusive rank test", q, u, v))
    return [
        X,
        r,
        chart.mode,
        b.n,
        N,
        d,
        N + d,
        extra,
        len(curves),
        p,
        B - 1,
        u,
        B,
        v,
        v - u,
        selected,
        minor,
    ]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("k", type=int, nargs="+", choices=(2, 3, 5))
    ap.add_argument("--prime", type=int, default=PRIME)
    ap.add_argument("--dest", type=Path, required=True)
    ap.add_argument("--start", type=int, default=3)
    ap.add_argument("--stop", type=int, default=10)
    ap.add_argument("--fast", action="store_true")
    ap.add_argument("--mode", choices=MODES, nargs="+", default=MODES)
    a = ap.parse_args()
    if not fmpz(a.prime).is_prime() or a.prime < 5 or not 3 <= a.start <= a.stop <= 10:
        ap.error("Use a prime above three and ranks three through ten")
    for k in a.k:
        src = locate(name(k))
        result = []
        for mode in a.mode:
            chart = Charts(src, mode)
            for r in range(a.start, a.stop + 1):
                result.append(run(k, r, src, chart, a.prime, not a.fast))
            del chart
        write(
            a.dest / name(k) / "order_curves.csv",
            "X r mode sectors indices curve_increment remaining exceptional_rows curve_span prime before before_rank sufficient sufficient_rank last_sector_count last_sectors determinant_mod_prime",
            sorted(result),
        )


if __name__ == "__main__":
    main()
