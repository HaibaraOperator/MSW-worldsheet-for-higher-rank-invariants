"""Finite leading-order test for the projected refined solution in BLOCKS.md."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from time import perf_counter

from common import ROOT, name, write
from direct4 import raw, states
from fourblock import folded, series
from traces import weights, zdenom, zero


def test(k, r, lib):
    n = len(r)
    # Work before multiplying by the auxiliary theta factors. Their initial
    # exponent is >= -k*sum(r)/8, for either auxiliary choice.
    t0 = perf_counter()
    count = len(states(k, r))
    window = Q(k * sum(r), 8) + Q(3 * n - 5, 24)
    for j in range(1 - n, n - 1, 2):
        top = 0 if j == 1 - n else window
        V, one = raw(k, r, top, lib, j)
        for v in V:
            for q, p, seq, den in one(v):
                if any(seq):
                    raise ArithmeticError(
                        (k, r, v, q, p, j, [str(t)[:60] for t in seq], den)
                    )
        for f in (weights, zero, zdenom, series, folded):
            f.cache_clear()
        print(
            name(k),
            r,
            "power",
            j,
            "vanishes",
            count,
            "residues",
            round(perf_counter() - t0, 2),
            flush=True,
        )
    return (
        name(k),
        *r,
        *([""] * (4 - n)),
        count,
        window,
        " ".join(map(str, range(1 - n, n - 1, 2))),
    )


def run(k, lib, smax=7):
    cases = [(1, 1, 1)]
    cases.extend((s, 1, 1) for s in range(2, smax + 2))
    # Triple blocks and all proper consecutive subblocks of (s,1,1,1).
    for s in range(3, smax + 1):
        cases.extend([(s, 2, 1), (s, 1, 1, 1)])
    output = [test(k, r, lib) for r in cases]
    write(
        ROOT / "basis" / "extra" / f"{name(k)}_checks_{smax}.csv",
        "X a b c e physical_orbits window checked_powers",
        output,
    )


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("--lib", required=True)
    p.add_argument("--k", type=int, nargs="+", default=[2, 3, 5])
    p.add_argument("--smax", type=int, default=7)
    args = p.parse_args()
    for k in args.k:
        run(k, args.lib, args.smax)
