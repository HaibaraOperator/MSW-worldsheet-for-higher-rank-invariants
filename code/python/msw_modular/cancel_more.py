"""Additional finite Laurent checks through the (3,1,1,1,1) term."""

from time import perf_counter

from common import ROOT, F, name, write
from fourblock import folded, series
from traces import weights, zdenom, zero

from direct5wide import raw as five
from direct332 import raw


def check(k, r, lib, lib5):
    n = len(r)
    tic = perf_counter()
    bound = F(k * sum(r), 8) + F(3 * n - 5, 24)
    for j in range(1 - n, n - 1, 2):
        V, one = (five if n == 5 else raw)(
            k, r, 0 if j == 1 - n else bound, lib5 if n == 5 else lib, j
        )
        for l, v in enumerate(V):
            for u, c, seq, den in one(v):
                if any(seq):
                    raise ArithmeticError((k, r, j, u, c, v, str(seq[0])[:50]))
            if n == 5 and l % 100 == 0:
                print(
                    name(k), r, j, l, len(V), round(perf_counter() - tic, 2), flush=True
                )
        for f in (weights, zero, zdenom, folded, series):
            f.cache_clear()
        print(
            name(k), r, j, len(V), "passed", round(perf_counter() - tic, 2), flush=True
        )
    return (
        name(k),
        " ".join(map(str, r)),
        len(V),
        bound,
        " ".join(map(str, range(1 - n, n - 1, 2))),
    )


if __name__ == "__main__":
    import sys

    for k in (2, 3, 5):
        g = [
            check(k, r, sys.argv[1], sys.argv[2])
            for r in ((3, 3, 1), (3, 2, 2), (1, 1, 1, 1), (3, 2, 1, 1), (3, 1, 1, 1, 1))
        ]
        write(
            ROOT / "basis" / "extra" / f"{name(k)}_r7_laurent.csv",
            "X charges orbits endpoint powers",
            g,
        )
