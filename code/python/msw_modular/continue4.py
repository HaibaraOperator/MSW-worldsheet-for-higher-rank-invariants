"""Extend the rank-four family, checking the independent circle grids."""

from common import ROOT, integral, key, lead, name, read, sectors, write
from export import directory, found, label
from extend_four import fourth
from flint import arb, ctx
from four import cover, lower
from response import maps

from contour import fixed, load, real


def tails(k, r, stop, tag, start):
    C, Y, _ = load(k, r, tag, start)
    j0, _ = fixed(k, r, start)
    return {
        (d, j + i): v * (2 * arb.pi() * real(Y * (lead(k, r, d) + j + i))).exp()
        for d, j in enumerate(j0)
        for i, v in enumerate(C[d][: stop - start])
    }


def file4(k):
    return ROOT / "basis" / "extra" / f"{name(k)}_r4_extended.csv"


def extend(k, stop=45):
    ctx.prec = 960
    directory(k)
    known = found(k)
    orig = fourth(k)
    R = {key(z)[1:]: z for z in orig}
    fields = list(orig[0])[9:]
    low = lower(k)
    closed = tails(k, 4, stop, "fine", 10)
    test = tails(k, 4, stop, "middle", 10)
    target, U, D, _ = maps(k, 4, known, stop)
    print(name(k), len(target), "affine rows", flush=True)
    extra = []
    errors = [0.0, 0.0]
    for u, w, y in zip(target, U, D, strict=True):
        d, j = u
        c = cover(k, (4, d, j), low)
        if u in closed:
            x = closed[u] - real(c)
            n = int((x + arb(1) / 2).floor().unique_fmpz())
            e = float(abs(x - n).upper())
            trial = float(abs(test[u] - real(c) - n).upper())
            errors = [max(errors[0], e), max(errors[1], trial)]
            assert e < 1e-10 and trial < 0.1, (k, u, e, trial)
        else:
            n = int(R[u]["Omega_constant"])
        coeff = {}
        for r, weights in ((3, y), (4, w)):
            for z, p in weights.items():
                if (r, *z) not in known and p:
                    coeff[label(r, *z)] = integral(p)
        assert not (coeff.keys() - set(fields))
        out = [name(k), 4, d, (-d) % (4 * k), j, lead(k, 4, d) + j, n + c, c, n] + [
            coeff.get(a, 0) for a in fields
        ]
        if u in R:
            assert list(map(str, out)) == list(R[u].values())
        if u in closed:
            extra.append(out)
    assert len(extra) == (stop - 10) * len(sectors(k, 4))
    write(file4(k), list(orig[0]), extra)
    print(name(k), "rank-four extra", len(extra), "distance", errors, flush=True)


def all4(k):
    return fourth(k, False) + read(file4(k))


if __name__ == "__main__":
    import sys

    for k in map(int, sys.argv[1:]):
        extend(k)
