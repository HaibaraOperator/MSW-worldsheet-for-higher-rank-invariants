"""Test all 30 principal-part maps and read back the exported relations."""

from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from random import Random

from common import MODELS, F, charge, covers, key, name, polar, read
from export import directory, found
from interpolate import Basis, Inverse, diagnostics, periods, physical


def check(k):
    known = found(k)
    root = directory(k)
    data = {
        p: read(root / (p + ".csv"))
        for p in ("polar", "pivots", "weights", "moments", "summary", "covers")
    }
    rng = Random(50000 + k)
    assert len(data["polar"]) == len(set(map(key, data["polar"])))
    assert set(map(key, data["polar"])) == {
        (r, d, j) for r in range(1, 11) for d, j in polar(k, r)
    }
    divs = [
        (*key(t), int(t["divisor"]), *(int(t["lower_" + c]) for c in ("r", "d", "j")))
        for t in data["covers"]
    ]
    assert divs == [
        (*key(t), n, *u) for t in data["polar"] for u, n in covers(k, *key(t))
    ]
    for t in data["polar"]:
        q, qh, c = charge(k, *key(t))
        assert (q, -qh, c) == (F(t["q1"]), F(t["q_power"]), int(t["chi"]))
        if key(t) in known:
            status, flag, z, b = known[key(t)]
            assert (status, flag, z, b) == (
                t["status"],
                t["flag"],
                int(t["Omega"]),
                F(t["bar_Omega"]),
            )
        else:
            assert t["Omega"] == t["bar_Omega"] == ""
            assert bool(t["parameter"]) != (t["status"] == "dependent")
    for r in range(1, 11):
        b = Basis(k, r)

        def take(p, r=r):
            return [t for t in data[p] if int(t["r"]) == r]

        (summary,) = take("summary")
        c = Counter(t["status"] for t in take("polar"))
        assert len(take("polar")) == int(summary["polar"])
        assert all(
            c[x] == int(summary[x])
            for x in ("fixed", "conditional", "modular", "dependent", "free")
        )
        pivots = [key(t)[1:] for t in take("pivots")]
        assert len(pivots) == b.h
        inv = Inverse(b, pivots, b.top + 2)
        vals = {
            u: F(rng.randint(-500, 500), rng.randint(1, 7))
            for u in polar(k, r)
            if u not in pivots
        }
        mu = {
            ij: F(rng.randint(-100, 100), rng.randint(1, 7)) for ij in periods(b, inv.L)
        }
        poly = inv.inverse(vals, mu)
        full = inv.expand(poly, mu)
        assert all(full[u] == v for u, v in vals.items())
        assert all(v == 0 for (d, j), v in full.items() if j < 0)
        for l, p in enumerate(pivots, 1):
            W = {key(t)[1:]: F(t["w" + str(l)]) for t in take("weights")}
            B = {
                (int(t["column"]), int(t["u"])): F(t["beta" + str(l)])
                for t in take("moments")
            }
            assert all(W[v] == (p == v) for v in pivots)
            assert sum(w * full[u] for u, w in W.items()) == sum(
                v * mu[ij] for ij, v in B.items()
            )
            if r >= 3:
                assert all(v.denominator == 1 for v in W.values())
        # Cross-check isolated monomials using direct E4, E6, eta products.
        for t in sorted({0, b.cut, max(b.T)}):
            subset = {i: rng.randint(1, 10) for i in b.D if b.T[i] >= t}
            direct = {(d, s): 0 for d in b.D for s in range(t, inv.L + 1)}
            for d, i, v in b.cols(t, inv.L - t):
                for s in range(t, inv.L + 1):
                    direct[d, s] += int(v[s - t]) * subset[i]
            expect = inv.expand({(i, t): v for i, v in subset.items()})
            assert all(expect[physical(b, d, s)] == v for (d, s), v in direct.items())
        if r <= 3:
            diagnostics(k, r, b.top + 6)
        print(
            name(k),
            r,
            len(vals),
            "independent slots",
            len(mu),
            "test moments OK",
            flush=True,
        )
    return len(data["polar"])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Do not disable the assertions")
    with ProcessPoolExecutor(3) as pool:
        print("verified", sum(pool.map(check, MODELS)), "polar slots")
