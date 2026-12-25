"""Propagate just the audited X5 sign variation, leaving independent inputs fixed."""

import argparse
from collections import defaultdict
from time import perf_counter

from charges import back, binary, lift, load_kernel, tensor
from common import ROOT, F, integral, key, lead, polar, read, sectors, write
from export import data, directory, found
from interpolate import Inverse
from principal import frac
from reduce_two import span
from response import coupling
from sixth_export import evaluate_series


def lower_edge(k, r, s, op):
    return min(
        lead(k, r, d) - lead(k, s, b) + next(i for i in range(len(g)) if g[i])
        for (d, b), g in op.items()
        if g
    )


def blocks(k, r, h, alt):
    return load_kernel(ROOT / "basis" / "extra" / f"X5_block_{r}_{h}_{int(alt)}.csv")


def run(lib, folder):
    k = 5
    src = directory(k)
    changes = {
        key(t): int(t["difference"])
        for t in read(src / "support_sign_audit.csv")
        if t["difference"] != "0"
    }
    known = found(k)
    assert len(changes) == 9 and changes.keys() <= known.keys()
    target = {}
    jets = {}
    outputs = []
    polys = []
    tic = perf_counter()
    for r, depth in [(6, 21), (7, 10), (8, 4), (9, 0)]:
        b, p, W, _ = data(k, r, known)
        wanted = [
            *polar(k, r),
            *((d, b.last[d] + b.off[d] + h) for d in b.D for h in range(1, 1 + depth)),
        ]
        L = max(j for d, j in wanted)
        inv = Inverse(b, p, b.top + depth)
        particular = defaultdict(F)

        def apply(ops, r=r, wanted=wanted, b=b, L=L):
            result = defaultdict(F)
            for s, K in zip(range(r - 1, 5, -1), ops, strict=True):
                entry = lower_edge(k, r, s, K)
                cap = max(lead(k, r, d) + j for d, j in wanted)
                assert all(
                    max(lead(k, s, e) + j for e, j in target[s] if e == d) + 1 + entry
                    > cap
                    for d in sectors(k, s)
                ), (s, entry, cap)
                g = tensor(K, jets[s], len(b.D), L)
                for u in wanted:
                    result[u] += frac(g[u[0]][u[1]])
            return result

        if r == 7:
            particular = apply([lift(coupling(k, r, L))])
        if r == 8:
            pair = lift(coupling(k, r, L))
            trial = [
                apply([pair, lift(span(k, r - 2, L, lib, alt))])
                for alt in (True, False)
            ]
            particular = trial[0]
        if r == 9:
            trial = [apply(blocks(k, r, 0, alt)) for alt in (True, False)]
            particular = trial[0]

        def recover(part, r=r, p=p, inv=inv, wanted=wanted):
            y = {
                u: changes.get((r, *u), 0) - part[u] for u in polar(k, r) if u not in p
            }
            M = inv.inverse(y)
            V = inv.expand(M)
            assert all(not v for (d, j), v in V.items() if j < 0)
            return {u: integral(V[u] + part[u]) for u in wanted}, M

        result, M = recover(particular)
        if r >= 8:
            assert result == recover(trial[1])[0]
        for u in polar(k, r):
            if u not in p:
                assert result[u] == changes.get((r, *u), 0)
        for w in W:
            assert sum(z * (result[u] - particular[u]) for u, z in w.items()) == 0
        target[r] = result
        jets[r] = evaluate_series(k, result)
        print(
            "r",
            r,
            "coefficients",
            sum(bool(v) for v in result.values()),
            "degree",
            max(j for d, j in result),
            round(perf_counter() - tic, 2),
            flush=True,
        )
        for (d, j), x in sorted(result.items()):
            if x:
                outputs.append([r, d, j, lead(k, r, d) + j, "constant", x])
        for (i, t), v in sorted(M.items()):
            if v:
                polys.append([r, i, b.T[i] - t, v])
    # The only mixed variation through rank nine has split 6+3.
    K = binary(k, 3, 6, jets[6], L, False)
    adj = back(K, W)
    low = {key(t)[1:]: t for t in read(src / "X5_r3_j100.csv")}
    for u, g in zip(p, adj, strict=True):
        assert all(y in low for y, v in g.items() if v)
        row = defaultdict(F)
        for y, v in g.items():
            if v:
                for z, a in low[y].items():
                    if z.startswith("u_") and a != "0":
                        row[z] += v * int(a)
        for z, v in sorted(row.items()):
            if v:
                outputs.append([9, *u, lead(k, 9, u[0]) + u[1], z, integral(v)])
    # Cross-check with the opposite order of the binary factors. Recover
    # the full varied homogeneous term for each of two nonzero assignments.
    for i in range(2):
        names = [z for z in next(iter(low.values())) if z.startswith("u_")]
        u3 = {
            z: (-1) ** (i + j) * (1 + (2 * i + 3 * j) % 5) for j, z in enumerate(names)
        }
        x3 = evaluate_series(
            k,
            {u: sum(t * int(row[z]) for z, t in u3.items()) for u, row in low.items()},
        )
        extra = tensor(binary(k, 6, 3, x3, L, False), jets[6], len(b.D), L)
        test = {u: v + frac(extra[u[0]][u[1]]) for u, v in particular.items()}
        updated, _ = recover(test)
        for d, j in p:
            assert updated[d, j] == sum(
                v * (1 if a == "constant" else u3[a])
                for s, e, m, w, a, v in outputs
                if s == 9 and (d, j) == (e, m)
            )
    write(folder / "sign_response.csv", "r d j q_power source delta", outputs)
    write(folder / "sign_polynomial.csv", "r column J_power delta", polys)
    print(
        "totals", len(outputs), len(polys), round(perf_counter() - tic, 2), flush=True
    )


if __name__ == "__main__":
    from pathlib import Path

    p = argparse.ArgumentParser()
    p.add_argument("--lib", default="bands.dll")
    p.add_argument("--dest", type=Path, default=Path("."))
    args = p.parse_args()
    run(args.lib, args.dest)
