"""Exact elimination and modular pivot witnesses at each terminal rank."""

from collections import Counter

from common import F, key, read
from shared import curve


def calculate(label, r, polys, raw):
    """First triangular, then linear. No numerical specialization enters the rank."""
    rows = {u: row for u, row in polys.items() if u[0] <= r}
    proof = []
    ready = set()
    pending = set(rows)
    while pending:
        before = len(ready)
        alive = set()
        for u in sorted(pending):
            row = rows[u]
            more = {z for m in row for z in m if z not in ready}
            if not more:
                continue
            if len(more) == 1:
                (z,) = more
                if (z,) in row and not any(len(m) == 2 and z in m for m in row):
                    proof.append(
                        (
                            label,
                            r,
                            len(proof) + 1,
                            *u,
                            curve(*z),
                            "triangular",
                            curve(*z),
                            row[(z,)],
                        )
                    )
                    ready.add(z)
                    continue
            alive.add(u)
        pending = alive
        if len(ready) == before:
            break
    # Every remaining quadratic involves only recovered variables. A linear
    # combination can be left as the original free integer index if the
    # coefficient rows have full row rank over Q.
    piv = {}
    for u in sorted(pending):
        assert all(set(m) <= ready for m in rows[u] if len(m) == 2)
        linear = Counter(
            {m[0]: v for m, v in rows[u].items() if len(m) == 1 and m[0] not in ready}
        )
        while any(linear.values()):
            z = max(x for x in linear if linear[x])
            a = linear[z]
            if z not in piv:
                piv[z] = {b: F(w, a) for b, w in linear.items() if w}
                proof.append(
                    (
                        label,
                        r,
                        len(proof) + 1,
                        *u,
                        raw[u]["parameter"],
                        "linear",
                        curve(*z),
                        a,
                    )
                )
                break
            linear.update({b: -a * w for b, w in piv[z].items()})
    assert len(piv) == len(pending)
    assert len(ready) + len(piv) == len(proof)
    return proof


def witness(label, src, direct):
    weights = {key(t): t for t in read(src / "weights.csv")}
    for t in read(src / "restricted_witness.csv"):
        u = key(t)
        col = "w" + t["equation"]
        assert F(weights[u][col]) == 1
        options = [
            (-F(weights[q][col]), p)
            for p, q in direct.items()
            if q[0] == u[0] and q in weights and F(weights[q][col] or 0)
        ]
        w, p = min(options, key=lambda a: (abs(a[0]), a[1]))
        yield label, *u, t["equation"], p, w
