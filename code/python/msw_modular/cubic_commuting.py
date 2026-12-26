"""The two-operator exclusion on the degree-two quintic cubic. See CUBIC_COMMUTING.md."""

import argparse
from collections import Counter
from math import floor
from pathlib import Path

# isort: off
from common import covers, key, lead, name, read, write
from cubic_lifts import charge, profiles, reverse, sections
from incidence import start
from neutral_frames import factors
from projection_height import first_layers
from restricted import folder


def exclusions(k, d, i):
    for slack, h in profiles(k, 3, d, start(k, 3, d) + i):
        dual = reverse(h, 6)
        need = sections(dual, 1)
        terms = ()
        if dual[0] == (1, -1) or need > slack:
            reason = "dual"
        else:
            for n, lst, reason in ((d, h, "forward"), (-d, dual, "reverse")):
                if not 2 <= lst[0][0] < 5:
                    continue
                terms = tuple(first_layers(3, n, lst))
                if all(v[1:3] == (2, 3) for v in terms):
                    break
            else:
                if dual[0] == (2, -2) and dual[1][1] == -2 * dual[1][0] and slack <= 3:
                    reason = "gap"
                    terms = ()
                else:
                    assert (k, d, i, slack) == (5, 5, 5, 0)
                    assert h == ((4, -4), (3, -6), (3, -9), (3, -12), (2, -9))
                    terms = tuple(first_layers(3, d, h))
                    assert Counter(v[1:3] for v in terms) == {(2, 3): 2, (3, 3): 2}
                    reason = "alternating"
        layers = " | ".join(" ".join(map(str, v)) for v in terms)
        yield slack, " ".join(f"{p}/{g}" for g, p in h), need, reason, layers


def solve(k, d, i, src, out, gv):
    model = name(k)
    j0 = floor(start(k, 3, d))
    u = 3, d, j0 + i
    assert not list(covers(k, *u))
    source = {key(t): t for t in read(src / "dual_polar.csv")}
    base = source[u]
    assert base["status"] == "input" and base["parameter"]
    B = factors(k, src, gv)
    if not gv:
        rows = list(exclusions(k, d, i))
        counts = Counter(x[3] for x in rows)
        assert counts == {"dual": 24, "gap": 1, "forward": 5, "reverse": 2}
        write(
            out / "commuting_cubic_profiles.csv",
            "X r d j allowance slopes dual_cost reason layers",
            ((model, *u, *row) for row in rows),
        )
    for j in range(i):
        (lo, _, _, hi, var, _, _), _, _ = charge(k, d, j, B)
        assert not var and lo + hi == int(source[3, d, j0 + j]["Omega"])
    (lo, width, diff, hi, var, _, _), parts, detail = charge(k, d, i, B)
    assert lo == sum(z[-1] for z in parts)
    assert var == ("" if gv else "b_13_4")
    ans = lo + hi
    mult = width if var else 0
    tag = "commuting_cubic_gv" if gv else "commuting_cubic"
    write(
        out / f"{tag}.csv",
        "X r d j q_power loss parameter ordinary width difference_constant complementary_constant constant curve multiplier Omega",
        [
            (
                model,
                *u,
                lead(k, 3, d) + u[2],
                i,
                base["parameter"],
                lo,
                width,
                diff,
                hi,
                ans,
                var,
                mult,
                ans if not var else "",
            )
        ],
    )
    write(
        out / f"{tag}_overlap.csv",
        "X r d j degree loss curve common points difference",
        [(model, *u, 3 * k - d, *z) for z in detail],
    )
    if not gv:
        write(
            out / "commuting_cubic_pairs.csv",
            "X r d j x y threshold loss_left width contribution",
            [(model, *u, *z) for z in parts],
        )
    print(model, u, ans, mult, var, flush=True)
    return ans, mult, B.get((3 * k - d, i))


def run(dest, gv):
    k, d, i = 5, 2, 4
    src = folder(name(k))
    out = src if dest is None else dest / name(k)
    a, b, x = solve(k, d, i, src, out, False)
    assert x is None
    if gv:
        c, m, x = solve(k, d, i, src, out, True)
        assert not m and c == a + b * x


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    args = p.parse_args()
    run(args.dest, args.gv)
