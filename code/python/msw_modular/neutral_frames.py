"""Separate neutral predictions at and above the first quadric. See NEUTRAL_FRAMES.md."""

import argparse
from math import comb
from pathlib import Path

# isort: off
from common import F, covers, integral, key, lead, name, read, write
from boundary import changes
from incidence import MODELS, P, points, sign, support
from geometry import m, lines
from fixed_quiver import quiver, cubic_point
from dual_curves import flag, quadric
from dual_tests import inspect, limit
from projection_height import test, no_section, avoid, sections, tail
from quadric_frames import residual_cost, section, top
from restricted import folder
from shared import terms, curve


def factors(k, src, gv=False):
    def values(tag):
        return {
            (int(t["degree"]), int(t["loss"])): int(t["B"])
            for t in read(src / (tag + ".csv"))
            if t["B"]
        }

    A, _ = changes(k, src, values("boundary_factors"))
    for tag in [
        "dual_small",
        "dual_six_contacts" if k == 5 else "dual_graph_nets",
        "dual_curve_flags",
    ]:
        A.update(values(tag))
    N = lines(k)
    for i in range(129):
        assert A.setdefault((0, i), int(i == 0)) == int(i == 0)
        assert A.setdefault((1, i), N * (i + 1)) == N * (i + 1)
    if gv:
        for z, v in values("dual_gv_curves").items():
            assert A.setdefault(z, v) == v, (z, v, A[z])
    return A


def quartic(k, j):
    s = m(k, 2)
    if j == 0:
        b = F(s, 4) - F(s * (s - 1) ** 2, 2)
        assert quiver(s, 2)[2][0] == b
        return b
    assert j == 1
    marked = comb(s - 1, 2) * (2 * s - 1)
    assert cubic_point(s, 2) == marked
    return -MODELS[k][2] * marked


def unmarked(k, r):
    n = k * r
    a = r // 2
    M = m(k, r - 2)
    L = m(k, 2) + top(k, n) - 2 * n
    f = P(k, n) - top(k, n)
    W = support(k, r, n) - f
    assert W == L + M
    b, lab = quadric(k, n)
    assert b == section(k, n, 0)[0]
    if r % 2 == 0:
        assert lab == "simple" and L == m(k, a) - m(k, a - 2)
        s = m(k, 2)
        assert sign(W + f - 1) * W * b == sign(s + L + W - 3) * s * L * W
    else:
        assert lab == "split" and L == 2 * (m(k, a) - m(k, a - 1))
    return b


def height_test(k, n, v):
    ok, audit = test(k, n, v)
    if ok or k != 5 or n < 45:
        return ok
    # At these two degrees, only minimal equation 6 is left after the usual tests.
    e = (n - k - 1) // 2
    a = 6
    assert 10 * n - m(k, 10) + tail(k, n, 11, n) < v
    for t in range(3, 11):
        if t == a or avoid(k, n, t, e) < v:
            continue
        if not any(z[2] == t and z[-1] == 0 for z in audit):
            return False
    unstable = max(
        avoid(k, j, b, max(-1, e - (n - j)))
        + (a - b) * j
        + avoid(k, n - j, a - b, max(-1, e - j))
        for b in range(1, a)
        for j in range(1, (b * n - 1) // a + 1)
        if 2 * a * j < 2 * b * n - k * a * b * (a - b)
    )
    if unstable >= v or not no_section(k, a, n, v, 1):
        return False
    return (a - 1) * n - m(k, a - 1) - m(k, 1) + sections(
        k, a, n, no_section_twist=1
    ) < v


def cases(k, stops, maps, rows, frames):
    model = name(k)
    for r in range(4, 11):
        n = k * r
        f = P(k, n) - top(k, n)
        if r == 4:
            stop, why = 2, "marked_matrix"
        elif r == 5:
            stop, why = 1, "split_ground"
        else:
            stop, why = residual_cost(k, n)[0], "positive_residual"
        assert stop > 0
        last = f - 1
        high = []
        for j in range(stop):
            i = f + j
            E, cert, reason = inspect(k, r, 0, i, quadric_neutral=True)
            if not E:
                why = reason
                break
            assert i + lead(k, r, 0) < 0
            if r > 4:
                ok = height_test(k, n, top(k, n) - j)
                if not ok:
                    why = "height"
                    break
                z, rec = section(k, n, j)
                if not j:
                    assert z == unmarked(k, r)
                high.append(z)
                frames.append(rec)
                W = support(k, r, n) - i
                assert W > 0
                b = (
                    sign(W + i - 1)
                    * W
                    * sum(x * points(MODELS[k][2], j - u) for u, x in enumerate(high))
                )
            else:
                assert any(t[0] == "matrix" for t in cert)
                W = ""
                b = quartic(k, j)
            for tag, x, y, c, loss, resid, delta in cert:
                if tag == "torsion_slope":
                    assert F(delta, k) - F(1, 2) > -F(r, 2) and x - y > F(
                        k * (r - 1), 2
                    )
                maps.append((model, r, i, tag, x, y, c, loss, resid, delta))
            for _, x, y, c, _ in E:
                assert x == y <= limit(k, r, 0)
                rows.append((model, r, i, x, c, i - c, support(k, r, 0) - i - r * x))
            last = i
            yield r, i, f, E, W, b, tuple(high)
        stops.append((model, r, f, last, last + 1, why))


def ordinary(k, r, i, E, B):
    """An independent sum using square series, then adding free points."""
    total = 0
    for _, x, _, c, _ in E:
        width = m(k, r) - i - r * x
        b = i - c
        u = [B[x, t] for t in range(b + 1)]
        a = [sum(v * w for v, w in zip(u, reversed(u[: d + 1]))) for d in range(b + 1)]
        total += (
            sign(width - 1 + b)
            * width
            * sum(z * points(MODELS[k][2], b - t) for t, z in enumerate(a))
        )
    return total


def verify_curve(k, n, i, high, B):
    """If available, compare the high part alone with the full curve series."""
    if not high or (n, i) not in B:
        return ""
    f = P(k, n) - top(k, n)
    h = limit(k, n // k, 0)
    for u in range(i + 1):
        row = flag(k, n, u, h)
        if any(z not in B for z in row) or (n, u) not in B:
            return ""
        rem = B[n, u] - sum(w * B[z] for z, w in row.items())
        assert rem == (0 if u < f else high[u - f]), (k, n, u, rem, high)
    return "match"


def solve(k, src, out, cases, gv, original=None, *, prefix="neutral"):
    model = name(k)
    mode = prefix + ("_gv" if gv else "")
    B = factors(k, src, gv)
    suffix = "dual_gv" if gv else "dual"
    T = {key(row): row for row in read(src / f"{suffix}_polar.csv")}
    raw = {row["coordinate"] for row in read(src / f"{suffix}_coordinates.csv")}
    result = {}
    rows = []
    polynomials = []
    for r, i, f, E, W, b, high in cases:
        u = r, 0, i
        t = T[u]
        coeff = terms(k, r, 0, i, E, B)
        c = sum((F(int(T[p]["Omega"]), d * d) for p, d in covers(k, *u)), F(0))
        if r == 4 and i == f:
            assert c == F(sign(m(k, 2) - 1) * m(k, 2), 4)
        else:
            assert not list(covers(k, *u))
        if () in coeff:
            assert isinstance(coeff[()], int)
        fixed = coeff.get((), 0)
        coeff[()] = fixed + integral(b - c)
        variables = {z for term in coeff for z in term}
        v = coeff[()] if not variables else ""
        if not variables:
            assert v == ordinary(k, r, i, E, B) + b - c
        if t["Omega"]:
            assert v == int(t["Omega"]) and v + c == F(t["bar_Omega"])
            status = "check"
        else:
            assert t["parameter"] in raw
            status = "numeric" if v != "" else "polynomial"
        if original:
            val = sum(w * prod(mon, B) for mon, w in original[u].items())
            assert v == val
        check = verify_curve(k, k * r, i, high, B)
        rows.append(
            (
                model,
                r,
                0,
                i,
                i + lead(k, r, 0),
                f,
                i - f,
                status,
                t["parameter"],
                len(variables),
                fixed,
                W,
                b,
                v,
                c,
                v + c if v != "" else "",
                check,
            )
        )
        result[u] = coeff
        if not gv:
            for term, w in sorted(coeff.items()):
                if w:
                    polynomials.append(
                        (
                            model,
                            *u,
                            *[curve(*z) for z in term],
                            *([""] * (2 - len(term))),
                            w,
                        )
                    )
    write(
        out / (mode + "_polar.csv"),
        "X r d j q_power first_quadric offset status parameter curve_inputs ordinary_constant second_width extra_bar_Omega Omega multicover bar_Omega curve_series",
        rows,
    )
    if not gv:
        write(
            out / f"{prefix}_terms.csv", "X r d j left right coefficient", polynomials
        )
    print(
        model,
        mode,
        {
            key: sum(row[7] == key for row in rows)
            for key in ["numeric", "polynomial", "check"]
        },
        "series",
        sum(bool(row[-1]) for row in rows),
        flush=True,
    )
    return result


def prod(mon, B):
    p = 1
    for z in mon:
        p *= B[z]
    return p


def run(k, out=None, gv=False):
    src = folder(name(k))
    if out is None:
        out = src
    else:
        out = out / name(k)
    stops, maps, rows, frames = [], [], [], []
    data = list(cases(k, stops, maps, rows, frames))
    write(out / "neutral_limits.csv", "X r first_quadric last_j stop_j reason", stops)
    write(
        out / "neutral_signatures.csv",
        "X r j type x y first_loss slack residual delta",
        maps,
    )
    write(out / "neutral_pairs.csv", "X r j x cost slack width", rows)
    write(
        out / "neutral_sections.csv",
        "X degree ground_loss extra_loss folded_degree grade width rank_two projective primitive_degree pair_loss primitive_frames pairs total",
        frames,
    )
    independent = solve(k, src, out, data, False)
    if gv:
        solve(k, src, out, data, True, independent)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--k", type=int, nargs="+", choices=(5, 3, 2), default=[5, 3, 2])
    p.add_argument("--dest", type=Path)
    p.add_argument(
        "--gv", action="store_true", help="also specialize from dual_gv_curves.csv"
    )
    opts = p.parse_args()
    for k in opts.k:
        run(k, opts.dest, opts.gv)
