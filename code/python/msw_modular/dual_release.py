"""Generate independent two-orientation tables and, on request, the GV specialization."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path

from boundary import changes
from common import ROOT, F, covers, key, lead, name, read, write
from dual_curves import extend, height, numbers, small
from dual_poly import dual
from dual_rank import calculate, witness
from dual_tests import limit, sectors
from graph_nets import coefficient, enumerate_nets
from incidence import evaluate, support
from read_boundary import coordinates as previous
from read_boundary import cover_value
from read_boundary import inputs as earlier
from read_dual import coordinates, inputs, shifts
from restricted import folder
from shared import curve, terms
from surface_flags import compute, parts, threshold


def constant(v):
    return {(): v} if v else {}


def pieces(label, u, poly):
    for mon, w in sorted(poly.items()):
        assert w and len(mon) <= 2 and type(w) is int, (mon, w)
        yield label, *u, *[curve(*z) for z in mon], *([""] * (2 - len(mon))), w


def fixed(k, src, out):
    B, _ = compute(k)
    alt, signs = changes(k, src, B)
    A = small(k, B, out)
    if k == 5:
        direct = sum(t[-1] for t in parts(5, 17, 3, 1, A))
        A[17, 3] = direct
        assert all(A[z] == v for z, v in alt.items())
    else:
        for p in (2, 3):
            enumerate_nets(p)
        A[3 * k - 1, k] = coefficient(k, A, out)
    return A, signs


def cubic(k, src, B):
    if k == 2:
        return {}
    mode = "fibre" if k == 5 else "fixed"
    rows = {}
    for t in read(src / f"cubic_{mode}.csv"):
        b = t["curve"]
        offset = int(t["multiplier"]) * B[tuple(map(int, b.split("_")[1:]))] if b else 0
        value = int(t["constant"]) + offset
        assert not t["Omega"] or value == int(t["Omega"])
        rows[key(t)] = value
    return rows


def test_table(k, sec, out):
    label = name(k)
    flags = Counter()
    rows = []
    pairs = []
    checks = []
    for u, i, E, L, why in sec:
        r, d, j = u
        h = F((r - 1) * (k * r - 2 * d), 2 * r)
        if not E:
            rows.append(
                (
                    label,
                    r,
                    d,
                    k * r - d,
                    h,
                    limit(k, r, d),
                    j - i,
                    j - 1,
                    i,
                    why,
                    *[
                        flags[z]
                        for z in (
                            "low",
                            "full_high",
                            "complement",
                            "twist_low",
                            "divide",
                            "divide0",
                            "proper_low",
                            "proper_high",
                            "kernel_low",
                            "kernel_high",
                        )
                    ],
                )
            )
            flags.clear()
            continue
        flags.update(t[0] for t in L)
        assert why == "ok" and 0 <= i and j + lead(k, r, d) < 0
        for _, x, y, c, _ in E:
            pairs.append((label, *u, i, x, y, c, support(k, r, d) - i - r * x))

    for idx, (u, i, E, L, why) in enumerate(sec):
        if not E or sec[idx + 1][2]:
            continue
        checks.extend((label, *u, i, *v) for v in L)
    write(
        out / "dual_sectors.csv",
        "X r d D threshold residual start_j last_j first_untested_loss reason low full_high complement twist_low divide divide0 proper_low proper_high kernel_low kernel_high",
        rows,
    )
    write(out / "dual_pairs.csv", "X r d j loss x y cost width", pairs)
    write(
        out / "dual_last_maps.csv",
        "X r d j loss type x y first_loss slack residual delta",
        checks,
    )


def basis_test(k, src, out, prefix, B, prior, contacts):
    """Compare both readers, reconstruct the prior parametrization and check all covers."""
    raw = coordinates(out, 10, prefix, True)
    pol = {key(t): t for t in read(out / f"{prefix}_polar.csv")}
    for sample in (1, 2):
        v = {
            p: (a * a * 11 + 7 * sample * a + sample + 9) % 97 - 48
            for a, p in enumerate(sorted(raw))
        }
        expanded = inputs(out, v, 10, prefix, True)
        for end in (3, 5, 8, 10) if sample == 1 else (4, 6, 7, 9, 10):
            basis = coordinates(out, end, prefix)
            reduced = {p: v[p] if p in v else expanded[p] for p in basis}
            full = inputs(out, reduced, end, prefix)
            assert full == {
                t["parameter"]: expanded[t["parameter"]]
                for u, t in pol.items()
                if t["parameter"] and u[0] <= end
            }
        before = previous(src, 10, prior)
        assignment = {
            p: expanded[p]
            if p.startswith("u_")
            else v[p]
            if p in v
            else B[tuple(map(int, p.split("_")[1:]))]
            for p in before
        }
        compared = earlier(src, assignment, 10, prior)
        if k == 5 and prior == "boundary":
            for t in read(src / "boundary_fibre_delta.csv"):
                u = key(t)
                p = pol[u]["parameter"]
                if not p:
                    continue
                delta = int(t["delta_Omega"])
                for z in [t["left"], t["right"]]:
                    if z:
                        delta *= assignment[z]
                compared[p] += delta
            for u, poly in contacts.items():
                p = pol[u]["parameter"]
                if not p:
                    continue
                for mon, coef in poly.items():
                    compared[p] += coef * (assignment[curve(*mon[0])] if mon else 1)
        assert compared == expanded, [
            (p, w, expanded.get(p)) for p, w in compared.items() if expanded.get(p) != w
        ][:5]
    assert len(shifts(out, 10, prefix)) == (9 if k == 5 else 0)


def publish(k, src, out, sec, rules, signs, gv, contacts=None):
    contacts = contacts or {}
    label = name(k)
    prior, prefix = ("gv", "dual_gv") if gv else ("boundary", "dual")
    B = numbers(rules)
    old = {key(t): t for t in read(src / f"{prior}_polar.csv")}
    fixed_tab = {key(t): t for t in read(src / "boundary_polar.csv")}
    cub = cubic(k, src, B)
    counted = {r: Counter() for r in range(1, 11)}
    additions = {}
    origins = {}
    pairs = defaultdict(list)
    if not gv:
        for t in read(src / "boundary_pairs.csv"):
            pairs[key(t)].append(("full", int(t["x"]), int(t["y"]), int(t["cost"]), 0))
    for u, base in old.items():
        if u in cub:
            assert base["status"] == "input"
            additions[u] = constant(cub[u])
            origins[u] = "cubic"
        elif u in pairs:
            row = terms(k, *u[:2], int(base["loss"]), pairs[u], B)
            additions[u] = row
            origins[u] = "shared"
        elif base["Omega"]:
            value = int(base["Omega"]) + (0 if gv else signs.get(u, 0))
            if u in contacts:
                assert contacts[u].keys() == {()}
                value += contacts[u][()]
            additions[u] = constant(value)
            origins[u] = base["source"]
        else:
            assert base["status"] in ("input", "dependent")
    both = []
    eq = []
    for u, i, E, L, why in sec:
        if not E:
            continue
        r, d, j = u
        base = old[u]
        assert int(base["loss"]) == i
        left, right, row = dual(k, r, d, i, E, B, rules)
        assert all(old[v]["Omega"] == "0" for v, n in covers(k, *u)), u
        if u in additions:
            assert additions[u] == row, (k, u, i, additions[u], row)
            counted[r]["overlap"] += 1
            continue
        assert base["status"] == "input"
        additions[u] = row
        origins[u] = "two_orientations"
        h = F((r - 1) * (k * r - 2 * d), 2 * r)
        eqaxis = h.denominator == 1 and h > 0 and threshold(k, k * r - d, int(h)) <= i
        if any(v[0] == "proper_high" for v in L):
            counted[r]["proper"] += 1
        if eqaxis:
            counted[r]["equal"] += 1
        counted[r]["tests"] += 1
        for key0, part in [("ordinary", left), ("complement", right)]:
            for piece in pieces(label, u, part):
                both.append((*piece[:4], key0, *piece[4:]))
        if not any(row):
            # The direct numerical test uses the two original (uncombined) lists.
            if (k * r - d, i) in B:
                val = evaluate(k, r, d, i, E, B)
                if val is not None:
                    D = k * r - d
                    v = check_high(k, r, d, i, B, D)
                    if v is not None:
                        assert val[0] + v == row.get((), 0)
            counted[r]["additional"] += 1
        eq.append(
            (
                label,
                *u,
                i,
                h,
                int(eqaxis),
                int(any(x[0] == "proper_high" for x in L)),
                left.get((), 0),
                right.get((), 0),
                len(row.keys() - {()}),
            )
        )
    full = []
    integers = {}
    direct = {}
    first = {}
    coefficients = []
    polynomials = {}
    revisions = []
    for u, b in old.items():
        r, d, j = u
        tally = counted[r]
        tally["polar"] += 1
        tally["prior"] += int(bool(b["Omega"]))
        param = b["parameter"]
        source = origins.get(u, b["source"])
        cover = cover_value(k, u, integers)
        value = bar = ""
        if u not in additions:
            status = b["status"]
            if status == "input":
                assert param and param not in direct
                direct[param] = u
            else:
                assert status == "dependent" and not param
        else:
            row = additions[u]
            if any(row):
                status = "polynomial"
                assert param and cover == "0"
                polynomials[u] = row
                coefficients.extend(pieces(label, u, row))
                for mon in row:
                    for z in mon:
                        first.setdefault(curve(*z), u)
            else:
                status = "numeric"
                value = row.get((), 0)
                assert type(value) is int and cover != "", (u, value, cover)
                integers[u] = value
                bar = F(cover) + value
                tally["nonzero"] += int(value != 0)
                before = fixed_tab[u]["Omega"]
                if before != "" and int(before) != value:
                    revisions.append(
                        (
                            label,
                            *u,
                            "parameter" if param else "fixed",
                            int(before),
                            value,
                            value - int(before),
                        )
                    )
                    if not gv or not b["Omega"] or int(b["Omega"]) != value:
                        source = "contact" if u in contacts else "fibre"
                assert not gv or not b["Omega"] or value == int(b["Omega"])
                if b["Omega"] == "":
                    tally["new"] += 1
        tally[status] += 1
        assert F(b["q_power"]) == lead(k, r, d) + j < 0
        full.append(
            (
                label,
                *u,
                b["mu"],
                b["q_power"],
                b["loss"],
                status,
                source,
                param,
                value,
                cover,
                bar,
            )
        )
    proof = []
    summary = []
    cumulative = 0
    for r, t in counted.items():
        basis = calculate(label, r, polynomials, old)
        proof.extend(basis)
        raw = sum(1 for u in first.values() if u[0] <= r)
        rank = len(basis) + sum(1 for u in direct.values() if u[0] <= r)
        assert t["numeric"] == t["prior"] + t["new"]
        assert rank >= cumulative
        assert t["polar"] == sum(
            t[z] for z in ["numeric", "polynomial", "dependent", "input"]
        )
        summary.append(
            (
                label,
                r,
                t["polar"],
                t["prior"],
                t["new"],
                t["numeric"],
                t["nonzero"],
                t["polynomial"],
                t["dependent"],
                t["input"],
                raw,
                len(basis),
                rank - cumulative,
                rank,
                t["overlap"],
                t["tests"],
                t["additional"],
                t["proper"],
                t["equal"],
            )
        )
        cumulative = rank
    coord = sorted(
        (label, *u, p, "index" if p in direct else "curve")
        for p, u in (first | direct).items()
    )
    write(out / f"{prefix}_coordinates.csv", "X r d j coordinate kind", coord)
    write(
        out / f"{prefix}_basis.csv",
        "X through step r d j coordinate method pivot diagonal",
        proof,
    )
    write(out / f"{prefix}_terms.csv", "X r d j left right coefficient", coefficients)
    write(
        out / f"{prefix}_pieces.csv", "X r d j orientation left right coefficient", both
    )
    write(
        out / f"{prefix}_tests.csv",
        "X r d j loss threshold equal_axis proper_high low_constant high_constant monomials",
        eq,
    )
    write(
        out / f"{prefix}_witness.csv",
        "X r d j equation parameter delta_Omega",
        witness(label, src, direct),
    )
    write(
        out / f"{prefix}_polar.csv",
        "X r d j mu q_power loss status source parameter Omega multicover bar_Omega",
        full,
    )
    write(
        out / f"{prefix}_summary.csv",
        "X r polar previous new numeric nonzero polynomial dependent index_inputs cumulative_raw_curves cumulative_curve_rank remaining cumulative overlap new_rows new_numeric_rows proper_high equal_axis",
        summary,
    )
    write(
        out / f"{prefix}_revisions.csv",
        "X r d j scope previous Omega difference",
        revisions,
    )
    basis_test(k, src, out, prefix, B, prior, contacts)
    print(
        label,
        prefix,
        "remaining",
        cumulative,
        "totals",
        sum(counted.values(), Counter()),
        "revised",
        len(revisions),
        flush=True,
    )


def check_high(k, r, d, i, B, D):
    from incidence import MODELS, points, sign

    e = MODELS[k][2]
    U = support(k, r, D)
    try:
        z = sum(
            (B[D, b] - sum(t[-1] for t in parts(k, D, b, limit(k, r, d), B)))
            * points(e, i - b)
            for b in range(i + 1)
        )
    except KeyError:
        return None
    return sign(U - 1) * (U - i) * z


def generate(k, out, gv_root=None, *, higher=True):
    src = folder(name(k))
    out.mkdir(exist_ok=True, parents=True)
    A, signs = fixed(k, src, out)
    h = height(k, out, higher=higher)
    sec = list(sectors(k))
    test_table(k, sec, out)
    contacts = {}
    if k == 5:
        from six_repair import correction

        before, after = correction(src, out)
        assert before == A[6, 3]
        A[6, 3] = after
    rules = extend(k, A, h, out)
    if k == 5:
        from dual_compare import audit, repair

        contacts, full = repair(src, out, A, h, sec, rules, before)
    publish(k, src, out, sec, rules, signs, False, contacts)
    if k == 5:
        audit(out, full)
    if gv_root is not None:
        from dual_gv import specialization

        B = specialization(k, gv_root, h, A, out)
        publish(k, src, out, sec, B, signs, True)
        from dual_compare import compare

        compare(k, out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dest", type=Path, default=ROOT / "basis")
    p.add_argument("--k", type=int, nargs="+", choices=[5, 3, 2], default=[5, 3, 2])
    p.add_argument("--gv-root", type=Path)
    p.add_argument(
        "--ground-only",
        action="store_true",
        help="Omit all quadric frames above the ground grade.",
    )
    args = p.parse_args()
    for k in args.k:
        generate(
            k, args.dest / name(k), gv_root=args.gv_root, higher=not args.ground_only
        )
