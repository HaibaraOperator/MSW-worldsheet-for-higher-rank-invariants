"""Combine the optional fixed-polynomial tests and recompute ranks. See COMBINED.md."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path

from common import F, covers, key, lead, name, polar, read, write
from dual_rank import calculate, witness
from read_dual import coordinates, inputs, pieces, term_rows
from restricted import folder
from shared import curve


def height_rules(
    src,
    axes,
    near,
    gv,
    residual=False,
    neutral=False,
    affine=False,
    cuts=False,
    upper=False,
    cap=False,
    mixed=False,
    growth=False,
    linked=False,
    pencils=False,
):
    """Linear expressions in unreduced curve variables."""
    values = {}
    if axes and not gv:
        values.update(
            {
                curve(int(t["degree"]), int(t["loss"])): {None: int(t["B"])}
                for t in read(src / "line_axes_height.csv")
            }
        )
        assert len(values) == 3
    for tag, enabled in (
        ("near_quadric", near),
        ("quadric_line", residual),
        ("quadric_cuts", cuts),
        ("cubic_cap", cap),
        ("mixed_cubic", mixed),
        ("prefix_cuts", growth),
        ("linked_cubic", linked),
        ("residual_pencils", pencils),
    ):
        if not enabled:
            continue
        label = tag + ("_gv" if gv else "")
        if tag == "quadric_cuts":
            # A repeated two-step flag replaces the older expression in full.
            for item in read(src / (label + ".csv")):
                key = curve(int(item["degree"]), int(item["loss"]))
                if key in values:
                    assert item["status"] in ("repeat", "revision")
                    del values[key]
        for t in read(src / (label + "_terms.csv")):
            name = curve(int(t["degree"]), int(t["loss"]))
            w = t["factor"] or None
            row = values.setdefault(name, {})
            assert w not in row
            row[w] = int(t["coefficient"])
    if neutral and not gv:
        for t in read(src / "neutral_cuts_height_terms.csv"):
            name = curve(int(t["degree"]), int(t["loss"]))
            w = t["factor"] or None
            row = values.setdefault(name, {})
            assert w not in row
            row[w] = int(t["coefficient"])
    for tag, enabled in (("gv_affine", affine), ("gv_upper", upper)):
        if not gv or not enabled:
            continue
        for t in read(src / (tag + "_terms.csv")):
            name = curve(int(t["degree"]), int(t["loss"]))
            w = t["factor"] or None
            row = values.setdefault(name, {})
            assert w not in row
            row[w] = int(t["coefficient"])
    if cap:
        # Compose the new curve equations with both earlier GV families.
        from dual_curves import lin_sum

        for z, row in values.items():
            if any(w in values for w in row):
                values[z] = lin_sum((c, values.get(w, {w: 1})) for w, c in row.items())
    assert not any(w in values for row in values.values() for w in row)
    return values


GEOMETRY_STEPS = (
    "quadric_interval",
    "quadric_overlap",
    "residual_nets",
    "octic_fourth",
    "octic_fifth",
    "marked_nets",
    "vertical_nets",
    "quintic_fourteen",
    "ten_point",
    "thirteen_mark",
    "graph_pair_mark",
    "outer_graph",
    "six_prefix",
    "seven_prefix",
    "sextic_alternating",
    "quartic_prefix",
    "mixed_marks",
    "linked_mark",
    "linked_boundary",
)
AFFINE_STEPS = {"seven_prefix", "sextic_alternating"}
INDEX_STEPS = {"six_prefix", "quartic_prefix"} | AFFINE_STEPS
STEP_MODELS = {
    "linked_boundary": (
        "X6",
        "X8",
    ),
    "quartic_prefix": (
        "X6",
        "X8",
    ),
    "sextic_alternating": ("X6",),
    "seven_prefix": ("X5",),
    "six_prefix": ("X5",),
    "graph_pair_mark": (
        "X6",
        "X8",
    ),
    "thirteen_mark": ("X5",),
    "ten_point": ("X5",),
    "quintic_fourteen": ("X5",),
    "octic_fourth": ("X8",),
    "octic_fifth": ("X8",),
    "vertical_nets": ("X6", "X8"),
}


def additional_geometry(src, base, steps, model, gv=False):
    """Compose the later curve equations, including new GV-branch inputs on X5."""
    from dual_curves import lin_sum

    def compose(expressions):
        resolved = {}
        active = set()

        def expand(v):
            if v not in expressions:
                return {v: 1}
            if v not in resolved:
                assert v not in active
                active.add(v)
                resolved[v] = lin_sum((c, expand(w)) for w, c in expressions[v].items())
                active.remove(v)
            return resolved[v]

        return {v: expand(v) for v in expressions}

    latest = {}
    values = base
    for label in steps:
        if label in INDEX_STEPS:
            continue
        if label in STEP_MODELS and model not in STEP_MODELS[label]:
            continue
        if gv and (label not in ("mixed_marks", "linked_mark") or model != "X5"):
            continue
        filename = label + ("_gv" if gv else "") + "_terms.csv"
        raw = defaultdict(dict)
        for t in read(src / filename):
            v = curve(int(t["degree"]), int(t["loss"]))
            var = t["factor"] or None
            assert v not in values and var not in raw[v]
            raw[v][var] = int(t["coefficient"])
        updated = compose(values | raw)
        latest.update((v, label) for v in updated if updated[v] != values.get(v))
        values = updated
    return values, latest


def substitute_height(
    src,
    out,
    T,
    extra,
    axes,
    near,
    gv,
    residual,
    model,
    neutral=False,
    affine=False,
    cuts=False,
    upper=False,
    cap=False,
    mixed=False,
    growth=False,
    linked=False,
    pencils=False,
    steps=(),
    applied=None,
):
    """Substitute in both multipliers of every affected polar polynomial."""
    from dual_poly import expand

    path = out / "combined_replaced.csv"
    upper = upper and cuts and affine and gv
    cap = cap and cuts
    mixed = mixed and cap
    linked = linked and growth and mixed
    pencils = pencils and linked
    growth = growth and mixed and model != "X8"
    before = height_rules(src, axes, near, gv, residual, neutral, affine, cuts, upper)
    baseline = (
        height_rules(src, axes, near, gv, residual, neutral, affine, cuts, upper, cap)
        if cap
        else before
    )
    compact = (
        height_rules(
            src, axes, near, gv, residual, neutral, affine, cuts, upper, cap, mixed
        )
        if mixed
        else baseline
    )
    refined = (
        height_rules(
            src,
            axes,
            near,
            gv,
            residual,
            neutral,
            affine,
            cuts,
            upper,
            cap,
            mixed,
            growth,
        )
        if growth
        else compact
    )
    linked_values = (
        height_rules(
            src,
            axes,
            near,
            gv,
            residual,
            neutral,
            affine,
            cuts,
            upper,
            cap,
            mixed,
            growth,
            linked,
        )
        if linked
        else refined
    )
    values = (
        height_rules(
            src,
            axes,
            near,
            gv,
            residual,
            neutral,
            affine,
            cuts,
            upper,
            cap,
            mixed,
            growth,
            linked,
            True,
        )
        if pencils
        else linked_values
    )
    values, latest = additional_geometry(
        src, values, steps if pencils else (), model, gv
    )
    if applied is not None:
        applied.update(values)
    extended = {}
    if not values:
        if not gv and path.exists():
            write(path, "X r d j source status", [])
        return extra
    changed = set()
    second = set()
    third = set()
    mixed_rows = set()
    growth_rows = set()
    link_rows = set()
    pencil_rows = set()
    seventh = set()
    sixth = set()
    upper_values = height_rules(src, False, False, gv, upper=upper)
    fifth = set()
    previous = (
        height_rules(src, axes, near, gv, residual, neutral, affine) if cuts else values
    )
    fourth = set()
    old = height_rules(src, axes, near, gv, residual)
    base = height_rules(src, axes, near, gv)
    first = height_rules(src, axes, False, gv)

    def check(u, a, b):
        for z in (a, b):
            if z in values:
                changed.add(u)
                if z in latest:
                    step = steps.index(latest[z])
                    extended[u] = max(extended.get(u, -1), step)
                if linked_values.get(z) != values[z]:
                    pencil_rows.add(u)
                if refined.get(z) != values[z]:
                    link_rows.add(u)
                if compact.get(z) != values[z]:
                    growth_rows.add(u)
                if baseline.get(z) != values[z]:
                    mixed_rows.add(u)
                if before.get(z) != values[z]:
                    seventh.add(u)
                if z in upper_values:
                    sixth.add(u)
                if z not in previous or values[z] != previous[z]:
                    fifth.add(u)
                if z not in old:
                    fourth.add(u)
                if z not in first:
                    second.add(u)
                if z not in base:
                    third.add(u)

    if not gv:
        for t in term_rows(src / "dual_terms.csv", 10):
            check(key(t), t["left"], t["right"])
    for entry in extra:
        check(entry[1:4], *entry[4:6])
    rows = defaultdict(Counter)

    def fold(u, a, b, c):
        z = tuple(t for t in (a, b) if t)
        rows[u].update(expand({z: int(c)}, values))

    if not gv:
        for t in term_rows(src / "dual_terms.csv", 10):
            if key(t) in changed:
                fold(key(t), t["left"], t["right"], t["coefficient"])
    result = []
    for entry in extra:
        if entry[1:4] in changed:
            fold(entry[1:4], *entry[4:])
        else:
            result.append(entry)
    replaced = []
    assert rows.keys() == changed
    for u in sorted(changed):
        t = T[u]
        assert t["status"] == "polynomial"
        f = {z: v for z, v in rows[u].items() if v}
        if any(f):
            for z, v in f.items():
                result.append((model, *u, *z, *([""] * (2 - len(z))), v))
        else:
            t["Omega"] = str(f.get((), 0))
            t["status"] = "numeric"
        replaced.append((model, *u, t["source"], t["status"]))
        t["source"] = (
            steps[extended[u]]
            if u in extended
            else "residual_pencils"
            if u in pencil_rows
            else "linked_cubic"
            if u in link_rows
            else "prefix_cuts"
            if u in growth_rows
            else "mixed_cubic"
            if u in mixed_rows
            else "cubic_cap"
            if u in seventh
            else "gv_upper"
            if u in sixth
            else "quadric_cuts"
            if u in fifth
            else "gv_affine"
            if gv and u in fourth
            else "neutral_cuts_height"
            if u in fourth
            else "quadric_line"
            if u in third
            else "near_quadric"
            if u in second
            else "line_axes_height"
        )
    if not gv:
        write(path, "X r d j source status", replaced)
    return result


def append_extensions(
    k,
    src,
    out,
    T,
    gv,
    pencil=True,
    alternating=True,
    axes=True,
    two_curve=True,
    two_points=True,
    further=True,
    graph_mark=True,
    quotients=True,
    third_equal=True,
    octic_middle=True,
    restriction=True,
    near=True,
    residual=True,
    forced=True,
    filtered=True,
    neutral_cuts=True,
    ordinary=True,
    section_axes=True,
    affine=True,
    outer_axes=True,
    paired=True,
    endpoint=True,
    cuts=True,
    upper=True,
    cap=True,
    split=True,
    terminal=True,
    mixed=True,
    growth=True,
    linked=True,
    pencils=True,
    steps=GEOMETRY_STEPS,
    applied=None,
):
    model = name(k)
    extra = []
    neutral = "neutral_gv" if gv else "neutral"
    frame = "frame_gv" if gv and k != 5 else "frame"
    charged = "charged_gv" if gv else "charged"
    prefix = "combined_gv" if gv else "combined"

    def insert(row, tag):
        u = key(row)
        z = T[u]
        assert row["q_power"] == z["q_power"] and row["parameter"] == z["parameter"]
        if row.get("status") == "check":
            assert row["Omega"] == z["Omega"] and row["bar_Omega"] == z["bar_Omega"]
            return
        assert z["status"] == "input" and z["parameter"] and z["Omega"] == ""
        z["source"] = tag
        if row["Omega"]:
            z["Omega"] = row["Omega"]
            z["status"] = "numeric"
        else:
            assert (
                tag
                in (
                    "charged",
                    "line_axes",
                    "further_axes",
                    "restriction_axes",
                    "forced_axes",
                    "filtered_axes",
                    "ordinary_axes",
                    "section_axes",
                    "outer_axes",
                    "paired_axes",
                    "endpoint_axes",
                    "split_axes",
                    "terminal_axes",
                )
                or not gv
            )
            z["status"] = "polynomial"

    for t in read(src / f"{neutral}_polar.csv"):
        insert(t, "neutral")
    if neutral_cuts and k in (3, 5):
        label = "neutral_cuts" + ("_gv" if gv else "")
        for t in read(src / f"{label}_polar.csv"):
            insert(t, "neutral_cuts")
        if not gv:
            for t in read(src / "neutral_cuts_terms.csv"):
                if T[key(t)]["status"] == "polynomial":
                    extra.append(
                        (model, *key(t), t["left"], t["right"], int(t["coefficient"]))
                    )
    records = read(src / f"{charged}_polar.csv")
    for t in records:
        insert(t, "charged")
    if any(t["status"] == "polynomial" for t in records):
        for t in read(src / f"{charged}_terms.csv"):
            assert (
                T[key(t)]["status"] == "polynomial" and T[key(t)]["source"] == "charged"
            )
            extra.append((model, *key(t), t["left"], t["right"], int(t["coefficient"])))
    if axes:
        families = ["line_axes"]
        if further:
            families.append("further_axes")
            if restriction:
                families.append("restriction_axes")
                if forced:
                    families.append("forced_axes")
                    if filtered and k in (3, 5):
                        families.append("filtered_axes")
                    if filtered and ordinary:
                        families.append("ordinary_axes")
                        if section_axes:
                            families.append("section_axes")
                            if outer_axes:
                                families.append("outer_axes")
                                if paired:
                                    families.append("paired_axes")
                                    if endpoint:
                                        families.append("endpoint_axes")
                                        if split:
                                            families.append("split_axes")
                                            if terminal and k != 3:
                                                families.append("terminal_axes")
        for family in families:
            label = family + ("_gv" if gv else "")
            for t in read(src / f"{label}_polar.csv"):
                if t["status"] != "check":
                    insert(t, family)
            for t in read(src / f"{label}_terms.csv"):
                assert (
                    T[key(t)]["status"] == "polynomial"
                    and T[key(t)]["source"] == family
                )
                extra.append(
                    (model, *key(t), t["left"], t["right"], int(t["coefficient"]))
                )
    additional = [(t, "cubic_frame") for t in read(src / f"{frame}.csv")]
    tag = "degree_four" if k == 5 else "degree_two"
    category = tag + ("_gv" if gv else "")
    additional.extend((t, tag) for t in read(src / f"{category}.csv"))
    if k == 5:
        case = "commuting_cubic" + ("_gv" if gv else "")
        additional.extend((t, "commuting_cubic") for t in read(src / f"{case}.csv"))
        if pencil:
            case = "pencil_point" + ("_gv" if gv else "")
            additional.extend((t, "pencil_point") for t in read(src / f"{case}.csv"))
        if alternating:
            case = "alternating" + ("_gv" if gv else "")
            additional.extend((t, "alternating") for t in read(src / f"{case}.csv"))
        if two_curve:
            case = "two_curve_frames" + ("_gv" if gv else "")
            additional.extend((t, "two_curve") for t in read(src / f"{case}.csv"))
        if two_points:
            case = "two_points" + ("_gv" if gv else "")
            additional.extend((t, "two_points") for t in read(src / f"{case}.csv"))
    if k == 2 and graph_mark:
        case = "graph_mark" + ("_gv" if gv else "")
        additional.extend((t, "graph_mark") for t in read(src / f"{case}.csv"))
    if k == 2 and quotients:
        case = "octic_quotients" + ("_gv" if gv else "")
        additional.extend((t, "octic_quotients") for t in read(src / f"{case}.csv"))
    if k == 2 and octic_middle:
        additional.extend((t, "octic_middle") for t in read(src / "octic_middle.csv"))
    if k == 5 and third_equal:
        case = "third_equal" + ("_gv" if gv else "")
        additional.extend((t, "third_equal") for t in read(src / f"{case}.csv"))
    for label in steps:
        if label in INDEX_STEPS and model in STEP_MODELS[label]:
            case = label + ("_gv" if gv and label in AFFINE_STEPS else "")
            additional.extend((t, label) for t in read(src / f"{case}.csv"))
    for t, tag in additional:
        insert(t, tag)
        if not t["Omega"]:
            assert t["curve"]
            extra.extend(
                [
                    (model, *key(t), "", "", int(t["constant"])),
                    (model, *key(t), t["curve"], "", int(t["multiplier"])),
                ]
            )
            if t.get("curve_2"):
                extra.append((model, *key(t), t["curve_2"], "", int(t["multiplier_2"])))
    if not gv:
        for t in read(src / "neutral_terms.csv"):
            if T[key(t)]["status"] == "polynomial":
                extra.append(
                    (model, *key(t), t["left"], t["right"], int(t["coefficient"]))
                )
    extra = substitute_height(
        src,
        out,
        T,
        extra,
        axes and k == 5,
        near and k == 5,
        gv,
        residual,
        model,
        neutral_cuts and k == 5,
        affine
        and section_axes
        and ordinary
        and filtered
        and forced
        and restriction
        and further
        and axes
        and residual
        and (k == 3 or (k == 5 and near)),
        cuts
        and endpoint
        and paired
        and outer_axes
        and section_axes
        and ordinary
        and filtered
        and forced
        and restriction
        and further
        and axes
        and residual
        and (k != 5 or near),
        upper,
        cap,
        mixed,
        growth,
        linked,
        pencils,
        steps,
        applied,
    )
    write(
        out / f"{prefix}_extra_terms.csv",
        "X r d j left right coefficient",
        sorted(extra),
    )


def screen(k, src, out, T, gv, septics):
    """Remove failed candidates and dependences on their numerical covers."""
    suffix = "_gv" if gv else ""
    model = name(k)
    failed = {
        key(row) for row in read(src / "twist_audit.csv") if row["outcome"] == "review"
    }
    selected = set()
    frame = {key(t): t for t in read(src / "septic_frame.csv")} if septics else {}
    applied = {}
    for u in sorted(failed):
        t = T[u]
        if t["status"] == "input":
            continue
        assert t["status"] in ("numeric", "polynomial") and t["parameter"]
        selected.add(u)
        if u in frame:
            original = t["source"]
            if not gv and original in ("residual_pencils", *GEOMETRY_STEPS):
                original = next(
                    row["source"]
                    for row in read(out / "combined_replaced.csv")
                    if key(row) == u
                )
            assert (
                u[0] == 7 and original == frame[u]["source"] and t["multicover"] == "0"
            )
            applied[u] = int(frame[u]["delta_Omega"])
            t["source"] = "septic_frame"
            if t["status"] == "numeric":
                assert t["bar_Omega"] in ("", t["Omega"])
                t["Omega"] = t["bar_Omega"] = str(int(t["Omega"]) + applied[u])
            continue
        t.update(status="input", source="twist_review", Omega="", bar_Omega="")
    for u, t in T.items():
        if any(v in selected for v, b in covers(k, *u)):
            assert t["status"] in ("input", "dependent")
            t["multicover"] = ""
    if not selected:
        return
    prefix = "combined" + suffix
    terms = [row for row in pieces(out, 10, prefix, src) if key(row) in selected]
    write(
        out / f"{prefix}_review_terms.csv",
        "X r d j left right coefficient",
        [list(row.values()) for row in terms],
    )
    path = out / f"{prefix}_extra_terms.csv"
    extra = [list(t.values()) for t in read(path) if key(t) not in selected]
    if applied:
        fixed = set()
        for row in terms:
            u = key(row)
            if u not in applied:
                continue
            assert T[u]["status"] == "polynomial"
            if not row["left"] and not row["right"]:
                assert u not in fixed
                fixed.add(u)
                row["coefficient"] = str(int(row["coefficient"]) + applied[u])
            extra.append(list(row.values()))
        assert fixed == {u for u in applied if T[u]["status"] == "polynomial"}
        extra.sort(key=lambda z: (*map(int, z[1:4]), z[4], z[5], int(z[6])))
    write(path, "X r d j left right coefficient", extra)
    if not gv:
        path = out / "combined_replaced.csv"
        replaced = (
            {key(t): list(t.values()) for t in read(path)} if path.is_file() else {}
        )
        for u in selected:
            replaced[u] = [model, *u, T[u]["source"], T[u]["status"]]
        write(path, "X r d j source status", [replaced[u] for u in sorted(replaced)])


def covered(k, T):
    changed = []
    for u, z in T.items():
        pairs = list(covers(k, *u))
        assert all(v in T and v[0] < u[0] for v, _ in pairs)
        if all(T[v]["Omega"] for v, n in pairs):
            c = sum((F(int(T[v]["Omega"]), n * n) for v, n in pairs), F(0))
            if z["multicover"]:
                assert F(z["multicover"]) == c, (u, z, c)
            else:
                changed.append(u)
            z["multicover"] = str(c)
            if z["Omega"]:
                b = F(z["Omega"]) + c
                assert not z["bar_Omega"] or F(z["bar_Omega"]) == b
                z["bar_Omega"] = str(b)
        else:
            assert not z["multicover"] and not z["Omega"]
        assert bool(z["Omega"]) == bool(z["bar_Omega"]) == (z["status"] == "numeric")
        assert F(z["q_power"]) == lead(k, *u[:2]) + u[2] < 0
    return changed


def analyze(
    k,
    src,
    out,
    gv,
    pencil=True,
    alternating=True,
    axes=True,
    two_curve=True,
    two_points=True,
    further=True,
    graph_mark=True,
    quotients=True,
    third_equal=True,
    octic_middle=True,
    restriction=True,
    near=True,
    residual=True,
    forced=True,
    filtered=True,
    neutral_cuts=True,
    ordinary=True,
    section_axes=True,
    affine=True,
    outer_axes=True,
    corrected=True,
    septics=True,
    paired=True,
    endpoint=True,
    cuts=True,
    upper=True,
    cap=True,
    split=True,
    terminal=True,
    mixed=True,
    growth=True,
    linked=True,
    pencils=True,
    steps=GEOMETRY_STEPS,
    applied=None,
):
    model = name(k)
    suffix = "_gv" if gv else ""
    base = "dual" + suffix
    dest = "combined" + suffix
    T = {key(t): t for t in read(src / f"{base}_polar.csv")}
    assert list(T) == [(r, *v) for r in range(1, 11) for v in polar(k, r)]
    append_extensions(
        k,
        src,
        out,
        T,
        gv,
        pencil,
        alternating,
        axes,
        two_curve,
        two_points,
        further,
        graph_mark,
        quotients,
        third_equal,
        octic_middle,
        restriction,
        near,
        residual,
        forced,
        filtered,
        neutral_cuts,
        ordinary,
        section_axes,
        affine,
        outer_axes,
        paired and corrected,
        endpoint and corrected,
        cuts and corrected,
        upper and corrected,
        cap and corrected,
        split and corrected,
        terminal and corrected,
        mixed and corrected,
        growth and corrected,
        linked and corrected,
        pencils and corrected,
        steps,
        applied,
    )
    if corrected:
        screen(k, src, out, T, gv, septics)
    changed = covered(k, T)
    write(
        out / f"{dest}_polar.csv",
        list(next(iter(T.values()))),
        (z.values() for z in T.values()),
    )
    # Build polynomials only at unresolved positions. Numeric entries have been folded.
    first = {}
    equations = defaultdict(dict)
    for t in pieces(out, 10, dest, src):
        u = key(t)
        mon = tuple(
            tuple(map(int, z.split("_")[1:])) for z in [t["left"], t["right"]] if z
        )
        assert mon not in equations[u] and int(t["coefficient"])
        equations[u][mon] = int(t["coefficient"])
        for v in mon:
            first[v] = min(u, first.get(v, u))
    assert set(equations) == {u for u, z in T.items() if z["status"] == "polynomial"}
    direct = {t["parameter"]: u for u, t in T.items() if t["status"] == "input"}
    raw_rows = [(model, *v, p, "index") for p, v in direct.items()] + [
        (model, *v, curve(*p), "curve") for p, v in first.items()
    ]
    write(out / f"{dest}_coordinates.csv", "X r d j coordinate kind", sorted(raw_rows))
    proof = []
    summary = []
    previous = 0
    for r in range(1, 11):
        current = [z for u, z in T.items() if u[0] == r]
        counts = Counter(z["status"] for z in current)
        nz = sum(bool(z["Omega"]) and int(z["Omega"]) != 0 for z in current)
        basis = calculate(model, r, equations, T)
        proof.extend(basis)
        size = len(basis) + sum(u[0] <= r for u in direct.values())
        assert size >= previous
        summary.append(
            (
                model,
                r,
                len(current),
                counts["numeric"],
                nz,
                counts["numeric"] - nz,
                counts["polynomial"],
                counts["dependent"],
                counts["input"],
                len(basis),
                size - previous,
                size,
                sum(u[0] == r for u in changed),
            )
        )
        previous = size
    write(
        out / f"{dest}_basis.csv",
        "X through step r d j coordinate method pivot diagonal",
        proof,
    )
    write(
        out / f"{dest}_summary.csv",
        "X r polar numeric nonzero zeros polynomial dependent index_inputs cumulative_curve_rank remaining cumulative additional_covers",
        summary,
    )
    w = list(witness(model, src, direct))
    assert {row[1:4] for row in w} == {
        u for u, t in T.items() if t["status"] == "dependent"
    }
    write(out / f"{dest}_witness.csv", "X r d j equation parameter delta_Omega", w)
    print(
        model,
        dest,
        "numeric",
        sum(t[3] for t in summary),
        "nonzero",
        sum(t[4] for t in summary),
        "inputs",
        previous,
        "extra covers",
        len(changed),
        flush=True,
    )
    return T


def sample(out, dest):
    raw = coordinates(out, 10, dest, True)
    return {p: (7 * i * i + 11 * i + 17) % 197 - 98 for i, p in enumerate(sorted(raw))}


def verify(src, out, gv, rules):
    """Test the parametrization at every terminal rank and under projection to the base."""
    suffix = "_gv" if gv else ""
    older = "dual" + suffix
    dest = "combined" + suffix
    values = sample(out, dest)
    full = inputs(out, values, 10, dest, True, base=src)
    old = coordinates(src, 10, older, True)
    if set(old) - (full.keys() | values.keys()):
        # A later substitution can replace every visible label from an earlier step.
        # Use the equations actually applied, then compare the original index system.
        for p in set(old) - (full.keys() | values.keys()):
            values[p] = sum(c * (values[w] if w else 1) for w, c in rules[p].items())
    test = {p: full[p] if p.startswith("u_") else values[p] for p in old}
    base_values = inputs(src, test, 10, older, True)
    excluded = {
        t["parameter"]
        for t in read(out / f"{dest}_polar.csv")
        if t["source"] == "twist_review"
    }
    assert base_values.keys() == full.keys()
    assert all(base_values[p] == a for p, a in full.items() if p not in excluded)
    for r in range(1, 11):
        coords = coordinates(out, r, dest)
        table = read(out / f"{dest}_summary.csv")
        assert len(coords) == int(table[r - 1]["cumulative"])
        reduced = {p: full[p] if p.startswith("u_") else values[p] for p in coords}
        ans = inputs(out, reduced, r, dest, base=src)
        expect = {
            z["parameter"]: full[z["parameter"]]
            for z in read(out / f"{dest}_polar.csv")
            if int(z["r"]) <= r and z["parameter"]
        }
        assert ans == expect
    return full


def run(
    k,
    out,
    gv,
    check,
    pencil=True,
    alternating=True,
    axes=True,
    two_curve=True,
    two_points=True,
    further=True,
    graph_mark=True,
    quotients=True,
    third_equal=True,
    octic_middle=True,
    restriction=True,
    near=True,
    residual=True,
    forced=True,
    filtered=True,
    neutral_cuts=True,
    ordinary=True,
    section_axes=True,
    affine=True,
    outer_axes=True,
    corrected=True,
    septics=True,
    paired=True,
    endpoint=True,
    cuts=True,
    upper=True,
    cap=True,
    split=True,
    terminal=True,
    mixed=True,
    growth=True,
    linked=True,
    pencils=True,
    steps=GEOMETRY_STEPS,
):
    src = folder(name(k))
    if out is None:
        out = src
    else:
        out = out / name(k)
    applied = {}
    A = analyze(
        k,
        src,
        out,
        False,
        pencil,
        alternating,
        axes,
        two_curve,
        two_points,
        further,
        graph_mark,
        quotients,
        third_equal,
        octic_middle,
        restriction,
        near,
        residual,
        forced,
        filtered,
        neutral_cuts,
        ordinary,
        section_axes,
        affine,
        outer_axes,
        corrected,
        septics,
        paired,
        endpoint,
        cuts,
        upper,
        cap,
        split,
        terminal,
        mixed,
        growth,
        linked,
        pencils,
        steps,
        applied,
    )
    if check:
        verify(src, out, False, applied)
    if gv:
        applied_gv = {}
        B = analyze(
            k,
            src,
            out,
            True,
            pencil,
            alternating,
            axes,
            two_curve,
            two_points,
            further,
            graph_mark,
            quotients,
            third_equal,
            octic_middle,
            restriction,
            near,
            residual,
            forced,
            filtered,
            neutral_cuts,
            ordinary,
            section_axes,
            affine,
            outer_axes,
            corrected,
            septics,
            paired,
            endpoint,
            cuts,
            upper,
            cap,
            split,
            terminal,
            mixed,
            growth,
            linked,
            pencils,
            steps,
            applied_gv,
        )
        values = verify(src, out, True, applied_gv) if check else None
        for u, z in A.items():
            if z["Omega"]:
                assert (z["Omega"], z["bar_Omega"]) == (
                    B[u]["Omega"],
                    B[u]["bar_Omega"],
                )
        if check:
            factors = {
                curve(int(t["degree"]), int(t["loss"])): int(t["B"])
                for t in read(src / "dual_gv_curves.csv")
            }
            factors.update(
                {
                    p: v
                    for p, v in sample(out, "combined_gv").items()
                    if p.startswith("b_")
                }
            )
            original = coordinates(out, 10, "combined", True)
            if any(
                t["source"]
                in (
                    "gv_affine",
                    "gv_upper",
                    "cubic_cap",
                    "mixed_cubic",
                    "prefix_cuts",
                    "linked_cubic",
                    "residual_pencils",
                )
                for t in B.values()
            ):
                expressions = height_rules(
                    src,
                    False,
                    False,
                    True,
                    # The cubic substitution may replace every visible affine label.
                    affine=affine and k in (3, 5),
                    upper=affine and upper and cuts and k in (3, 5),
                    cap=any(
                        t["source"]
                        in (
                            "cubic_cap",
                            "mixed_cubic",
                            "prefix_cuts",
                            "linked_cubic",
                            "residual_pencils",
                        )
                        for t in B.values()
                    ),
                    mixed=any(
                        t["source"]
                        in (
                            "mixed_cubic",
                            "prefix_cuts",
                            "linked_cubic",
                            "residual_pencils",
                        )
                        for t in B.values()
                    ),
                    growth=k != 2
                    and any(
                        t["source"]
                        in ("prefix_cuts", "linked_cubic", "residual_pencils")
                        for t in B.values()
                    ),
                    linked=any(
                        t["source"] in ("linked_cubic", "residual_pencils")
                        for t in B.values()
                    ),
                    pencils=any(t["source"] == "residual_pencils" for t in B.values()),
                )
                if k == 5 and any(
                    t["source"] in {"mixed_marks", "linked_mark"} for t in B.values()
                ):
                    expressions, _ = additional_geometry(
                        src, expressions, steps, name(k), True
                    )
                    assert all(applied_gv[z] == v for z, v in expressions.items())
                for var in original:
                    if var in expressions:
                        assert var not in factors
                        factors[var] = sum(
                            c * (factors[u] if u else 1)
                            for u, c in expressions[var].items()
                        )
            chosen = {a: values[a] if a in values else factors[a] for a in original}
            assert inputs(out, chosen, 10, "combined", True, base=src) == values
            print(name(k), "GV and geometric equations agree", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--k", type=int, nargs="+", choices=(2, 3, 5), default=[5, 3, 2])
    p.add_argument("--dest", type=Path)
    p.add_argument("--gv", action="store_true")
    p.add_argument("--verify", action="store_true")
    p.add_argument(
        "--without-pencil",
        action="store_true",
        help="Omit the additional one-point pencil hypothesis on X5",
    )
    p.add_argument(
        "--without-alternating",
        action="store_true",
        help="Omit the additional alternating-matrix hypothesis on X5",
    )
    p.add_argument(
        "--without-line",
        action="store_true",
        help="Omit the shifted line pairs and their additional degree-28 test",
    )
    p.add_argument(
        "--without-two-curve",
        action="store_true",
        help="Omit the extra rank-three degree-two frame hypothesis on X5",
    )
    p.add_argument(
        "--without-two-points",
        action="store_true",
        help="Omit the second marked-pencil and degree-one frame hypothesis on X5",
    )
    p.add_argument(
        "--without-further-axes",
        action="store_true",
        help="Omit the positive-degree lifts beyond the original line test",
    )
    p.add_argument(
        "--without-graph-mark",
        action="store_true",
        help="Omit the additional marked graph term on X8",
    )
    p.add_argument(
        "--without-quotients",
        action="store_true",
        help="Omit the degree-two quotient term on X8",
    )
    p.add_argument(
        "--without-octic-middle",
        action="store_true",
        help="Omit the third loss in the octic middle charge",
    )
    p.add_argument(
        "--without-third-equal",
        action="store_true",
        help="Omit the extra equal-width degree-three equation on X5",
    )
    p.add_argument(
        "--without-restriction-axes",
        action="store_true",
        help="Omit the extra hyperplane restriction calculation",
    )
    p.add_argument(
        "--without-near-quadric",
        action="store_true",
        help="Omit the refined X5 height tests for degrees 40 to 49",
    )
    p.add_argument(
        "--without-quadric-line",
        action="store_true",
        help="Omit the conditional quadric plus line calculation on all three models",
    )
    p.add_argument(
        "--without-forced-axes",
        action="store_true",
        help="Omit extra grades requiring a forced hyperplane cut",
    )
    p.add_argument(
        "--without-cubic-cap",
        action="store_true",
        help="Omit the conditional cubic boundary equations",
    )
    p.add_argument(
        "--without-gv-upper",
        action="store_true",
        help="Omit the higher-degree GV derivative relations",
    )
    p.add_argument(
        "--without-quadric-cuts",
        action="store_true",
        help="Omit the short residual quadric equations",
    )
    for label in GEOMETRY_STEPS:
        p.add_argument(
            "--without-" + label.replace("_", "-"),
            action="store_true",
            help="Omit this step and later entries in the ordered list",
        )
    p.add_argument(
        "--without-residual-pencils",
        action="store_true",
        help="Omit the short linked quadrics and the extended cubic links",
    )
    p.add_argument(
        "--without-linked-cubic",
        action="store_true",
        help="Omit the residual cubic pencil and its plane stratum",
    )
    p.add_argument(
        "--without-prefix-cuts",
        action="store_true",
        help="Omit the tests on entire plane prefixes and weighted sections",
    )
    p.add_argument(
        "--without-mixed-cubic",
        action="store_true",
        help="Omit the degree 7k compact matrix and flag equations",
    )
    p.add_argument(
        "--without-terminal-axes",
        action="store_true",
        help="Omit intervals that end on the ordinary side",
    )
    p.add_argument(
        "--without-split-axes",
        action="store_true",
        help="Omit the two rank-one bounds on the hyperplane",
    )
    p.add_argument(
        "--without-endpoint-axes",
        action="store_true",
        help="Omit endpoint twists on the hyperplane restriction",
    )
    p.add_argument(
        "--without-paired-axes",
        action="store_true",
        help="Omit the two determinant-zero source tests and their additional equations",
    )
    p.add_argument(
        "--without-outer-axes",
        action="store_true",
        help="Omit the higher-degree auxiliary ideal test",
    )
    p.add_argument(
        "--without-gv-affine",
        action="store_true",
        help="Omit the partial GV recursion across remaining curve coordinates",
    )
    p.add_argument(
        "--without-section-axes",
        action="store_true",
        help="Omit the extra hyperplane section and unit denominator bounds",
    )
    p.add_argument(
        "--without-ordinary-axes",
        action="store_true",
        help="Omit extra bounds on ordinary rank-two sheaves",
    )
    p.add_argument(
        "--without-filtered-axes",
        action="store_true",
        help="Omit the refined Chern and projected curve tests",
    )
    p.add_argument(
        "--without-neutral-cuts",
        action="store_true",
        help="Omit the additional neutral slice and profile tests",
    )
    p.add_argument(
        "--without-septic-frames",
        action="store_true",
        help="Keep the four rank-seven cubic frame candidates free",
    )
    p.add_argument(
        "--before-twist",
        action="store_true",
        help="Reproduce historical proposals before the negative-twist audit",
    )
    args = p.parse_args()
    for k in args.k:
        run(
            k,
            args.dest,
            args.gv,
            args.verify,
            not args.without_pencil,
            not args.without_alternating,
            not args.without_line,
            not args.without_two_curve,
            not args.without_two_points,
            not args.without_further_axes,
            not args.without_graph_mark,
            not args.without_quotients,
            not args.without_third_equal,
            not args.without_octic_middle,
            not args.without_restriction_axes,
            not args.without_near_quadric,
            not args.without_quadric_line,
            not args.without_forced_axes,
            not args.without_filtered_axes,
            not args.without_neutral_cuts,
            not args.without_ordinary_axes,
            not args.without_section_axes,
            not args.without_gv_affine,
            not args.without_outer_axes,
            not args.before_twist,
            not args.without_septic_frames,
            not args.without_paired_axes,
            not args.without_endpoint_axes,
            not args.without_quadric_cuts,
            not args.without_gv_upper,
            not args.without_cubic_cap,
            not args.without_split_axes,
            not args.without_terminal_axes,
            not args.without_mixed_cubic,
            not args.without_prefix_cuts,
            not args.without_linked_cubic,
            not args.without_residual_pencils,
            GEOMETRY_STEPS[
                : next(
                    (
                        i
                        for i, tag in enumerate(GEOMETRY_STEPS)
                        if getattr(args, "without_" + tag)
                    ),
                    len(GEOMETRY_STEPS),
                )
            ],
        )
