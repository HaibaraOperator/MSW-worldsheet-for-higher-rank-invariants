"""Fixed-polynomial MSW calculation. No reference table is read.

Each row gives the complete rational coefficient in the specified regime.
Stop before a competing family or evaluation failure that is not resolved.
"""

from functools import cache
from math import comb, floor

from bounds import (
    both_orientations,
    check_maps,
    lift_bound,
    one_mark_test,
    primitive_eval,
    section_gap,
)
from charged_pairs import degree_two as projected_two
from charged_pairs import last_line, last_two
from charged_pairs import line as projected_line
from complement import (
    complementary_excess,
    degree_two_residual,
    first_pair,
    graph_term,
    marked_graph,
    octic_fibre,
    octic_middle_first,
    quintic_eight,
)
from cover_matrices import cover_term
from five_points import point_five
from fixed_quiver import quiver
from geometry import (
    MODELS,
    P,
    conics,
    curve_family,
    lines,
    m,
    points,
    sign,
    start,
    support,
)
from graph_incidence import (
    double_fibre,
    elliptic_pair,
    first_graph,
    larger_graph,
    neutral_three,
    next_graph,
)
from graph_matrices import (
    FURTHER_GRAPHS,
    PAIR_CHECKS,
    check_matrix,
    degree_twelve,
    elliptic_matrix,
    further_checks,
    marked_matrix,
    sextic_eleven,
)
from line_ideals import curve_factor, separates
from line_marks import joined, quadric_joined
from low_rank import (
    extra,
    marked_cubic_neutral,
    marked_cubic_targets,
    marked_line_column,
    marked_quartic_octic,
    neutral_check,
    neutral_cubic,
    neutral_quartic,
    octic_graph_check,
    octic_pencil_neutral,
    quintic_neutral_four,
    quintic_two_columns,
    sextic_two_columns,
)
from marked_poles import interval as pencil_interval
from marked_poles import projected as pencil_poles
from marked_square import marked_square, square_three
from marked_square import tests as square_tests
from middle_octic import (
    adjacent,
    checked_square,
    cubic,
    first_middle_cubic,
    marked_degree_three,
)
from middle_octic import correction as octic_middle_second
from octic_five import excess as octic_five
from octic_five import marked_cubic, marked_middle_five
from octic_pairs import pair as octic_pair
from pair_projection import double_limit, double_neutral, last_neutral
from pair_projection import neutral as projected_neutral
from pairs import correction as pair_correction
from pairs import loss as pair_loss
from pairs import marked_correction, marked_loss
from pencil import (
    complementary_pencil,
    correct,
    pencil_checks,
    quintic_seven,
    seven_boundary,
)
from pencil_marks import octic_low, quintic_four_marks, three_marks, three_marks_check
from primitive import expand
from projection import projection_test
from punctual import double_series, octic_high
from quadric import conic as residual_conic
from quadric import graph as residual_graph
from quadric import quintic_twelve
from quintic_pairs import next_charged
from quintic_pairs import window as charged_window
from sextic_pairs import projected as sextic_projected
from sextic_pairs import window as sextic_window
from two_end import quintic as quintic_sections
from two_end import sextic_five, sextic_four


@cache
def prim(k):
    return expand(k, 6)


def small_conics(k):
    if k == 5:
        if prim(k)[2][2] != -2 * conics():
            raise ArithmeticError("Primitive conic consistency failure")
        return conics()
    if k == 3:
        return prim(k)[1][2] + (MODELS[k][2] + 2) * lines(k)
    raise ValueError(k)


def twisted_cubics():
    e = MODELS[5][2]
    return prim(5)[2][3] + (e + 2) * conics() - comb(lines(5), 2)


def point_degree(k, n):
    """Maximum weight of a standard monomial on a scheme of length n."""
    if n == 0:
        return 0
    w = MODELS[k][3]
    return max(j * w + n // (j + 1) - 1 for j in range(min(n, k)))


def ground(k, r, d):
    if d == 0:
        return sign(m(k, r) - 1) * m(k, r)
    if r == 2 and d == k:
        return quiver(m(k, 1), 2)[2][0]
    base, dim = curve_family(k, d)
    V = support(k, r, d)
    return sign(dim + V - 1) * base * V


def known(k, r, d, i):
    """Previous fixed-slope windows, including exceptional low ranks."""
    e = MODELS[k][2]
    V = support(k, r, d)
    if d == 0:
        if i > max(2, r - 2):
            return None
        x = sign(V - 1) * (V - i) * points(e, i)
        if k == 2 and r in (2, 3) and i == 2:
            corr = -comb(6, 3) if r == 2 else quiver(4, 3)[3][0]
            return x + corr, "surface incidence and extra presentation", "L"
        return x, "surface with points", "D"
    if not i:
        if r == 2 and d == k:
            return ground(k, r, d), "linear square", "S"
        label = "degree-one graph" if d == 1 else "maximum-genus flags"
        return ground(k, r, d), label, "D"
    if i != 1:
        return None
    if d == 1 and (r >= 4 or k != 2):
        return sign(V - 1) * lines(k) * (V - 1) * (e + 2), "one point on a graph hull", "D"
    if k == 2 and r >= 4 and d % 2 == 0:
        return assemble(k, r, d, 1, intersection(k, d)), "one point on a flag hull", "D"
    return None


def assemble(k, r, d, i, B):
    """Point convolution, projective support dimension and its sign."""
    e = MODELS[k][2]
    V = support(k, r, d)
    if V <= i or len(B) <= i:
        raise ValueError((k, r, d, i))
    return sign(V - 1) * (V - i) * sum(points(e, i - c) * B[c] for c in range(i + 1))


def intersection(k, d):
    """Marks of length 0,1,2 on a family of complete intersections."""
    s = m(k, 1)
    e = MODELS[k][2]
    a = d // k
    b = m(k, a) - m(k, a - 1)

    def count(h1, ha):
        if a == 1:
            return comb(s - h1, 2)
        return sign(s + b - 2) * (s - h1) * (b - ha)

    # Defective pairs for H are contained in one projection fibre.
    contracted = {5: 0, 3: e, 2: 4}[k]
    low = 1 if a < MODELS[k][3] else 2
    return [
        count(0, 0),
        e * count(1, 1),
        (points(e, 2) - contracted) * count(2, 2) + contracted * count(1, low),
    ]


def short_curves(k, d):
    """Signed CM families with their marked points in the tested range."""
    N = lines(k)
    e = MODELS[k][2]
    if d == 1:
        return [N * (i + 1) for i in range(13)]
    if k == 5 and d == 2:
        C = conics()
        return [C, 2 * C - comb(N, 2), 3 * C - 4 * comb(N, 2) - 2 * N]
    if k == 3 and d == 2:
        C = small_conics(k)
        U = comb(N, 2)
        return [N, -C, U - 2 * C, -3 * C + 4 * U + 2 * N]
    if k == 5 and d == 3:
        C, T = conics(), twisted_cubics()
        W = comb(N, 3)
        return [
            C,
            -T,
            N * C - 2 * T,
            -3 * T + 4 * N * C - W,
            -4 * T + 10 * N * C - 6 * W - 2 * N * (N - 1),
        ]
    if k == 5 and d == 4:
        # Rank stratification on length-two quotients of a line ideal.
        return [3 * N, (e + 2) * N, prim(k)[1][3] - (points(e, 2) + 2 * e + 3) * N]
    raise ValueError((k, d))


def planar(k, d, i):
    """Hyperplane reduction with signed primitive coefficients."""
    ell = min(d % k, -d % k)
    j0 = floor(start(k, 1, ell))
    L = m(k, 1) + P(k, d) - d
    return [sign(L - 1) * (L - c) * prim(k)[ell][j0 + c] for c in range(i + 1)]


def low_two(k, d, i):
    """Isolated, low-rank fixed-stability calculations."""
    e, s = MODELS[k][2], m(k, 1)
    N = lines(k)
    if d == k and i == 1:
        return -(2 * s - 1) * comb(s - 1, 2) * e, "one point on a linear square", "S"
    if d == k and i == 2:
        square_tests(k)
        return marked_square(k), "fixed square with two marks", "S2"
    if d == k and i == 3:
        return (
            square_three(k, prim(k)[0][3]),
            "three marks on the middle square and the primitive residual",
            "S3",
        )
    if k == 5 and d == 0 and i == 4:
        return (
            quintic_neutral_four(),
            "four collinear points, nets at a point and both line kernels",
            "J",
        )
    if k == 5 and d == 0 and i == 3:
        return sign(m(k, 2) - 1) * (m(k, 2) - 3) * points(e, 3), "quadric with three points", "D"
    if k == 5 and (d, i) in ((1, 2), (2, 1)):
        return assemble(k, 2, d, i, short_curves(k, d)), "ideal on a quadric", "F"
    if (k, d, i) == (5, 4, 1):
        flag = 32 * (e - 2) + 2 * 43
        moving = comb(7, 2) - 2 * comb(3, 2)
        return (flag + moving) * N, "quartic quotient and moving line", "L"
    if (k, d, i) == (3, 2, 1):
        flag = 6 * (e - 2) + 2 * 7
        moving = comb(5, 2) - 2
        return -6 * small_conics(k) + (flag + moving) * N, "conic and residual branches", "L"
    value = extra(
        k, d, i, small_conics(k) if k != 2 else 0, twisted_cubics() if k == 5 else 0, prim(k)[1][3]
    )
    if value is not None:
        if d == 0 and i == 3 and k in (2, 3):
            if value != neutral_check(k):
                raise ArithmeticError("Neutral net comparison")
            return value, "vertical three-point incidence and alternating nets", "J"
        if (k, d, i) == (2, 1, 1):
            if value != octic_graph_check():
                raise ArithmeticError("First charged octic comparison")
            return value, "octic graph quotient and its marked limit", "J"
        if k == 5 and (d, i) in ((2, 2), (3, 1)):
            check = quintic_two_columns(d, i, conics(), twisted_cubics())
            if value != assemble(k, 2, d, i, short_curves(k, d)) + check:
                raise ArithmeticError("Two-column targets")
            return value, "quadrics with two generated sections and marked limits", "G"
        if (k, d, i) == (3, 1, 2):
            check = sextic_two_columns(small_conics(k))
            if value != assemble(k, 2, d, i, short_curves(k, d)) + check:
                raise ArithmeticError("Sextic two-column targets")
            return value, "quadrics and degree-two bundles on the elliptic residual", "G"
        if d == k - 1 and i == 2:
            if projection_test(k, 2, d, i, either=True):
                raise ArithmeticError("Missing either-orientation section on the quadric")
            if value != assemble(k, 2, d, i, short_curves(k, d)) + marked_line_column(k):
                raise ArithmeticError("Marked rank-two line targets")
            return value, "marked two-column kernels and residual graphs", "G"
        if (k, d, i) == (5, 3, 2):
            if value != assemble(k, 2, d, i, short_curves(k, d)) + marked_cubic_targets(conics()):
                raise ArithmeticError("Marked conic and repeated-line targets")
            return value, "marked conic and two line targets on a quadric", "G"
        raise ArithmeticError("Unclassified rank-two count", k, d, i)
    return None


def cutoff(k, r, d):
    """Numerical ceiling to test. These are upper limits, not promises."""
    if (k, r) == (2, 10) and d in (1, 2):
        return 14 if d == 1 else 12
    if k == 5 and (r, d) in ((6, 13), (8, 18)):
        return r // 2
    if (k, r, d) in FURTHER_GRAPHS:
        return FURTHER_GRAPHS[k, r, d]
    if d == 0 and r == 3:
        return k + int(k != 5)
    if d == 0 and (k, r) in ((3, 4), (2, 4), (2, 5), (2, 6)):
        return {(3, 4): 6, (2, 4): 5, (2, 5): 6, (2, 6): 8}[k, r]
    if (k, r, d) in ((5, 3, 1), (2, 5, 2)):
        return 3
    if k in (3, 5) and r == 10 and d == 5 * k:
        return 6
    if k in (3, 5) and d == 4 * k and r >= 8:
        return 5
    if (k, r, d) == (3, 10, 11):
        return 4
    if k == 5 and d in (13, 14) and r >= 2 * (d - 10) + 1:
        return d - 10
    if k == 5 and d == 17 and r >= 7:
        return 3
    if k == 5 and r >= 9 and d == 22:
        return 4
    if k == 5 and r >= 9 and d == 18:
        return 4
    if (k, r) == (5, 10) and d in (19, 23):
        return 4
    if k == d == 5 and 4 <= r <= 10:
        return 4
    if not d and (extent := pencil_interval(k, r)) is not None:
        return extent[1]
    if k == 3 and (extent := sextic_window(r, d)) is not None:
        return extent[1]
    if k == 5 and (extent := charged_window(r, d)) is not None:
        return extent[1]
    if d == 2 and (last := last_two(k, r)) is not None:
        return last
    if d == 1 and (last := last_line(k, r)) is not None:
        return last
    if d == 0 and (last := double_limit(k, r)) is not None:
        return last
    if d == 0 and (last := last_neutral(k, r)) is not None:
        return last
    if (last := marked_loss(k, r, d)) is not None:
        return last
    if (last := pair_loss(k, r, d)) is not None:
        return last
    if r == 2:
        return (4 if k == 5 else 3) if d == 0 else (3 if d == k else 2)
    if d == 0:
        return {
            5: r + 1,
            3: r + 1 if r >= 5 else min(3, r - 1),
            2: r + 1 if r >= 7 else (5 if r == 6 else r - 2),
        }[k]
    if d == 1:
        if k == 5 and r >= 3:
            return r if r >= 4 else 2
        if k == 3 and r >= 5:
            return r - 1 if r >= 6 else 3
        if k == 2 and r >= 6:
            return r - 3 if r >= 7 else 2
    if (k, d) in ((5, 2), (5, 3), (3, 2)):
        return {(5, 2): max(2, r - 1), (5, 3): max(4, r - 2), (3, 2): max(3, r - 3)}[k, d]
    if d == k and r >= {5: 4, 3: 5, 2: 6}[k]:
        return r if k == 2 else 3
    if (k, d) in ((5, 10), (3, 6)) and r >= {5: 5, 3: 6}[k]:
        return 3
    if d >= 3 * k and d % k == 0:
        return 5 if r == 10 and d == 5 * k else 4
    if k == 5 and d in (11, 16, 21) and r > 2 * (d // k):
        return d // k + 1
    if k == 2 and r >= 8 and d == 7:
        return 3
    if k in (5, 3) and d in (3 * k + 1, 4 * k + 1):
        return d // k
    if d == 4 * k + 1:
        return 3
    if k in (5, 3) and r >= 8 and d >= 2 * k + 1 and d % k:
        return 3
    return 2


def regular_small(k, r, d, i):
    """Sufficient high-row evaluation on the low-degree hulls."""
    if point_degree(k, i) > r - 1:
        return False
    if d == 1:
        if k == 5:
            return True
        if k == 3:
            return i < 2 * (r - 2)
        return i <= r - 3
    if k == 5:
        return r >= d + i - 1
    if k == 3:
        return r >= 3 + i
    return False


def all_twists(k, D, i):
    """Vanishing and evaluation for primitive CM sheaves of degree D."""
    for c in range(i + 1):
        if not lift_bound(k, D - k, c):
            return False
        if not primitive_eval(k, D, c, i - c):
            return False
    return True


def use_plane(k, r, d):
    if not d:
        return (k, r) in ((3, 4), (2, 4), (2, 5), (2, 6))
    return r < {5: 4, 3: 5, 2: 6}[k] or (k, r, d) == (2, 6, 3)


def section_test(k, r, d, i):
    if r == 1:
        return "primitive"
    if r <= 6 and known(k, r, d, i) is not None:
        return "original window"
    if r == 2:
        return "fixed presentation"
    if r == 3 and d == 0 and i >= k:
        return "plane projection and cubic presentation"
    if r == 4 and not d and k in (2, 3) and i >= 2 * k:
        return "plane projection and quadratic presentation"
    if k == 2 and r in (5, 6) and d == 0 and i == 2 * r - 4:
        return "plane projection, linear relation and pencil pairs"
    if (k, r, d, i) == (3, 5, 7, 2):
        return "evaluation at two successive twists"
    if (k, r, d, i) in ((5, 3, 6, 2), (5, 3, 7, 1), (5, 3, 7, 2), (3, 4, 4, 2)):
        return "dual evaluation kernels"
    return "plane projection" if use_plane(k, r, d) else "Chern inequality"


def first_open_test(k, r, d, i, stop):
    """Describe the first missing grade without extrapolating a local weight."""
    from projection import profiles

    def reason(kind, note):
        return f"i={i} / {kind} / {note}"

    if r == 2 or (r == 3 and d == 0) or (r == 4 and d == 0 and k != 5):
        shapes = profiles(k, r, d, start(k, r, d) + i)
        count = len(shapes)
        widths = ",".join(str(a) for a in sorted({w for w, _ in shapes}))
        desc = (
            "rank-two incidence and stack weights"
            if r == 2
            else "cubic matrices and finite modifications"
            if r == 3
            else "quadratic matrices and marked pencil pairs"
        )
        if count:
            word = "profile" if count == 1 else "profiles"
            desc += f" with {count} unresolved projection {word} (slack {widths})"
        return reason("low rank", desc)
    if (k, r, d, i) == (2, 10, 1, 15):
        return reason("two curve ideals", "a full pencil and a cubic enter the pair test together")
    if (k, r, d, i) == (2, 10, 2, 13):
        return reason("support", "additional signatures and a two-mark cubic against a graph")
    if not d and (extent := pencil_interval(k, r)) is not None and i == extent[1] + 1:
        if (k, r) in ((2, 8), (2, 9), (3, 7)):
            return reason("support", "additional signatures at the next marked pencil pair")
        if k == 2:
            return reason(
                "two curve ideals", "the sixth loss allows a conic pair and a marked ribbon pole"
            )
        return reason(
            "two curve ideals",
            "a fourth loss on two degree-two curves, including overlapping skew and ribbon cases",
        )
    if k == 3 and (extent := sextic_window(r, d)) is not None and i == extent[1] + 1:
        if d:
            if r == 7:
                return reason("support", "other signatures at the marked elliptic and pencil pair")
            return reason(
                "two curve ideals",
                "a fourth loss on the cubic intersection and on the degree-two pole",
            )
        if r <= 8:
            return reason("two curve ideals", "marks on the two cubic pencils")
        if r == 9:
            return reason(
                "two curve ideals",
                "a cubic pencil pair with three units also available on elliptic pairs",
            )
        return reason("two curve ideals", "a third loss on the elliptic pair, including a ribbon")
    if not d and double_limit(k, r) is not None and i == double_limit(k, r) + 1:
        if k == 2:
            return reason(
                "two curve ideals", "a mark on a pencil pair and a longer split-pencil quotient"
            )
        if k == 3 and r <= 8:
            return reason("support", "additional signatures at the next marked degree-two pair")
        return reason("two curve ideals", "two units of loss distributed over the degree-two pair")
    if not d and i >= r + 4 and i == 2 * r + {2: -4, 3: 0, 5: 2}[k]:
        label = {2: "two pencil curves", 3: "two elliptic curves", 5: "two conics"}[k]
        return reason("two curve ideals", f"{label} enter the degree-two pair test at this grade")
    if k == 5 and (extent := charged_window(r, d)) is not None and i == extent[1] + 1:
        if (
            (d == 0 and r == 5)
            or (d == 1 and r <= 6)
            or (d == 2 and r <= 7)
            or (d == 3 and r == 6)
        ):
            return reason(
                "two curve ideals", "further positive degree pairs enter the support test"
            )
        if d <= 1:
            return reason(
                "two curve ideals",
                "a third loss on a degree-two pole, including a point on a ribbon",
            )
        if d == 2:
            return reason("two curve ideals", "a third unit of loss on a conic and a quartic")
        return reason("degree four", "the third marked quartic and further cubic evaluations")
    if d == 2 and last_two(k, r) is not None and i == last_two(k, r) + 1:
        if k == 5:
            return reason(
                "two curve ideals", "a curve pair of degrees two and four is no longer excluded"
            )
        if r == 7:
            return reason("support", "additional image and kernel tests at the marked pair")
        return reason("pencil", "degree-three sextic ideals require the fourth marked coefficient")
    if d == 1 and last_line(k, r) is not None and i == last_line(k, r) + 1:
        if k == 2:
            return reason(
                "two curve ideals",
                "the missed functional on the linear generators may now use a full pencil",
            )
        return reason(
            "two curve ideals", "a curve pair of degrees two and three is no longer excluded"
        )
    if (k, r, d, i) == (3, 6, 0, 11):
        return reason(
            "support", "the primitive kernel and complementary curve remain possible at this loss"
        )
    if k == 2 and not d and r in (5, 6, 7) and i >= 2 * r - 4:
        return reason(
            "two curve ideals",
            "remaining modifications and evaluation jumps for graph and pencil pairs",
        )
    j = pair_loss(k, r, d)
    if j is not None and i > j:
        slack = i - j
        return reason(
            "two curve ideals",
            f"first pair at i={j}, no full signed calculation at excess {slack}",
        )
    if i > 2 and d == k + 1:
        return reason(
            "graph and pencil", "unresolved marked quotients and nonplanar terms after two marks"
        )
    if (k, d) == (5, 7) and i > 2:
        return reason(
            "degree seven", "generated sections and repeated lines beyond the second loss"
        )
    if (k, d) == (5, 4) and i > 2:
        return reason("degree four", "quartic families beyond the two-mark calculation")
    if d == k and i > 3:
        return reason("pencil", f"additional curve families or point incidences at loss {i}")
    if stop == "outside the tested window":
        if use_plane(k, r, d):
            trouble = projection_test(k, r, d, i)
        else:
            try:
                trouble = check_maps(k, r, d, i)
            except ValueError as ex:
                if str(ex) != "No numerical map test at this ceiling":
                    raise
                return reason("support", "Chern inequality does not force a map at this grade")
        stop = " / ".join(trouble)
    if stop == "equal-slope stability":
        return reason("stability", "middle-sector strict inequality unavailable")
    if stop and stop not in (
        "additional curves outside a hyperplane",
        "nonplanar complete-intersection competitor",
    ):
        if stop == "complementary curve":
            return reason("support", f"degree {k * r - d} complementary curve not excluded")
        if stop == "surviving filtered projections":
            return reason("support", "plane profiles do not force the required section")
        return reason("support", stop)
    if d >= k:
        gap = section_gap(k, d)
        if gap <= i:
            return reason(
                "genus",
                f"hyperplane test guarantees loss at least {gap} off a hyperplane in degree {d}",
            )
        for D in (d, k * r - d):
            if not all_twists(k, D, i):
                return reason(
                    "evaluation", f"primitive lifting or point evaluation incomplete in degree {D}"
                )
    raise ArithmeticError(("Document the next open case", k, r, d, i, stop))


def extension(k, r, d, i):
    """Return a value and its method, or None and the first unclosed step."""
    if r <= 6:
        v = known(k, r, d, i)
        if v is not None:
            return v, ""
    if r == 2:
        v = low_two(k, d, i)
        if v:
            return v, ""
        return None, "low-rank incidence or stack weight"
    if i > cutoff(k, r, d):
        return None, "outside the tested window"
    if r == 3 and d == 0 and i == k:
        return (
            neutral_cubic(k),
            "three linear relations, cubic matrix stack and point incidence",
            "J",
        ), ""
    if r == 3 and d == 0 and k != 5 and i == k + 1:
        return (
            marked_cubic_neutral(k),
            "marked cubic matrix and a full fibre with one point",
            "J",
        ), ""
    if r == 4 and not d and k in (2, 3) and i == 2 * k:
        return (
            neutral_quartic(k),
            "quadratic matrices, ordered curve pairs and point incidence",
            "J",
        ), ""
    if (k, r, d, i) == (2, 4, 0, 5):
        return (
            marked_quartic_octic(),
            "one mark on quadratic matrices and on the two pencils",
            "J",
        ), ""
    if k == 2 and r in (5, 6) and d == 0 and i == 2 * r - 4:
        return (
            octic_pencil_neutral(r),
            "two pencils, point incidence and any graph pairs at this grade",
            "J",
        ), ""
    if (k, r) == (2, 10) and ((d == 1 and i == 14) or (d == 2 and i in (11, 12))):
        cubic_factors = planar(k, 3, 1)
        cubic_factors[1] += first_graph(k, r, 3)
        value = octic_pair(d, i, point_degree, cubic_factors)
        return (value, "octic pencil and ribbon quotients with one graph pole", "Y"), ""
    if not d and (extent := pencil_interval(k, r)) is not None and i >= extent[0]:
        pencil = octic_low(i - 2 * r + 4) if k == 2 and i >= 2 * r - 1 else intersection(k, k)
        value = pencil_poles(k, r, i, point_degree, small_conics(k) if k == 3 else 0, pencil)
        if k == 2 and i >= 2 * r - 1:
            return (
                value,
                "octic pencil normal derivatives and partial images on graph components",
                "Y",
            ), ""
        return (
            value,
            "marked pencils and the induced maps on their individual components",
            "Y",
        ), ""
    if k == 3 and (extent := sextic_window(r, d)) is not None and i >= extent[0]:
        pencil = intersection(k, k)
        if d and i == 2 * r - 1:
            pencil.append(three_marks(k, prim(k)[0][3]))
        value = sextic_projected(r, d, i, point_degree, small_conics(k), pencil)
        if len(pencil) == 4:
            return (
                value,
                "a sextic ribbon pole and three losses at the cubic intersection",
                "Y",
            ), ""
        return (
            value,
            "elliptic residuals, their pencils and the partial images at split curves",
            "Y",
        ), ""
    if k == 5 and (extent := charged_window(r, d)) is not None and i >= extent[0]:
        value = next_charged(
            r, d, i, small_conics(k), twisted_cubics(), short_curves(k, 4), short_curves(k, 2)
        )
        if d <= 1 and i == 2 * (r - d) + 4:
            return (value, "two skew lines or a conic in the quintic pair calculation", "Y"), ""
        return (
            value,
            "fixed quintic incidences with marked curves of degree at most four",
            "Y",
        ), ""
    if d == 2 and last_two(k, r) is not None and i >= r + P(k, 2) + 3 - P(k, 3):
        pencil = intersection(k, k) + [three_marks(k, prim(k)[0][3])] if k == 3 else []
        value = projected_two(
            k, r, i, point_degree, small_conics(k), twisted_cubics() if k == 5 else 0, pencil
        )
        return (
            value,
            "degree-two ideals, ribbon quotients and marked degree-three ideals",
            "Y",
        ), ""
    if d == 1 and last_line(k, r) is not None and i >= r - P(k, 2) + 2:
        value = projected_line(k, r, i, point_degree, small_conics(k) if k != 2 else 0)
        return (value, "line quotients of degree-one ideals and marked degree-two ideals", "Y"), ""
    if d == 0 and double_limit(k, r) is not None and i >= 2 * r - 2 * P(k, 2):
        value = double_neutral(
            k, r, i, point_degree, small_conics(k) if k == 3 and i > 2 * r else 0
        )
        return (
            value,
            "point ideals and pairs of degree one and two at one Hilbert polynomial",
            "Y",
        ), ""
    if d == 0 and i >= r + 4 and last_neutral(k, r) is not None:
        value = projected_neutral(k, r, i, point_degree)
        return (value, "marked graph ideals with cancellation of the zero determinants", "Y"), ""
    if i == marked_loss(k, r, d):
        if d == 0:
            value = assemble(k, r, d, i, [1] + [0] * i) + marked_correction(k, r, d, i, 0, 0)
            if (k, r) == (2, 7):
                return (
                    value,
                    "marked graph pairs, pencil pairs and four branch contacts",
                    "Y",
                ), ""
            return (
                value,
                "one mark on two graphs and both sizes of point evaluation jump",
                "Y",
            ), ""
        if k in (3, 2) and d == k - 1:
            B = (
                short_curves(k, d)
                if k == 2
                else [curve_factor(k, d, j, small_conics(k)) for j in range(i + 1)]
            )
            value = assemble(k, r, d, i, B) + marked_correction(k, r, d, i, 0, 0)
            return (
                value,
                "one mark on a graph and a moving pencil with both evaluation jumps",
                "Y",
            ), ""
        C = small_conics(k)
        T = twisted_cubics() if d in (2, 3) else 0
        B = short_curves(k, d) if d == 1 else [curve_factor(k, d, j, C, T) for j in range(i + 1)]
        if d == 3:
            value = assemble(k, r, d, i, B) + marked_correction(k, r, d, i, C, T)
            return (value, "one mark on a line and a residual plane quartic", "Y"), ""
        value = assemble(k, r, d, i, B) + marked_correction(k, r, d, i, C, T)
        return (value, "one mark on the pair of curves and the next CM targets", "Y"), ""
    if i == pair_loss(k, r, d):
        if d == 0:
            B = [1] + [0] * i
        elif d == 1:
            B = short_curves(k, d)
        else:
            T = twisted_cubics() if d == 3 else 0
            B = [curve_factor(k, d, j, small_conics(k), T) for j in range(i + 1)]
        value = assemble(k, r, d, i, B) + pair_correction(k, r, d, i, point_degree)
        if PAIR_CHECKS.get((k, r, d)) == i:
            further_checks(k, r, d, i, point_degree, all_twists)
            if value != assemble(k, r, d, i, B) + graph_term(k, r, d, i):
                raise ArithmeticError("Graph pair and complementary matrix")
        return (value, "first pair of nonzero curve degrees at fixed support rank", "Y"), ""
    by_plane = use_plane(k, r, d)
    a, ell = divmod(k * r - d, k)
    if (k, r, d, i) == (3, 5, 7, 2):
        if not sextic_five():
            return None, "unresolved mixed evaluation kernels"
        D = k * r - d
        low = assemble(k, r, d, i, fixed_low_row(k, d, i))
        correction = assemble(k, r, D, i, first_boundary(k, D, i)) - assemble(
            k, r, D, i, planar(k, D, i)
        )
        if correction != elliptic_matrix(r):
            raise ArithmeticError("Sextic complementary pair mismatch")
        return (low + correction, "residual quadric graph and elliptic matrix", "G"), ""
    if (k, r, d, i) == (3, 4, 4, 2):
        if not sextic_four():
            return None, "unresolved evaluation kernels"
        D = k * r - d
        low = assemble(k, r, d, i, line_join(k, i))
        correction = assemble(k, r, D, i, first_boundary(k, D, i)) - assemble(
            k, r, D, i, planar(k, D, i)
        )
        if correction != elliptic_matrix(r):
            raise ArithmeticError("Sextic complementary residual mismatch")
        return (low + correction, "residual graph and elliptic matrix", "G"), ""
    if (k, r, d, i) in ((5, 3, 6, 2), (5, 3, 7, 1), (5, 3, 7, 2)):
        if not quintic_sections(k, r, d, i):
            return None, "unresolved evaluation kernels"
        D = k * r - d
        if d == 6:
            if section_gap(k, D) <= i or not all_twists(k, D, i):
                return None, "complementary section evaluation"
            value = assemble(k, r, d, i, line_join(k, i))
            if line_join(k, i)[2] - planar(k, d, i)[2] != joined(k, r):
                raise ArithmeticError("Quintic graph marking")
            return (value, "graph pencil with two marks after dual evaluation", "J"), ""
        low = correct(k, d, i, planar(k, d, i), conics(), twisted_cubics())
        quintic_seven(r, low, conics(), twisted_cubics())
        value = assemble(k, r, d, i, low)
        if i == 2:
            regular = planar(k, D, i)
            high = correct(k, D, i, regular, conics(), twisted_cubics())
            if low[2] - planar(k, d, 2)[2] != seven_boundary(r, conics()):
                raise ArithmeticError("Degree-seven low factors")
            correction = assemble(k, r, D, i, high) - assemble(k, r, D, i, regular)
            if correction != complementary_pencil(k, conics(), twisted_cubics()):
                raise ArithmeticError("Degree-eight pencil check")
            return (value + correction, "pencil quotients in both orientations", "G"), ""
        return (value, "quintic pencil with distinct or repeated targets", "J"), ""
    if (k, r, d, i) == (2, 3, 3, 2):
        B = line_join(k, i)
        U = planar(k, d, i)
        low = assemble(k, r, d, i, B)
        high = low - assemble(k, r, d, i, U)
        if assemble(k, r, d, 1, B) - assemble(k, r, d, 1, U) != octic_middle_first():
            raise ArithmeticError("Previous cubic boundary")
        value = cubic(low, high, lines(k))
        if value != low + marked_degree_three(r):
            raise ArithmeticError("Cubic degree-three incidence")
        return (value, "cubic matrix and vertical evaluation", "V"), ""
    if (k, r, d, i) == (2, 4, 3, 2):
        low = assemble(k, r, d, i, first_boundary(k, d, i))
        D = k * r - d
        high = fixed_low_row(k, D, i)
        regular = planar(k, D, i)
        extra = assemble(k, r, D, i, high) - assemble(k, r, D, i, regular)
        value = adjacent(low, extra, lines(k))
        if value != low + marked_degree_three(r):
            raise ArithmeticError("Quartic degree-three incidence")
        return (value, "graph matrix and vertical evaluation", "V"), ""
    if (k, r, d, i) == (2, 4, 4, 2):
        low = assemble(k, r, d, i, first_boundary(k, d, i))
        value = low + octic_middle_second()
        if value != low + checked_square():
            raise ArithmeticError("Equal-slope octic square")
        return (value, "fixed middle square and proper extensions", "S4"), ""
    if k == 2 and (
        (r, d, i) == (3, 3, 1) or (i == 2 and (r, d) in ((3, 2), (4, 2), (5, 4), (6, 6)))
    ):
        blockers = (
            projection_test(k, r, d, i, either=True) if by_plane else both_orientations(k, r, d, i)
        )
        if blockers:
            return None, " / ".join(blockers)
        if d == 3:
            B = line_join(k, i)
            additional = octic_middle_first()
            if additional != first_middle_cubic():
                raise ArithmeticError("Middle cubic pencil count")
        else:
            B = intersection(k, d) if d == 2 else first_boundary(k, d, i)
            nonplanar = 3 if a == 2 else twisted_cubic_fixed()
            additional = cover_term(r, d, nonplanar)
            if additional != octic_fibre(r, d, nonplanar):
                raise ArithmeticError("Cover comparison")
            v = assemble(k, r, d, i, B) + additional
            return (v, "vertical pair and resolution on projective space", "G"), ""
        v = assemble(k, r, d, i, B) + additional
        return (v, "middle graph pencil and degree-one quotient", "G"), ""
    if r == 3 and d == k - 1 and i == 2:
        blockers = projection_test(k, r, d, i, either=True)
        if blockers:
            return None, " / ".join(blockers)
        value = assemble(k, r, d, i, short_curves(k, d)) + marked_graph(k)
        if k == 2:
            if marked_graph(k) != marked_cubic():
                raise ArithmeticError("Marked double-cover pencil")
            return (value, "marked graph pencil and alternating resolution", "G"), ""
        if marked_graph(k) != marked_matrix(k, r):
            raise ArithmeticError("Marked pencil matrix check")
        return (value, "marked graph pencil and two-generator target", "G"), ""
    if i == 2 and (k, r, d) in ((5, 3, 3), (3, 3, 1), (5, 4, 8)):
        blockers = (
            projection_test(k, r, d, i, either=True) if by_plane else both_orientations(k, r, d, i)
        )
        if blockers:
            return None, " / ".join(blockers)
        if r == 3:
            low = short_curves(k, d)
            correction = degree_two_residual(k, conics() if k == 5 else 0)
        else:
            low = correct(k, d, i, planar(k, d, i), conics(), twisted_cubics())
            correction = quintic_eight(conics())
        value = assemble(k, r, d, i, low) + correction
        if k == 3:
            if correction != elliptic_matrix(r):
                raise ArithmeticError("Sextic complementary pencil mismatch")
            return (value, "graph and complementary elliptic matrix", "G"), ""
        if correction != degree_twelve(r, conics()):
            raise ArithmeticError("Degree-twelve complementary matrix")
        return (value, "complementary conic, ordered line pair and ribbon matrix", "G"), ""
    if i == 2 and (k, r, d) in ((3, 3, 4), (3, 4, 5), (5, 4, 9), (2, 5, 5)):
        blockers = (
            projection_test(k, r, d, i, either=True) if by_plane else both_orientations(k, r, d, i)
        )
        if blockers:
            return None, " / ".join(blockers)
        D = k * r - d
        low = fixed_low_row(k, d, i)
        regular = planar(k, D, i)
        high = fixed_low_row(k, D, i)
        correction = complementary_excess(k, r, d, regular, high)
        value = assemble(k, r, d, i, low) + correction
        if (k, D) == (3, 5):
            if correction != first_pair(small_conics(k)) or correction != complementary_pencil(
                k, small_conics(k)
            ):
                raise ArithmeticError("Second-order conic comparison")
            if low[2] - planar(k, d, i)[2] != joined(k, r):
                raise ArithmeticError("Degree-four low factors")
            return (value, "pencil quotient and complementary generated relations", "G"), ""
        if k != 2:
            if correction != marked_matrix(k, r):
                raise ArithmeticError("Marked matrix and complementary section")
            return (value, "marked graph matrix and two-generator target", "G"), ""
        if correction != marked_middle_five() or high[2] - regular[2] != octic_five(10):
            raise ArithmeticError("Middle degree-five comparison")
        return (value, "two graph orientations and mixed point quotients", "G"), ""
    if k == 5 and (r, d, i) in ((6, 13, 3), (8, 18, 4)):
        from quintic_flags import conic_and_line, ordered_complement, plane_boundary

        if (
            point_degree(k, i) > r - 1
            or not all_twists(k, d, i - 1)
            or not all_twists(k, k * r - d, i - 1)
        ):
            raise ArithmeticError("Shorter evaluations on the ordered complement")
        B = planar(k, d, i)
        B[i] += plane_boundary(10, i) if d == 13 else conic_and_line(10)
        value = assemble(k, r, d, i, B) + ordered_complement(i)
        if ordered_complement(2) + 40 * 38 * conics() != degree_twelve(4, conics()):
            raise ArithmeticError("Rank-four ordered-line matrix comparison")
        return (
            value,
            "complementary ordered lines with a residual conic flag and singular supports",
            "G",
        ), ""
    if i == FURTHER_GRAPHS.get((k, r, d)):
        further_checks(k, r, d, i, point_degree, all_twists)
        B = short_curves(k, d) if d == 1 else planar(k, d, i)
        if k == 2 and d == 7:
            B[2] += larger_graph(k, 10, d)
            B[3] += next_graph(k, 3)
        if k == 2 and d == 9:
            B[3] += larger_graph(k, 10, d)
            if i == 4:
                B[4] += next_graph(k, 4)
        if (k, r, d) == (5, 8, 14):
            from quintic_flags import plane_boundary

            B[i] += plane_boundary(r + 1, i)
        if (k, r, d) == (3, 9, 11):
            B[i] += sextic_eleven()
        value = assemble(k, r, d, i, B) + graph_term(k, r, d, i)
        return (
            value,
            "complementary graph matrix and a deficient divisor of length three or four",
            "G",
        ), ""
    if ell == 1 and a in (2, 3) and i == a - 1:
        blockers = (
            projection_test(k, r, d, i, either=True) if by_plane else both_orientations(k, r, d, i)
        )
        if blockers:
            return None, " / ".join(blockers)
        B = fixed_low_row(k, d, i)
        check_matrix(k, r, d, i, point_degree)
        value = assemble(k, r, d, i, B) + graph_term(k, r, d, i)
        if (k, r, d, i) == (2, 6, 5, 2) and B[2] - planar(k, d, 2)[2] != octic_five(r):
            raise ArithmeticError("Octic graph matrix, low factors")
        return (value, "complementary graph matrix", "G"), ""
    blockers = projection_test(k, r, d, i) if by_plane else check_maps(k, r, d, i)
    if blockers:
        return None, " / ".join(blockers)
    if d == 0:
        if point_degree(k, i) > r:
            return None, "point separation"
        return (assemble(k, r, d, i, [1] + [0] * i), "surface with points", "F"), ""
    if i == 0:
        kind = "degree-one graph" if d == 1 else "maximum-genus flags"
        return (ground(k, r, d), kind, "F"), ""
    if i > 2 and (d == k + 1 or (k, d) == (5, 7)):
        return None, "unresolved marks on graph or generated pencil"
    special = first_boundary(k, d, i)
    if i == 2 and (d == 2 * k + 1 or (k, d) == (5, 12)):
        if r < 5 or not all_twists(k, k * r - d, i):
            return None, "quadric residual evaluation"
        B = first_boundary(k, d, 1)
        regular = planar(k, d, i)
        if B is not None:
            regular[1] = B[1]
        regular[2] += lines(k) * residual_graph(k) if d == 2 * k + 1 else residual_conic(conics())
        B = regular
        if k == 2 and d == 5:
            if B[2] - planar(k, d, 2)[2] != octic_five(r):
                raise ArithmeticError("Vertical graph and skew residual")
            method, cell = "graph quadric, vertical pair and projected line pair", "J"
        if k in (3, 5) and d == 2 * k + 1:
            if quadric_joined(k, r) != next_graph(k, 2):
                raise ArithmeticError("Second graph loss and quadric marks")
            if B[2] - planar(k, d, 2)[2] != quadric_joined(k, r):
                raise ArithmeticError("Two-mark quadric comparison")
            method, cell = "quadric through the graph and its two marked limits", "J"
        if (k, d) == (5, 12):
            if B[2] - planar(k, d, 2)[2] != quintic_twelve(r, conics()):
                raise ArithmeticError("Degree twelve comparison")
            method, cell = "residual conic, line pair and ribbon on a quadric", "J"
    elif (k, d) == (5, 7) or (i == 2 and (k, d) in ((5, 8), (3, 5))):
        if r < 4 or not all_twists(k, k * r - d, i):
            return None, "pencil residual evaluation"
        B = correct(k, d, i, planar(k, d, i), small_conics(k), twisted_cubics() if k == 5 else 0)
        method, cell = "pencil subcurve with a generated quotient", "P"
        if (k, d) == (5, 7):
            quintic_seven(r, B, conics(), twisted_cubics())
            if i == 1:
                method, cell = "quintic pencil with distinct or repeated targets", "J"
            elif i == 2:
                if B[2] - planar(k, d, 2)[2] != seven_boundary(r, conics()):
                    raise ArithmeticError("Marked conic, pair and ribbon")
                method, cell = "marked conic pencil, two-line targets and ribbon", "J"
        if (k, d) in ((5, 8), (3, 5)):
            check = pencil_checks(k, r, d, small_conics(k), twisted_cubics() if k == 5 else 0)
            if B[2] - planar(k, d, 2)[2] != check:
                raise ArithmeticError("Pencil residual comparison")
            method, cell = "generated pencil quotient and its marked limits", "J"
    elif k == 5 and (d, i) in ((11, 3), (16, 4), (21, 5)):
        from graph_two import add_two

        B = planar(k, d, i)
        add_two(k, r, d, i, all_twists, point_degree, B)
        method, cell = "two points on a graph column and the two coprime presentations", "J"
    elif (k in (5, 3) and (d, i) in ((3 * k + 1, 3), (4 * k + 1, 4))) or (k, d, i) == (2, 7, 3):
        if (
            not all_twists(k, k * r - d, i)
            or point_degree(k, i) > r - 1
            or section_gap(k, k * r - d) <= i
            or r <= 2 * i
            or any(2 * P(k, t) >= r * t for t in range(1, d + 1))
        ):
            return None, "high support and nonplanar graph evaluations"
        B = planar(k, d, i)
        B[i - 1] += larger_graph(k, r, d)
        B[i] += next_graph(k, i)
        method, cell = (
            "one point on a graph and the coprime linear and higher-degree relations",
            "J",
        )
    elif (d, i) in ((3 * k + 1, 2), (4 * k + 1, 3)):
        if not all_twists(k, k * r - d, i) or point_degree(k, i) > r - 1:
            return None, "complementary graph evaluation"
        B = planar(k, d, i)
        B[i] += larger_graph(k, r, d)
        if special is not None and B != special:
            raise ArithmeticError("Length-two graph comparison")
        method, cell = "first deficient divisor on the graph", "J"
    elif special is not None:
        if not all_twists(k, k * r - d, i) or r < 3:
            return None, "complementary support evaluation"
        B, method, cell = special, "residual curves and exceptional marks", "B"
        if i == 1:
            corr = first_graph(k, r, d)
            if B[1] - planar(k, d, 1)[1] != corr:
                raise ArithmeticError("Graph incidence comparison")
            method, cell = "one marked graph and its smoothing", "J"
        elif i == 2 and d == k + 1:
            if B[2] - planar(k, d, i)[2] != joined(k, r):
                raise ArithmeticError("Graph and pencil at two marks")
            method, cell = "graph pencil with two marks and its nonplanar limits", "J"
        elif (k, d, i) == (3, 8, 2):
            if B[2] - planar(k, d, 2)[2] != elliptic_pair(r):
                raise ArithmeticError("Elliptic pair comparison")
            method, cell = "marked elliptic pair and its smoothing", "J"
        elif k == 2 and d in (4, 6) and i == 2:
            if intersection(k, d)[2] - planar(k, d, 2)[2] != double_fibre(r, d):
                raise ArithmeticError("Vertical pair comparison")
            method, cell = "vertical pair and smoothing over the double cover", "J"
    elif (k, d) in ((5, 2), (5, 3), (3, 2)) and i >= len(short_curves(k, d)):
        if not separates(k, r, d, i, point_degree):
            return None, "small curve ideal evaluation"
        T = twisted_cubics() if k == 5 and d == 3 else 0
        B = [curve_factor(k, d, j, small_conics(k), T) for j in range(i + 1)]
        prefix = short_curves(k, d)
        if B[: len(prefix)] != prefix:
            raise ArithmeticError("Small curve ideal prefix")
        method, cell = "fixed curve ideals and punctual tangent signs", "I"
    elif d < k:
        if not regular_small(k, r, d, i):
            return None, "low-degree quotient evaluation"
        B = short_curves(k, d)
        method = "rigid graph with points" if d == 1 else "small curve families"
        cell = "F" if d == 1 else "Q"
    elif (k, d) == (2, 2) and i >= 6:
        if not octic_high(r, i, point_degree):
            return None, "octic high ideal does not pass the full point test"
        B = list(double_series(10)[: i + 1])
        if B[:6] != octic_low(5):
            raise ArithmeticError("Punctual flag comparison")
        method, cell = "octic pencil ideals with arbitrary collision types", "I"
    elif d == k and i >= 3:
        if point_degree(k, i) > r - 1 or not all_twists(k, k * r - d, i):
            return None, "pencil high evaluation"
        if section_gap(k, d) <= 3 or i > 3 and k != 2 and (k, i) != (5, 4):
            return None, "additional pencil competitor"
        if i == 5 and not point_five():
            raise ArithmeticError("Pencil point sign")
        neutral = prim(k)[0][3]
        b3 = three_marks(k, neutral)
        if b3 != three_marks_check(k, neutral):
            raise ArithmeticError("Three marks in the pencil")
        B = intersection(k, k) + [b3]
        if (k, i) == (5, 4):
            B.append(quintic_four_marks(r, prim(5)[0]))
        if k == 2:
            marks = octic_low(i)
            if marks[:4] != B:
                raise ArithmeticError("Pencil primitive comparison")
            B = marks
        method, cell = "marked pencil with isolated residual curves", "Q"
    elif i == 3 and (k, d) in ((5, 10), (3, 6), (3, 9)):
        if r < ({(5, 10): 5, (3, 6): 6, (3, 9): 7}[k, d]) or not all_twists(k, k * r - d, i):
            return None, "opposite row for a marked quadric or cubic"
        B = planar(k, d, i)
        B[3] += neutral_three(k, r, d, twisted_cubic_fixed())
        if B[:3] != intersection(k, d):
            raise ArithmeticError("Three-mark prefix")
        if k == 5:
            method, cell = "neutral quadric with three marks", "H"
        else:
            method, cell = "vertical triple and its projected curve limits", "J"
    elif (k, r, d, i) == (3, 10, 11, 4):
        if not all_twists(k, k * r - d, i) or not all_twists(k, d, i - 1):
            return None, "sextic elliptic evaluation"
        B = planar(k, d, i)
        B[i] += sextic_eleven()
        method, cell = "two graph ideals and the residual elliptic family on a sextic cubic", "J"
    elif k == 5 and (d, i) in ((13, 3), (14, 4)) and r >= 2 * i + 1:
        from quintic_flags import plane_boundary

        if not all_twists(k, k * r - d, i) or not all_twists(k, d, i - 1):
            return None, "plane cubic or quartic evaluation"
        B = planar(k, d, i)
        B[i] += plane_boundary(r, i)
        method, cell = (
            "conic flag with a line and the residual plane cubic or quartic on a quadric",
            "J",
        )
    elif k == 5 and (d, i) in ((17, 3), (22, 4)) and 2 * d < k * r:
        from quintic_flags import two_lines

        if not all_twists(k, k * r - d, i) or not all_twists(k, d, i - 1):
            return None, "two-line flag evaluation"
        B = planar(k, d, i)
        B[i] += two_lines(r, i)
        method, cell = (
            "ordered line ideals, coincident lines and the missed primitive evaluation",
            "J",
        )
    elif (k, d, i) == (5, 18, 4) and r >= 9:
        from quintic_flags import conic_and_line

        if not all_twists(k, k * r - d, i) or not all_twists(k, d, i - 1):
            return None, "conic flag evaluation"
        B = planar(k, d, i)
        B[i] += conic_and_line(r)
        method, cell = "maximal conic flag through the cut with a residual line", "J"
    elif d % k == 0 and i > 2:
        if section_gap(k, d) <= i:
            return None, "nonplanar complete-intersection competitor"
        if not all_twists(k, d, i) or not all_twists(k, k * r - d, i):
            return None, "evaluation on a modified primitive sheaf"
        B = planar(k, d, i)
        if i == 5 and (
            not point_five()
            or not one_mark_test(k, r, d, i)
            or point_degree(k, i) > min(r - 1, d // k, r - d // k)
        ):
            return None, "length-five neutral incidence"
        if i == 6:
            from six_marks import six

            if not six(k, r, d, point_degree):
                return None, "length-six neutral incidence"
        if B[:3] != intersection(k, d):
            raise ArithmeticError(("Inconsistent neutral prefix", k, r, d))
        method, cell = "neutral primitive series with finite modifications", "H"
    elif d % k == 0:
        if section_gap(k, d) <= i:
            return None, "nonplanar complete-intersection competitor"
        if point_degree(k, i) > r - d // k:
            return None, "high row does not separate marks"
        B = intersection(k, d)
        method, cell = "marked complete intersection", "Q"
        if d > k and d // k >= point_degree(k, i) and B[: i + 1] != planar(k, d, i):
            raise ArithmeticError(("Inconsistent marked intersection", k, r, d, i))
    else:
        if section_gap(k, d) <= i:
            return None, "additional curves outside a hyperplane"
        if not all_twists(k, d, i):
            return None, "primitive section evaluation"
        if not all_twists(k, k * r - d, i):
            return None, "dual section evaluation"
        if i == 4 and (
            (k, r) != (5, 10)
            or d not in (19, 23)
            or not one_mark_test(k, r, d, i)
            or point_degree(k, i) > 3
        ):
            return None, "four marks on a charged primitive chart"
        if i == 4 and d == 23:
            from two_marks import conic_four

            if conic_four(r, d) != 22:
                raise ArithmeticError("Two marks on the quintic primitive line bundle")
        if i == 3 and (not one_mark_test(k, r, d, i) or point_degree(k, i) > r - 1):
            return None, "three-mark primitive incidence"
        B = planar(k, d, i)
        method, cell = "primitive series on a hyperplane", "H"
    if assemble(k, r, d, 0, B) != ground(k, r, d):
        raise ArithmeticError(("Family mismatch", k, r, d))
    return (assemble(k, r, d, i, B), method, cell), ""


def twisted_cubic_fixed():
    """Monomial 3-spaces of quadrics with no common factor and two linear syzygies."""
    from itertools import combinations, combinations_with_replacement

    x = range(4)
    count = 0
    for tri in combinations(combinations_with_replacement(x, 2), 3):
        if set.intersection(*(set(f) for f in tri)):
            continue
        products = {tuple(sorted(f + (y,))) for f in tri for y in x}
        if len(products) == 10:
            count += 1
    return count


def line_join(k, i):
    """Degree k+1. The second-mark calculation is checked in line_marks."""
    if i not in (1, 2):
        raise ValueError("Only the first two losses on the graph and pencil are evaluated")
    N, s, e = lines(k), m(k, 1), MODELS[k][2]
    z = s - 2
    B = planar(k, k + 1, i)
    # One missed direction along the marked line, then a disjoint pencil.
    B[1] -= (2 * z + 1) * N
    if i == 2:
        Y = {5: 2, 3: -2, 2: 0}[k]  # e of the fixed base locus
        J = {5: 2, 3: 4, 2: 4}[k]  # extra generator incidences
        M = (z - 1) * e + Y + J
        # The primitive point term has this independent fibre count.
        extra = small_conics(k) if k == 3 else 0
        if sign(z - 1) * N * M + extra != prim(k)[1][2]:
            raise ArithmeticError("Marked primitive line mismatch")
        vertical = {5: 0, 3: e - Y, 2: z}[k]
        defect = 2 * M + (2 * z - J) + 2 * z + vertical
        off_plane = e - Y + 2
        B[2] -= N * (defect + off_plane)
    return B


def first_boundary(k, d, i):
    """The residual family at the first loss of independent sections."""
    if d == k + 1:
        return line_join(k, i)
    if i == 2 and k == 2 and d in (4, 6):
        B = intersection(k, d)
        B[2] += comb(4, 2) // 2 if d == 4 else twisted_cubic_fixed()
        return B
    if (d == 2 * k + 1 and i == 1) or (d == 3 * k + 1 and i == 2) or (k, d, i) == (3, 8, 2):
        a, ell = divmod(d, k)
        s, b = m(k, 1), m(k, a) - m(k, a - 1)
        B = planar(k, d, i)
        # Graph for ell=1, residual elliptic double cover for (k,d)=(3,8).
        z = s - 2
        H = a if ell == 1 else 2
        nonplanar = s * (b - ell) - z * H
        excess = z * H
        B[i] += sign(s + b - ell - 2 + i) * lines(k) * (nonplanar + excess)
        return B
    return None


def fixed_low_row(k, d, i):
    """Low-row value for the complementary calculation, with its own marks."""
    if d < k:
        return short_curves(k, d)
    special = first_boundary(k, d, i)
    if special is not None:
        return special
    regular = planar(k, d, i)
    if i == 2 and d == 2 * k + 1:
        regular[1] = first_boundary(k, d, 1)[1]
        regular[2] += lines(k) * residual_graph(k)
    elif i == 2 and (k, d) == (3, 5):
        regular = correct(k, d, i, regular, small_conics(k), 0)
    elif section_gap(k, d) <= i or not all_twists(k, d, i):
        raise ArithmeticError(("Low-row boundary still open", k, d, i))
    return regular
