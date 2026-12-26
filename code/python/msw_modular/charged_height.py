"""Additional curve equations on X5. See CHARGED_HEIGHT.md."""

from functools import cache

from common import name, read, write
from dual_curves import hyp, lin_sum, quadric
from incidence import P
from neutral_frames import height_test
from projection_height import test
from quadric_frames import residual_cost, section, top
from surface_flags import reverse


@cache
def stronger(k, n, v):
    if height_test(k, n, v):
        return "sixth" if not test(k, n, v)[0] else "existing"
    if test(k, n, v, rank_three=True)[0]:
        return "rank_three"
    if test(k, n, v, rank_three=True, commuting=True)[0]:
        return "commuting"
    if test(k, n, v, rank_three=True, commuting=True, unit=True)[0]:
        return "single_section"
    return None


@cache
def ranges(k, src):
    assert k == 5
    old = {int(t["degree"]): int(t["loss"]) for t in read(src / "dual_curve_flags.csv")}
    intervals = []
    for n in range(34, 50):
        f = P(k, n) - top(k, n)
        cut = (n - k - 1) // 2
        end, x = residual_cost(k, n)
        assert all(reverse(k, n, i, cut, ideal=True) for i in range(f))
        first = old[n] + 1
        assert first <= f + end
        for i in range(first, f + end):
            method = stronger(k, n, P(k, n) - i)
            if not method:
                break
            correction = 0 if i < f else section(k, n, i - f)[0]
            if i == f:
                assert correction == quadric(k, n)[0]
            intervals.append((n, i, cut, f, end, x, method, correction))
    return tuple(intervals)


def add(k, src, rules, out=None):
    details = []
    if k != 5:
        return
    for n, i, cut, f, end, x, why, extra in ranges(k, src):
        row = hyp(k, n, i, cut, rules)
        row = lin_sum([(1, row), (extra, {None: 1})])
        assert (n, i) not in rules
        rules[n, i] = row
        unknown = len(row.keys() - {None})
        details.append(
            (
                name(k),
                n,
                i,
                cut,
                f,
                i - f,
                end,
                x,
                why,
                extra,
                unknown,
                row.get(None, 0) if not unknown else "",
            )
        )
    if out is not None:
        write(
            out,
            "X degree loss residual quadric_loss extra_loss first_residual_loss residual_degree method correction unresolved B",
            details,
        )


if __name__ == "__main__":
    from restricted import folder

    print(ranges(5, folder(name(5))))
