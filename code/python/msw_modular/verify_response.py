"""Check both sparse response tables and cross-check with all available series."""

from common import F, key, lead, name, read, sectors
from export import directory, label


def test(k):
    folder = directory(k)
    polar = {key(z): z for z in read(folder / "polar.csv")}
    targets = {u for u, v in polar.items() if v["status"] == "dependent" and u[0] >= 4}
    for r, n in ((4, 10), (5, 7), (6, 4)):
        for d in sectors(k, r):
            j0 = 1 + max(j for s, e, j in polar if (s, e) == (r, d))
            assert 0 <= lead(k, r, d) + j0 < 1
            targets.update((r, d, j) for j in range(j0, j0 + n))
    free = {u: label(*u) for u, z in polar.items() if z["status"] == "free"}
    assert all(col == polar[u]["parameter"] for u, col in free.items())
    for jump, file in enumerate(("response.csv", "response_two.csv"), 1):
        S = {}
        for z in read(folder / file):
            v = key(z)
            u = tuple(int(z["input_" + a]) for a in ("r", "d", "j"))
            assert u in free and v in targets and v[0] - u[0] == jump
            assert (v, u) not in S and int(z["coefficient"]) != 0
            S[v, u] = int(z["coefficient"])
        for r, n in ((4, 10), (5, 7)):
            if r - jump < 3:
                continue
            inputs = {u: c for u, c in free.items() if u[0] == r - jump}
            matches = 0
            for row in read(folder / f"{name(k)}_r{r}_first{n}.csv"):
                v = key(row)
                for u, c in inputs.items():
                    assert S.get((v, u), 0) == F(row[c]), (k, v, u)
                matches += v in targets
            assert matches == sum(z[0] == r for z in targets)
        rows = {v for v in targets if v[0] >= 3 + jump}
        assert {a for a, b in S} <= rows
        print(name(k), file, len(S), "nonzero coefficients", len(rows), "targets")
    return True


if __name__ == "__main__":
    for k in (2, 3, 5):
        test(k)
