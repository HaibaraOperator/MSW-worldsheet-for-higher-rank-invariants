"""Read one extended polar table or expand a complete assignment to the main modular inputs."""

import argparse
from fractions import Fraction

from common import covers, key, read
from incidence import evaluate
from restricted import folder


def cover_value(k, u, integers):
    """Only fill a rational correction when each proper divisor is known."""
    result = Fraction(0)
    for z, n in covers(k, *u):
        if z not in integers:
            return ""
        result += Fraction(integers[z], n * n)
    return str(result)


def coordinates(src, r=10, prefix="boundary"):
    if not 1 <= r <= 10:
        raise ValueError(r)
    return {
        v["coordinate"]: key(v)
        for v in read(src / f"{prefix}_coordinates.csv")
        if int(v["r"]) <= r
    }


def inputs(src, values, r=10, prefix="boundary"):
    """Return precisely the 'free' integer indices expected by the main modular family."""
    schema = coordinates(src, r, prefix)
    if values.keys() != schema.keys() or not all(
        type(v) is int for v in values.values()
    ):
        raise ValueError(
            f"Expected exactly {len(schema)} integer coordinates through rank {r}"
        )
    result = {a: v for a, v in values.items() if a.startswith("u_")}
    B = {
        (int(t["degree"]), int(t["loss"])): int(t["B"])
        for t in read(src / f"{prefix}_factors.csv")
    }
    for a, v in values.items():
        if a.startswith("b_"):
            B[tuple(map(int, a.split("_")[1:]))] = v
    pairs = {}
    data = read(src / f"{prefix}_pairs.csv") if prefix != "gv" else []
    for t in data:
        if int(t["r"]) <= r:
            pairs.setdefault(key(t), []).append(
                ("full", int(t["x"]), int(t["y"]), int(t["cost"]), 0)
            )
    total = 0
    for t in read(src / f"{prefix}_polar.csv"):
        n, d, j = key(t)
        z = t["parameter"]
        if n > r or not z:
            continue
        total += 1
        if t["status"] == "input":
            assert z in result
            continue
        assert z not in result
        if t["status"] == "numeric":
            result[z] = int(t["Omega"])
        else:
            assert t["status"] == "polynomial" and t["multicover"] == "0"
            k = {"X5": 5, "X6": 3, "X8": 2}[t["X"]]
            result[z] = evaluate(k, n, d, int(t["loss"]), pairs[n, d, j], B)[0]
    assert len(result) == total
    return result


def fixed_shifts(src, r=10):
    """Changes of fixed integer values in the GV branch. These also affect lower-rank periods."""
    fixed = {
        key(v): v
        for v in read(src / "boundary_polar.csv")
        if not v["parameter"] and v["Omega"] and int(v["r"]) <= r
    }
    return {
        key(t): int(t["Omega"]) - int(fixed[key(t)]["Omega"])
        for t in read(src / "gv_polar.csv")
        if key(t) in fixed and t["Omega"] != fixed[key(t)]["Omega"]
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("model", choices=["X5", "X6", "X8"])
    p.add_argument("rank", type=int, choices=range(1, 11))
    p.add_argument("--degree", type=int)
    p.add_argument("--prefix", default="boundary", choices=["boundary", "gv"])
    p.add_argument("--numeric", action="store_true")
    p.add_argument(
        "--sample",
        action="store_true",
        help="Use a deterministic test vector for the free indices.",
    )
    a = p.parse_args()
    src = folder(a.model)
    if a.sample:
        v = {
            z: (7 * j * j + 19 * j + 5) % 79 - 39
            for j, z in enumerate(sorted(coordinates(src, a.rank, a.prefix)))
        }
        if a.prefix == "gv" and fixed_shifts(src, a.rank):
            import sys

            print(
                "This vector also requires the fixed-index shifts listed in gv_differences.csv.",
                file=sys.stderr,
            )
        print("parameter,sample")
        for z, u in sorted(inputs(src, v, a.rank, a.prefix).items()):
            print(z, u, sep=",")
        return
    print("r,d,j,q_power,status,source,Omega,multicover,bar_Omega")
    for v in read(src / f"{a.prefix}_polar.csv"):
        r, d, j = key(v)
        if r != a.rank or (a.degree is not None and d != a.degree):
            continue
        if v["status"] == "numeric":
            assert Fraction(v["bar_Omega"]) == int(v["Omega"]) + Fraction(
                v["multicover"]
            )
        elif a.numeric:
            continue
        print(
            r,
            d,
            j,
            *(
                v[z]
                for z in [
                    "q_power",
                    "status",
                    "source",
                    "Omega",
                    "multicover",
                    "bar_Omega",
                ]
            ),
            sep=",",
        )


if __name__ == "__main__":
    main()
