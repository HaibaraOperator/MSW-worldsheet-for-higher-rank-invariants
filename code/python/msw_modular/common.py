"""Conventions shared by three fixed-charge computations. No reference spectra."""

import csv
from fractions import Fraction as F
from math import ceil
from pathlib import Path

ROOT = Path(__file__).resolve().parent
MODELS = {2: ("X8", 44, -296), 3: ("X6", 42, -204), 5: ("X5", 50, -200)}


def name(k):
    return MODELS[k][0]


def cap(k, r):
    return F(k * r**3 + MODELS[k][1] * r, 24)


def shift(k, r, d):
    return (F(d * d, 2 * k * r) - F(r * d, 2)) % 1


def lead(k, r, d):
    return shift(k, r, d) - cap(k, r)


def sectors(k, r):
    return range(1 + k * r // 2)


def polar(k, r):
    return [(d, j) for d in sectors(k, r) for j in range(ceil(-lead(k, r, d)))]


def sgn(x):
    return 1 - 2 * (x % 2)


def integral(x):
    if x % 1:
        raise ArithmeticError(f"not integral: {x}")
    return int(x)


def charge(k, r, d, j):
    q1 = F(k * r * r, 2) - d
    qh = -j - lead(k, r, d)
    chi = integral(qh + F(MODELS[k][1] * r, 24) + q1 * q1 / (2 * k * r))
    return q1, qh, chi


def covers(k, r, d, j):
    q1, qh, chi = charge(k, r, d, j)
    for n in range(2, r + 1):
        if r % n or chi % n:
            continue
        a = r // n
        e = F(k * a * a, 2) - q1 / n
        if e % 1:
            continue
        b = int(e) % (k * a)
        b = min(b, k * a - b)
        g = integral(-qh / n - lead(k, a, b))
        if g >= 0:
            if qh > 0:
                assert g + lead(k, a, b) < 0
            yield (a, b, g), n


def read(file):
    with Path(file).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write(path, header, rows):
    path = Path(path)
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open("w", encoding="utf8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split() if isinstance(header, str) else header)
        writer.writerows(rows)


def key(t):
    return tuple(int(t[x]) for x in ("r", "d", "j"))


def inputs(k):
    return {key(t): t for t in read(ROOT / "inputs" / (name(k) + ".csv"))}
