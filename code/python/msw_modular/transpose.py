"""Push Fourier functionals back to the independent polar coordinates.

The adjoint construction computes many sensitivities without expanding a
separate homogeneous series for each of thousands of polar variables.
"""

from math import lcm

from flint import fmpz_mat as Z

from common import F, polar
from interpolate import physical, recip
from principal import Poly, mono


def integral_rows(forms):
    scale = lcm(*(F(v).denominator for row in forms for v in row.values()))
    return scale, [{ij: int(F(x) * scale) for ij, x in r.items() if x} for r in forms]


def adjoint(b, pivots, forms, L=None):
    """Write forms = free part + annihilator of the homogeneous span.

    The free part consists of rational weights on independent b_{dj}.
    The other term is returned as weights on the negative J moments.
    """
    pol = polar(b.k, b.r)
    H = len(forms)
    if H == 0:
        return [], []
    n = b.n
    L = max([b.top, L or 0] + [j - b.off[d] for g in forms for d, j in g])
    scale, A = integral_rows(forms)
    independent = [p for p in pol if p not in pivots]
    W = b.block(L)
    E = [
        Z(
            H,
            n,
            [
                r.get(physical(b, d, t), 0)
                if t > b.last[d] or physical(b, d, t) in pivots
                else 0
                for r in A
                for d in b.D
            ],
        )
        for t in range(L + 1)
    ]
    width = L - b.cut
    J = mono(3, 0, -24, L)
    Ji = recip(width)
    # Raw evaluations of the functionals on the tail columns.
    B = [Z(H, n) for _ in range(L + 1)]
    U = [Z(H, n) for _ in range(L + 1)]
    for t in range(b.cut + 1, L + 1):
        for j in range(t, L + 1):
            B[t] += E[j] * W[j - t]
    inv = Poly([1])
    for t in range(b.cut + 1, L + 1):
        inv = inv.mul_low(Ji, width + 1)
        for j in range(t, L + 1):
            if inv[j - t]:
                U[t] += B[j] * inv[j - t]
    # Determine the unknown tail entries as one exact matrix solve.
    R = [z for z, (d, t) in enumerate(b.tail_rows) if physical(b, d, t) not in pivots]
    if R:
        full = b.tail()
        M = Z([[full[i, j] for j in range(len(b.tail_cols))] for i in R])
        target = Z([[U[t][l, i] for i, t in b.tail_cols] for l in range(H)])
        vals, den = (-target * M.inv()).numer_denom()
        if den != 1:
            for t in range(b.cut + 1, L + 1):
                E[t] *= den
        for j, u in enumerate(R):
            d, t = b.tail_rows[u]
            for l in range(H):
                E[t][l, d] = vals[l, j]
        assert vals * M + target * den == Z(H, len(R))
    else:
        den = 1
    # The same triangular recursion as in the nullspace construction.
    inverse = W[0].inv()
    power = Poly([1])
    for t in range(L, -1, -1):
        rem = Z(H, n)
        for j in range(t + 1, L + 1):
            rem += E[j] * W[j - t]
        if t > b.cut:
            B[t] = rem + E[t] * W[0]
        else:
            B[t] = Z(H, n)
            for j in range(t + 1, L + 1):
                if power[j - t]:
                    B[t] -= B[j] * power[j - t]
            E[t], d = ((B[t] - rem) * inverse).numer_denom()
            if d != 1:
                for j in range(t + 1, L + 1):
                    E[j] *= d
                    B[j] *= d
                B[t] *= d
                den *= d
            assert E[t] * W[0] + rem * d == B[t]
            power = power.mul_low(J, L + 1)
    # Contract the resulting annihilators against each negative J power.
    out = [{} for _ in range(H)]
    delta = int(den) * scale
    inv = Poly([1])
    for t in range(b.cut + 1, L + 1):
        inv = inv.mul_low(Ji, width + 1)
        D = Z(H, n)
        for j in range(t, L + 1):
            if inv[j - t]:
                D += B[j] * inv[j - t]
        for i in b.D:
            u = t - b.T[i]
            for l in range(H):
                v = int(D[l, i])
                if u <= 0:
                    assert not v
                elif v:
                    out[l][i, u] = F(v, delta)
    free = []
    for l, row in enumerate(forms):
        vec = {}
        for d, j in independent:
            val = F(row.get((d, j), 0)) - F(int(E[j - b.off[d]][l, d]), delta)
            if val:
                vec[d, j] = val
        free.append(vec)
    return free, out
