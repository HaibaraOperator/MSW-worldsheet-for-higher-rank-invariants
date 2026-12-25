"""Numerical cross-check of the exact modular period transform in PERIODS.md.

Finite quadrature with ball arithmetic. No certified bound on the quadrature
or lattice truncation error is claimed here. This file does not set any index.
"""

from concurrent.futures import ProcessPoolExecutor
from functools import cache
from math import isqrt

from common import ROOT, F, integral, lead, name, sectors, sgn, write
from flint import acb, acb_mat, acb_poly, arb, ctx
from interpolate import diagnostics, low_jet, rat
from principal import Basis, eisen

I = acb(0, 1)


def real(x):
    return arb(rat(x))


def fold(a, n):
    return min(a % n, (-a) % n)


@cache
def arc(n):
    out = []
    for i in range(n):
        x, w = arb.legendre_p_root(n, i, weight=True)
        t = (1 - x) / 4
        y = (1 - t * t).sqrt()
        out.append((acb(-t, y), acb(1, t / y) * w / 4))
    return out


@cache
def monomials(k, r, n):
    b = Basis(k, r)
    vals = [[] for _ in b.D]
    for t in sorted(set(b.T)):
        for d, i, v in b.cols(t, n):
            if b.T[i] == t:
                assert d == len(vals[i])
                vals[i].append(acb_poly([int(x) for x in v.coeffs()]))
    assert all(len(v) == b.n for v in vals)
    return vals


@cache
def polyE(w, n):
    return acb_poly([int(x) for x in eisen(w, n).coeffs()])


def basis_value(b, tau, n):
    # The radius is used by the rank-four proof, see FOUR.md.
    err = arb(0, "1e-210") if n >= 200 and b.r <= 5 else arb(0)
    if n >= 200 and b.r == 6:
        err = arb(0, "1e-170")
    if n >= 200 and b.r == 7:
        err = arb(0, "1e-215") if n >= 286 else arb(0, "1e-145")
    if b.r >= 8 and n >= 200:
        err = arb(0, "1e-215") if n >= 286 else arb(0, "1e-118")
    if n >= 416 and 8 <= b.r <= 10:
        err = arb(0, "1e-410")
    eps = acb(err, err)
    tauq = 2 * arb.pi() * I * tau
    q = tauq.exp()
    J = tau.modular_j()
    dj = -2 * arb.pi() * I * J * (polyE(6, n)(q) + eps) / (polyE(4, n)(q) + eps)

    def V(i, d):
        exponent = b.p[d] - F(b.N, 24) + b.T[i]
        return (monomials(b.k, b.r, n)[i][d](q) + eps) * (tauq * real(exponent)).exp()

    return acb_mat([[V(i, d) for i in b.D] for d in b.D]), J.real, dj


@cache
def series(k, r, n):
    t = low_jet(k, r, n)
    return [acb_poly([rat(t[d, j]) for j in range(n + 1)]) for d in sectors(k, r)]


def values(k, r, tau, n):
    t = 2 * arb.pi() * I * tau
    q = t.exp()
    return [
        a(q) * (t * real(lead(k, r, d))).exp() for d, a in enumerate(series(k, r, n))
    ]


def signed_relations(k, a, b, d, cut):
    r = a + b
    D = k * r * a * b
    # q_a = k a^2/2 + j. q_a+q_b = k r^2/2 - d.
    base = a * d - integral(F(D, 2))
    m = isqrt(D * cut)
    for j in range(-((m + base) // r), (m - base) // r + 1):
        g = base + r * j
        assert g * g <= cut * D
        yield g, fold(j, k * a), fold(k * a * b - d - j, k * b)


@cache
def kernels(k, r, n, cut):
    """Preintegrate the convolution tensor; independent of holomorphic values."""
    nd = len(sectors(k, r))
    out = []
    for a in range(1, r // 2 + 1):
        b = r - a
        D = k * r * a * b
        pref = arb(D).sqrt() * (1 if a == b else 2) / (4 * arb.pi())
        rows = [list(signed_relations(k, a, b, d, cut)) for d in range(nd)]
        # Exponential at real integration node; real tensors shared by all arcs.
        tab = []
        for x, w, mu in nodes(n)[0]:
            c = -arb.pi() / (D * x**2)
            expo = {}
            q = []
            for row in rows:
                t = {}
                for g, p, s in row:
                    if abs(g) not in expo:
                        expo[abs(g)] = (c * (g * g)).exp() * pref * sgn(g)
                    t[p, s] = t.get((p, s), 0) + expo[abs(g)]
                q.append([(p, s, y) for (p, s), y in t.items()])
            tab.append(q)
        out.append((a, b, tab))
    return out


@cache
def nodes(n):
    """u=x^3. Integrate Lagrange interpolants at Gauss nodes by Legendre sums."""
    T = []
    for j in range(n):
        a, w = arb.legendre_p_root(n, j, weight=True)
        T.append((a, w))
    mat = []
    for a, w in T:
        P = [arb(1), a]
        for s in range(1, n):
            P.append(((2 * s + 1) * a * P[-1] - s * P[-2]) / (s + 1))
        mat.append((P, [1 + a] + [P[s + 1] - P[s - 1] for s in range(1, n)]))
    G = []
    for _, B in mat:
        G.append(
            [sum(a * b for a, b in zip(A, B)) * w / 4 for (A, _), (x, w) in zip(mat, T)]
        )
    return [(((1 + x) / 2) ** 3, w / 2, 3 * ((1 + x) / 2) ** 2) for x, w in T], acb_mat(
        G
    )


def correction(k, top, tau, h, n, cut):
    """Triangular solution on the anti-variable path from -i infinity to -i."""
    p, A = nodes(n)
    nd = []
    for u, w, mu in p:
        z = 1 - I * tau * u * u
        nd.append(mu / (z * z.sqrt()))
    H = {1: [h[1]] * n}
    extra = {}
    for r in range(2, top + 1):
        rows = kernels(k, r, n, cut)
        R = []
        for i, t in enumerate(nd):
            part = [acb(0) for d in sectors(k, r)]
            for a, b, tab in rows:
                f, g = H[a][i], H[b][i]
                for d, v in enumerate(tab[i]):
                    for j, l, c in v:
                        part[d] += c * f[j] * g[l]
            R.append([t * v for v in part])
        extra[r] = [sum(x[d] * y[1] for x, y in zip(R, p)) for d in sectors(k, r)]
        if r < top:
            M = A * acb_mat(R)
            H[r] = [[h[r][d] + M[i, d] for d in sectors(k, r)] for i in range(n)]
    return extra


def test(k, n=64, nint=136, cut=65, prec=430, degree=100):
    ctx.prec = prec
    B = {r: Basis(k, r) for r in (2, 3)}
    E = {r: diagnostics(k, r, b.top + 1)[1] for r, b in B.items()}
    got = {r: {it: arb(0) for it in Q} for r, Q in E.items()}
    comp = {r: {it: arb(0) for it in Q} for r, Q in E.items()}
    for tau, dt in arc(n):
        h = {r: values(k, r, tau, degree) for r in (1, 2, 3)}
        L = correction(k, 3, tau, h, nint, cut)
        for r, b in B.items():
            V, J, dJ = basis_value(b, tau, degree)
            y = V.solve(acb_mat([[u, v] for u, v in zip(L[r], h[r])]))
            W = (dJ * dt).real / arb.pi()
            for i, a in E[r]:
                got[r][i, a] += W * J ** (a - 1) * y[i, 0].imag
                comp[r][i, a] -= W * J ** (a - 1) * y[i, 1].imag
    out = []
    for r, b in B.items():

        def err(d, r=r):
            return max(
                float(abs(d[ij] - real(t)).upper() / (abs(real(t)) + 1))
                for ij, t in E[r].items()
            )

        out.append(
            (
                name(k),
                r,
                n,
                nint,
                cut,
                prec,
                degree,
                len(E[r]),
                err(got[r]),
                err(comp[r]),
            )
        )
    return out


if __name__ == "__main__":
    with ProcessPoolExecutor(3) as pool:
        rows = [row for block in pool.map(test, [2, 3, 5]) for row in block]
    for row in rows:
        print(*row)
    write(
        ROOT / "basis" / "diagnostics.csv",
        "X r arc_nodes u_nodes cutoff bits jet_end moment_count max_scaled_difference_anomaly max_scaled_difference_holomorphic",
        rows,
    )
