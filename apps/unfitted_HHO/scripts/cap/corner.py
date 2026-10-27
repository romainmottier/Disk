#!/usr/bin/env python3
"""Corner lemma: a cut cell alone in its group, whose void part is a small triangle
at a corner, legs a (along the top edge) and b (along the right edge), satisfies
lambda(a, b) <= lambda_D for all (a, b) in [0, a0]^2 (gamma = gamma_reg; smaller
weights only lower lambda).

A(a, b) = lambda_D M(a, b) - K(a, b) = A0 + Delta(a, b), A0 >= 0 (exactly, with
kernel E, the eigenspace of lambda_D of the uncut cell, and A0 >= g M0 on the
M0-orthogonal complement F), and Delta(a, b) in a [d_a A](box) + b [d_b A](box)
(mean value theorem on the segment from 0).  For y = e + z (e in E, z in F):
  y^T A y >= c (a+b) |e|^2 - 2 D (a+b) |e||z| + (g - F (a+b)) |z|^2 >= 0
as soon as a + b <= c g / (D^2 + c F), the constants being bounds over the box
of the restrictions of the slopes to E, E x F, F (M0-norms), computed in an
approximate eigenbasis with Davis-Kahan corrections.
usage: corner.py a0"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import sys, math
import numpy as np
import scipy.linalg
from flint import arb, arb_mat
from arb_backend import ArbBackend as AB, hull
from dual import D, DualBackend as DB
from hho_local import Config, CellGeometryFan, FloatBackend as FB
from group import Element, assemble_group
import certify


def corner_config(B, a, b, k=1):
    """cell (0, 0) = [0, 1]^2 without the triangle (1 - a, 1), (1, 1), (1, 1 - b)"""
    cfg = Config(B, B.zero, B.one, None, [(0, 0)], t_of=lambda x, y: B.const(y) - 10, k=k, basis='legendre')
    one = B.one
    pieces = {(0, 0, 0): ((0, 0), (1, 0), B.zero, one), (1, 0, 1): ((1, 0), (0, 1), B.zero, one - b),
              (0, 1, 0): ((0, 1), (1, 0), B.zero, one - a), (0, 0, 1): ((0, 0), (0, 1), B.zero, one)}
    cfg.piece = lambda e: pieces[e]
    portions = [(B.zero, one), (B.zero, one - b), (B.zero, one - a), (B.zero, one)]
    cfg.geo[(0, 0)] = CellGeometryFan(B, B.zero, B.one, B.zero, 2 * cfg.kc, portions=portions,
                                      labels=['full', 'cross', 'cross', 'full'],
                                      corners=[True, True, True, False])
    return cfg


def matrices(B, a, b, gamma, k=1):
    cfg = corner_config(B, a, b, k)
    d, nc, K, M = assemble_group(cfg, [Element((0, 0))], [(0, 0)], lambda e: True, {(0, 0): gamma},
                                 internal=[])
    return K, M, nc


def lemma(a0, verbose=True, k=1):
    g_lo, g_up, l_lo, gf, lf = certify.constants(k)
    gam = hull(g_lo, g_up)             # gamma_reg, exact value inside
    # uncut cell, exact data (balls), and its spectrum
    K0, M0, n = matrices(AB, AB.zero, AB.zero, gam, k)
    K0, M0 = arb_mat(K0), arb_mat(M0)
    Kf = np.array([[float(K0[i, j].mid()) for j in range(n)] for i in range(n)])
    Mf = np.array([[float(M0[i, j].mid()) for j in range(n)] for i in range(n)])
    w, V = scipy.linalg.eigh(Kf, Mf)
    order = np.argsort(w)[::-1]
    w, V = w[order], V[:, order]
    mult = int(sum(1 for x in w if x >= w[0] * (1 - 1e-8)))
    if verbose:
        print('top eigenvalues', w[:5], 'multiplicity of lambda_D', mult)
    # M0-orthonormal basis: Cholesky of the float M0 then exact transformation
    Lc = np.linalg.cholesky(Mf)
    Linv = np.linalg.inv(Lc)
    Li = arb_mat([[arb(x) for x in row] for row in Linv])
    G0 = Li * M0 * Li.transpose()              # = I + tiny
    Ht = Li * K0 * Li.transpose()              # standard form (up to G0)
    # approximate eigenvectors of Ht (float), orthonormal
    Hf = np.array([[float(Ht[i, j].mid()) for j in range(n)] for i in range(n)])
    wh, Q = np.linalg.eigh((Hf + Hf.T) / 2)
    Q = Q[:, ::-1]
    Qa = arb_mat([[arb(x) for x in row] for row in Q])
    # everything in the basis x: y = L^-T Q x; then M0 -> Q^T G0 Q ~ I, K0 -> Q^T Ht Q ~ diag
    T = Li.transpose() * Qa
    Mx = T.transpose() * M0 * T
    Kx = T.transpose() * K0 * T
    # rigorous: lambda_D (multiplicity mult) and the gap to the next eigenvalue, by inertia (LDL^T in ball
    # arithmetic, in the approximate eigenbasis where the matrices are nearly diagonal)
    lamD_lo = l_lo
    mu_up = arb(w[0] * (1 + 1e-7))
    assert certify.ldl_pd(mu_up * Mx - Kx), 'lambda_D upper'
    lamD = hull(lamD_lo, mu_up)
    mu3 = arb(w[mult] + 0.05 * (w[mult - 1] - w[mult]))
    def inertia_neg(A):
        nn = A.nrows()
        L = [[arb(0)] * nn for _ in range(nn)]
        dlist = []
        for jj in range(nn):
            sv = A[jj, jj]
            for kk in range(jj):
                sv = sv - L[jj][kk] * L[jj][kk] * dlist[kk]
            if sv.lower() <= 0 <= sv.upper():
                return None
            dlist.append(sv)
            for ii in range(jj + 1, nn):
                tv = A[ii, jj]
                for kk in range(jj):
                    tv = tv - L[ii][kk] * L[jj][kk] * dlist[kk]
                L[ii][jj] = tv / sv
        return sum(1 for sv in dlist if sv.upper() < 0)
    neg = inertia_neg(mu3 * Mx - Kx)
    assert neg == mult, f'gap: {neg} eigenvalues above mu3'
    gap = arb((lamD_lo - mu3).lower())          # lambda_D - lambda_3 >= gap
    # basis: U (M0-orthonormal up to rounding): work with the standard form H = L^-1 K0 L^-T
    # slopes over the box
    a = D(hull(0, a0), (arb(1), arb(0)))
    b = D(hull(0, a0), (arb(0), arb(1)))
    Kd, Md, _ = matrices(DB, a, b, D(gam), k)
    Ka = arb_mat([[D.lift(x).g[0] for x in row] for row in Kd])
    Kb = arb_mat([[D.lift(x).g[1] for x in row] for row in Kd])
    Ma = arb_mat([[D.lift(x).g[0] for x in row] for row in Md])
    Mb = arb_mat([[D.lift(x).g[1] for x in row] for row in Md])
    Sa = lamD * Ma - Ka                         # slopes of A = lambda_D M - K
    Sb = lamD * Mb - Kb
    Sax = T.transpose() * Sa * T
    Sbx = T.transpose() * Sb * T
    # deviation of Mx from I: |Mx - I| <= eta (operator norm via Frobenius)
    def frob(A, rows=None, cols=None):
        rows = range(A.nrows()) if rows is None else rows
        cols = range(A.ncols()) if cols is None else cols
        s = arb(0)
        for i in rows:
            for j in cols:
                s = s + abs(A[i, j]) * abs(A[i, j])
        return arb(s.upper()).sqrt()
    I = arb_mat([[arb(1) if i == j else arb(0) for j in range(n)] for i in range(n)])
    eta = frob(Mx - I)
    assert eta < 0.01
    # Davis-Kahan: exact eigenspace E of (Kx, Mx) for lambda_D vs span(e1, e2): residual of the pencil
    # R = Kx X - Mx X Lam (X = first two unit vectors), sin(theta) <= ||R|| / (gap * (1 - eta)) up to the metric
    X = arb_mat([[arb(1) if (i == j) else arb(0) for j in range(mult)] for i in range(n)])
    lam_hat = arb(wh[-1])
    R = Kx * X - Mx * X * lam_hat
    nR = frob(R)
    den = arb((gap * (1 - eta)).lower())
    theta = arb((nR / den).upper()) * arb(1.01) / (1 - eta)
    if verbose:
        print('residual', nR, 'den', den)
    if verbose:
        print(f'lambda_D in {lamD}, gap >= {gap}, eta {float(eta.upper()):.2e}, theta <= {float(theta.upper()):.2e}')
    # restrictions of the slopes: E ~ e1, e2; F ~ e3..en
    Ei, Fi = list(range(mult)), list(range(mult, n))
    out = {}
    for name, S in (('a', Sax), ('b', Sbx)):
        SEE = arb_mat([[S[i, j] for j in Ei] for i in Ei])
        if mult == 2:
            # smallest eigenvalue of the 2x2 interval matrix: (p+r)/2 - sqrt(((p-r)/2)^2 + q^2), worst case
            p, q, r = SEE[0, 0], SEE[0, 1], SEE[1, 1]
            disc = ((p - r) / 2) * ((p - r) / 2) + q * q
            disc = hull(max(arb(0), arb(disc.lower())), disc.upper())
            lmin = (p + r) / 2 - disc.sqrt()
        else:
            # Gershgorin lower bound of the smallest eigenvalue
            lmin = None
            for i in range(mult):
                r_ = SEE[i, i]
                for j in range(mult):
                    if j != i:
                        r_ = r_ - abs(SEE[i, j])
                lmin = r_ if lmin is None or r_.lower() < lmin.lower() else lmin
        nS = frob(S)
        nEF = frob(S, Ei, Fi)
        nFF = frob(S, Fi, Fi)
        # corrections: e in E = e_hat + O(theta), metric deviation eta
        c = (lmin.lower() - 3 * theta * nS) / (1 + eta)
        Dc = (nEF + 3 * theta * nS) / (1 - eta)
        Fc = (nFF + 3 * theta * nS) / (1 - eta)
        out[name] = (arb(arb(c).lower()), arb(arb(Dc).upper()), arb(arb(Fc).upper()))
        if verbose:
            print(f'slope {name}: E-block min eig {float(lmin.lower()):.3f} (interval width {float(lmin.rad()):.2e}), '
                  f'|S_EF| {float(nEF.upper()):.3e}, |S_FF| {float(nFF.upper()):.3e}, |S| {float(nS.upper()):.3e}')
    c = min(out['a'][0], out['b'][0])
    Dm = max(out['a'][1], out['b'][1])
    Fm = max(out['a'][2], out['b'][2])
    if not c > 0:
        print('first-order term not positive on E: lemma fails for this a0')
        return False
    smax = c * gap / (Dm * Dm + c * Fm)
    ok = smax.lower() >= 2 * a0
    print(f'a0 {a0}: c {float(c):.3f}, D {float(Dm):.3e}, F {float(Fm):.3e}, gap {float(gap):.3f} -> '
          f'a + b <= {float(smax.lower()):.4e} ({"covers" if ok else "does not cover"} [0, a0]^2)')
    return ok


if __name__ == '__main__':
    lemma(float(sys.argv[1]) if len(sys.argv) > 1 else 0.005, k=int(sys.argv[2]) if len(sys.argv) > 2 else 1)
