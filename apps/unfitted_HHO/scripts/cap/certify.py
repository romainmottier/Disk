#!/usr/bin/env python3
"""Computer-assisted proof of the group certificate lambda_G <= lambda_D for the
straight lines (quadrangles, free surface, k = 1), in ball arithmetic.

Parameters of a line: phi in [0, pi/4] (normal n = (sin phi, cos phi), solid
below), u in (-1, 1) (offset of the line in the root cell (0, 0): n . x = c,
c = (sin phi + cos phi)(1 + u)/2).  For a box of (phi, u) and a group G:

  A(p) = lambda_lo M(p) - T^T K(p) T,  T = [I; Z]   (Z: fixed face values, any Z
         gives an upper bound of the Schur complement: S(y) <= a(y, Zy)),
  A'(p) = C^T A(p) C                    (C: fixed congruence, generalized
         eigenvectors at the center: A'(center) is nearly diagonal),
  A'(p) in A'(c) + sum_k (p_k - c_k) dA'/dp_k(box)   (centered form, the
         derivatives enclosed by forward differentiation in ball arithmetic),

and the Gershgorin disks of the interval matrix prove A'(p) > 0 on the box,
i.e. lambda_G(p) < lambda_lo <= lambda_D.
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import math
import itertools
import numpy as np
import scipy.linalg
from flint import arb, arb_mat
from arb_backend import ArbBackend as AB, hull
from dual import D, DualBackend as DB, NP
from tm import T as TMv, TMBackend as TB, tmat, up, mabs
from tm2 import T2, TM2Backend as TB2, tmat2, NQ
from hho_local import Config, FloatBackend as FB, CellGeometryG2
from group import Element, Assembler, assemble_group, rec_energy

PI4 = math.pi / 4


# ---------------------------------------------------------------------------
# rigorous constants: gamma_reg in [g_lo, g_up], lambda_D >= l_lo

def ldl_pd(A):
    """True if the symmetric arb_mat A is certainly positive definite (LDL^T in ball arithmetic)"""
    n = A.nrows()
    L = [[arb(0)] * n for _ in range(n)]
    d = [arb(0)] * n
    for j in range(n):
        s = A[j, j]
        for k in range(j):
            s = s - L[j][k] * L[j][k] * d[k]
        if not s.lower() > 0:
            return False
        d[j] = s
        for i in range(j + 1, n):
            t = A[i, j]
            for k in range(j):
                t = t - L[i][k] * L[j][k] * d[k]
            L[i][j] = t / s
    return True


def regular_cell(B, k=1):
    cfg = Config(B, B.zero, B.one, None, [(0, 0)], t_of=lambda x, y: B.const(y) - 10, k=k)   # far below the line
    return cfg


def constants(k=1):
    """(g_lo, g_up, l_lo): gamma_reg = lambda_max(A_ff, (2 mu / h) S_ff) of the uncut cell, and a lower
    bound of lambda_D(gamma_reg) (nondecreasing in gamma: computed at g_lo)"""
    out = {}
    for B in (FB, AB):
        cfg = regular_cell(B, k)
        asm = Assembler(cfg, lambda e: True)
        el = Element((0, 0))
        cols, Bm, Gm = asm.reconstruction(el, {})
        K = rec_energy(cfg, Bm, Gm)
        f = [i for i, d in enumerate(cols) if d[0] == 'f']
        out[B] = (cfg, asm, cols, K, f)
    # float values
    cfg, asm, cols, K, f = out[FB]
    Aff = K[np.ix_(f, f)]
    Sff = np.eye(len(f)) * (2 * cfg.mu / cfg.h)
    w, V = scipy.linalg.eigh(Aff, Sff)
    g = w[-1]
    # rigorous
    cfgA, asmA, colsA, KA, fA = out[AB]
    AffA = arb_mat([[KA[i, j] for j in fA] for i in fA])
    s_unit = 2 * cfgA.mu / cfgA.h
    g_up = arb(g * (1 + 1e-9))
    Mup = arb_mat([[(g_up * s_unit if i == j else arb(0)) for j in range(len(fA))] for i in range(len(fA))]) - AffA
    assert ldl_pd(Mup), 'gamma_up'
    v = arb_mat([[arb(x)] for x in V[:, -1]])
    g_lo = ((v.transpose() * AffA * v)[0, 0] / (s_unit * (v.transpose() * v)[0, 0])).lower()
    g_lo = arb(g_lo)
    # lambda_D at g_lo: cell block of rec + stab, mass
    def lamD(B, gam):
        cfg = regular_cell(B, k)
        d, nc, Kl, Ml = assemble_group(cfg, [Element((0, 0))], [(0, 0)], lambda e: True, {(0, 0): gam},
                                       internal=[])
        return Kl, Ml, nc
    Kf, Mf, nc = lamD(FB, float(g_lo.mid()))
    w2, V2 = scipy.linalg.eigh(np.array(Kf)[:nc, :nc], np.array(Mf))
    Ka, Ma, nc = lamD(AB, g_lo)
    Ka = arb_mat([[Ka[i][j] for j in range(nc)] for i in range(nc)])
    Ma = arb_mat(Ma)
    v2 = arb_mat([[arb(x)] for x in V2[:, -1]])
    l_lo = arb(((v2.transpose() * Ka * v2)[0, 0] / (v2.transpose() * Ma * v2)[0, 0]).lower())
    return g_lo, arb(g_up.upper()), l_lo, g, w2[-1]


# ---------------------------------------------------------------------------
# configurations

def window_cells(W):
    return [(i, j) for i in range(-W, W + 1) for j in range(-W, W + 1)]


# chart of the lines: ('u', None): offset u in the root cell, n . x = (s + k)(1 + u)/2;
# ('x', j0): the line crosses the grid line y = j0 at the abscissa x* (small angles)
CHART = ('u', None)


def t_builder(phi, p2, num):
    """(s, k, t_of) for the parameters phi, p2 (scalars of a backend); num: converts exact numbers"""
    s, k = phi.sin(), phi.cos()
    if CHART[0] == 'u':
        w = (1 + p2) * num(0.5)
        return s, k, (lambda x, y: s * (num(x) - w) + k * (num(y) - w))
    if CHART[0] == 'h':
        # blow-up of the corner (phi, u) = (0, -1): the line y - j0 = h - tan(phi) x, with tan(phi) = r h, through
        # the normal (tan(phi), 1) (the moments and the pieces only depend on the line)
        j0 = CHART[1]
        tau = phi * p2
        one = p2 * num(0) + num(1)
        return tau, one, (lambda x, y: tau * num(x) + (num(y) - num(j0)) - p2)
    j0 = CHART[1]
    return s, k, (lambda x, y: s * (num(x) - p2) + k * (num(y) - num(j0)))


def config_float(phi, u, cells):
    if CHART[0] == 'h':
        r, h, j0 = phi, u, CHART[1]
        tau = r * h
        return Config(FB, tau, 1.0, None, cells, t_of=lambda x, y: tau * x + (y - j0) - h, fan=True)
    if CHART[0] == 'u':
        s, k = math.sin(phi), math.cos(phi)
        w = (1 + u) / 2
        return Config(FB, s, k, None, cells, t_of=lambda x, y: s * (x - w) + k * (y - w), fan=True)
    s, k = math.sin(phi), math.cos(phi)
    j0 = CHART[1]
    return Config(FB, s, k, None, cells, t_of=lambda x, y: s * (x - u) + k * (y - j0), fan=True)


def config_ball(phi_c, u_c, cells):
    """point evaluation in ball arithmetic (center of a box)"""
    phi, u = arb(phi_c), arb(u_c)
    s, k = phi.sin(), phi.cos()
    w = (1 + u) / 2
    return Config(AB, s, k, None, cells, t_of=lambda x, y: s * (arb(x) - w) + k * (arb(y) - w), fan=True)


def config_dual(phi_c, rphi, u_c, ru, cells):
    """dual numbers over the box [phi_c +- rphi] x [u_c +- ru] (gradient w.r.t. (phi, u))"""
    phi = D(hull(phi_c - rphi, phi_c + rphi), (arb(1), arb(0)))
    u = D(hull(u_c - ru, u_c + ru), (arb(0), arb(1)))
    s, k = phi.sin(), phi.cos()
    if s.v.lower() < 0:      # phi >= 0
        s = D(hull(0, s.v.upper()), s.g)
    w = (1 + u) / 2
    return Config(DB, s, k, None, cells, t_of=lambda x, y: s * (x - w) + k * (y - w), fan=True)


def elements_of(comp):
    """comp = (hub, deps of the hub, ((thin, deps of thin), ...)) -> elements, group"""
    q, Dq, ties = comp
    elems = {q: Element(q, deps=list(Dq), mdeps=[t for t, _ in ties])}
    for d in Dq:
        elems[d] = Element(d, ill=True)
    for t, Dt in ties:
        elems[t] = Element(t, deps=list(Dt))
        for d in Dt:
            elems[d] = Element(d, ill=True)
    return list(elems.values()), list(elems)


# ---------------------------------------------------------------------------
# certification of a group on a box

def certify_group(comp, phi_c, rphi, u_c, ru, consts, cells=None, faces=None, verbose=False):
    """True if lambda_G(p) < l_lo for all p in the box (relaxed weights gamma_up)"""
    g_lo, g_up, l_lo = consts[:3]
    elems, group = elements_of(comp)
    if cells is None:
        cells = sorted(set(group))
    cd = config_dual(phi_c, rphi, u_c, ru, cells)
    # faces possibly present on the box
    def ok_box(e):
        p = cd.piece(e)
        return D.lift(p[3] - p[2]).v.upper() > 0
    gam_d = {c: D(g_up) for c in group}
    dofs, nc, Kd, Md = assemble_group(cd, elems, group, ok_box, gam_d)
    n = len(dofs)
    internal = sorted({d[1] for d in dofs[nc:]})
    # center, float: Z and C
    cf = config_float(phi_c, u_c, cells)
    dofs_f, nc_f, Kf, Mf = assemble_group(cf, elems, group, ok_box, {c: float(g_up.mid()) for c in group},
                                          internal=internal)
    assert dofs_f == dofs
    Kf, Mf = np.array(Kf, dtype=float), np.array(Mf, dtype=float)
    Kcc, Kcf, Kff = Kf[:nc, :nc], Kf[:nc, nc:], Kf[nc:, nc:]
    if n > nc:
        Z = -np.linalg.lstsq(Kff + 1e-14 * np.abs(Kff).max() * np.eye(n - nc), Kcf.T, rcond=None)[0]
        S = Kcc + Kcf @ Z
    else:
        Z = np.zeros((0, nc))
        S = Kcc
    S = (S + S.T) / 2
    w, V = scipy.linalg.eigh(S, Mf)
    T = np.vstack([np.eye(nc), Z])
    # center, balls
    cb = config_ball(phi_c, u_c, cells)
    dofs_b, nc_b, Kb, Mb = assemble_group(cb, elems, group, ok_box, {c: g_up for c in group}, internal=internal)
    Ta = arb_mat([[arb(x) for x in row] for row in T])
    Ca = arb_mat([[arb(x) for x in row] for row in V])
    Kb, Mb = arb_mat([[x for x in row] for row in Kb]), arb_mat(Mb)
    Ac = Ca.transpose() * (l_lo * Mb - Ta.transpose() * Kb * Ta) * Ca
    # derivatives on the box
    rad = (rphi, ru)
    P = None
    for k in range(NP):
        Kg = arb_mat([[D.lift(x).g[k] for x in row] for row in Kd])
        Mg = arb_mat([[D.lift(x).g[k] for x in row] for row in Md])
        Ag = Ca.transpose() * (l_lo * Mg - Ta.transpose() * Kg * Ta) * Ca
        Pk = [[abs(Ag[i, j]) * arb(rad[k]) for j in range(nc)] for i in range(nc)]
        P = Pk if P is None else [[P[i][j] + Pk[i][j] for j in range(nc)] for i in range(nc)]
    # Gershgorin on [Ac +- P]
    worst = None
    for i in range(nc):
        r = Ac[i, i] - P[i][i]
        for j in range(nc):
            if j != i:
                r = r - abs(Ac[i, j]) - P[i][j]
        lo = r.lower()
        if worst is None or lo < worst:
            worst = lo
    ok = worst > 0
    if verbose:
        marg = 1 - w[-1] / float(l_lo.mid())
        print(f'   n {n} nc {nc}  lambda_G/l_lo at center {w[-1] / float(l_lo.mid()):.5f}  '
              f'Gershgorin min {float(worst):.3e} (margin x l_lo {marg * float(l_lo.mid()):.3e})')
    return ok


if __name__ == '__main__':
    import time
    t = time.time()
    consts = constants()
    print(f'gamma_reg in [{consts[0]}, {consts[1]}] (float {consts[3]:.15g}); lambda_D >= {consts[2]} '
          f'(float {consts[4]:.15g})  {time.time() - t:.1f}s')


def config_tm(phi_c, rphi, u_c, ru, cells):
    """Taylor models over the box: phi = phi_c + rphi d1, u = u_c + ru d2"""
    phi = TMv(arb(phi_c), (arb(rphi), arb(0)))
    u = TMv(arb(u_c), (arb(0), arb(ru)))
    s, k = phi.sin(), phi.cos()
    w = (1 + u) * arb(0.5)
    return Config(TB, s, k, None, cells, t_of=lambda x, y: s * (arb(x) - w) + k * (arb(y) - w), fan=True)


def certify_group_tm(comp, phi_c, rphi, u_c, ru, consts, cells=None, verbose=False):
    """True if lambda_G(p) < l_lo on the box.  Taylor models K = K_c + sum d_k K_k + [E_K], M likewise;
    with T = [I; Z] and A = l_lo M - T^T K T: for y = C z (C^T M_c C = I),
      z^T C^T A(p) C z >= z^T A'_lin(d) z - |y|^T E_A |y|,  E_A = l_lo E_M + |T|^T E_K |T|,
      |y|^T E_A |y| <= rho(|P|^T E_A |P|) |x|^2 <= eps |z|^2,  y = P x,  eps = rho / lambda_min(P^T M_c P),
    P = defect variables of the dependents (v_d = v_q + w), scaled by the diagonal of P^T M_c P; the
    Gershgorin disks of A'_lin over d in [-1, 1]^2 must lie above eps."""
    g_lo, g_up, l_lo = consts[:3]
    elems, group = elements_of(comp)
    if cells is None:
        cells = sorted(set(group))
    ct = config_tm(phi_c, rphi, u_c, ru, cells)
    def ok_box(e):
        p = ct.piece(e)
        return TMv.lift(p[3] - p[2]).range().upper() > 0
    dofs, nc, Kt, Mt = assemble_group(ct, elems, group, ok_box, {c: TMv(g_up) for c in group},
                                      dep_basis_at_partner=True)
    n = len(dofs)
    internal = sorted({d[1] for d in dofs[nc:]})
    cf = config_float(phi_c, u_c, cells)
    dofs_f, nc_f, Kf, Mf = assemble_group(cf, elems, group, ok_box, {c: float(g_up.mid()) for c in group},
                                          internal=internal, dep_basis_at_partner=True)
    assert dofs_f == dofs
    Kf, Mf = np.array(Kf, dtype=float), np.array(Mf, dtype=float)
    Kcc, Kcf, Kff = Kf[:nc, :nc], Kf[:nc, nc:], Kf[nc:, nc:]
    if n > nc:
        Z = -np.linalg.lstsq(Kff + 1e-14 * np.abs(Kff).max() * np.eye(n - nc), Kcf.T, rcond=None)[0]
        S = Kcc + Kcf @ Z
    else:
        Z = np.zeros((0, nc))
        S = Kcc
    S = (S + S.T) / 2
    w, V = scipy.linalg.eigh(S, Mf)
    Tm = np.vstack([np.eye(nc), Z])
    Ta = arb_mat([[arb(x) for x in row] for row in Tm])
    Ca = arb_mat([[arb(x) for x in row] for row in V])
    TaT, CaT = Ta.transpose(), Ca.transpose()
    aTa = mabs(Ta)
    KC, KA, KE = tmat(Kt)
    MC, MA, ME = tmat(Mt)
    # linear part
    Ac = CaT * (l_lo * MC - TaT * KC * Ta) * Ca
    Al = [CaT * (l_lo * MA[k] - TaT * KA[k] * Ta) * Ca for k in range(NP)]
    worst = None
    for i in range(nc):
        r = Ac[i, i]
        for k in range(NP):
            r = r - abs(Al[k][i, i])
        for j in range(nc):
            if j != i:
                r = r - abs(Ac[i, j])
                for k in range(NP):
                    r = r - abs(Al[k][i, j])
        lo = r.lower()
        if worst is None or lo < worst:
            worst = lo
    # remainder
    EA = l_lo * ME + aTa.transpose() * KE * aTa
    Pm = np.eye(nc)
    pos = {d: i for i, d in enumerate(dofs[:nc])}
    for el in elems:
        for dcell in el.deps:
            for (kind, cell, b, comp) in dofs[:nc]:
                if cell == dcell:
                    Pm[pos[('c', dcell, b, comp)], pos[('c', el.cell, b, comp)]] = 1.0
    Mp = Pm.T @ Mf @ Pm
    sc = 1 / np.sqrt(np.diag(Mp))
    Pm = Pm * sc[None, :]
    Pa = arb_mat([[arb(x) for x in row] for row in Pm])
    G = mabs(Pa).transpose() * EA * mabs(Pa)
    rho = max(sum(up(G[i, j]) for j in range(nc)).upper() for i in range(nc))
    Mpp = Pa.transpose() * MC * Pa
    sig = float(scipy.linalg.eigvalsh(Pm.T @ Mf @ Pm)[0]) * 0.9
    Msh = Mpp - arb_mat([[arb(sig) if i == j else arb(0) for j in range(nc)] for i in range(nc)])
    if not ldl_pd(Msh):
        return False
    eps = arb(rho) / sig
    ok = worst > eps.upper()
    if verbose:
        marg = 1 - w[-1] / float(l_lo.mid())
        print(f'   n {n} nc {nc}  lambda_G/l_lo {w[-1] / float(l_lo.mid()):.5f}  margin {marg * float(l_lo.mid()):.3e}'
              f'  Gershgorin(lin) {float(worst):.3e}  eps {float(eps.upper()):.3e} (rho {float(rho):.2e} sig {sig:.2e})')
    return ok


def chart_hcross(p2, r_hi=None):
    """chart ('x', j0): the horizontal edge (i, j0, 0) is crossed at x* - i; chart ('h', j0), r <= r_hi: only
    the edge ending at x = 1/r_hi >= W + 1 can be crossed, at 1/r - W in [1/r_hi - W, 1]"""
    if CHART[0] == 'h':
        from arb_backend import hull
        j0 = CHART[1]
        lo = arb(1) / arb(r_hi)
        return lambda i, j: (T2(hull((lo - i).lower(), 1)) if j == j0 else None)
    if CHART[0] != 'x':
        return None
    j0 = CHART[1]
    return lambda i, j: (p2 - arb(i)) if j == j0 else None


def oracle_sign(x, y, x0, x1):
    """chart ('x', j0), phi > 0: a vertex of the grid line y = j0 is solid iff x < x* (None: undecided);
    chart ('h', j0), h > 0: iff r x < 1, (x0, x1) being then the range of r"""
    if CHART[0] == 'h' and y == CHART[1]:
        if x * x1 < 1:
            return True
        if x * x0 > 1:
            return False
        return 'amb'
    if CHART[0] != 'x' or y != CHART[1]:
        return None
    if x < x0:
        return True
    if x > x1:
        return False
    return 'amb'


def config_tm2(phi_c, rphi, u_c, ru, cells, vsign=None):
    phi = T2(arb(phi_c), (arb(rphi), arb(0)))
    u = T2(arb(u_c), (arb(0), arb(ru)))
    s, k, t_of = t_builder(phi, u, arb)
    vs = dict(vsign) if vsign is not None else {}
    if CHART[0] in 'xh':
        lo, hi = (u_c - ru, u_c + ru) if CHART[0] == 'x' else (phi_c - rphi, phi_c + rphi)
        for (i, j) in cells:
            for x in (i, i + 1):
                for y in (j, j + 1):
                    o = oracle_sign(x, y, lo, hi)
                    if o in (True, False):
                        vs.setdefault((x, y), o)
    return Config(TB2, s, k, None, cells, t_of=t_of, fan=True, vsign=vs, hcross=chart_hcross(u, phi_c + rphi))


def ambiguous_vertices(phi_c, rphi, u_c, ru, cells):
    phi = T2(arb(phi_c), (arb(rphi), arb(0)))
    u = T2(arb(u_c), (arb(0), arb(ru)))
    s, k, t_of = t_builder(phi, u, arb)
    out = set()
    lo, hi = (u_c - ru, u_c + ru) if CHART[0] != 'h' else (phi_c - rphi, phi_c + rphi)
    for (i, j) in cells:
        for x in (i, i + 1):
            for y in (j, j + 1):
                o = oracle_sign(x, y, lo, hi)
                if o == 'amb':
                    out.add((x, y))
                    continue
                if o is not None:
                    continue
                t = t_of(x, y)
                if not (TB2.is_neg(t) or TB2.is_nonneg(t)):
                    out.add((x, y))
    return sorted(out)


def crosses_horizontal(cells, vsign, t_of):
    """is a horizontal edge of the cells crossed by the line (left end solid, right end void)?"""
    def solid(x, y):
        if (x, y) in vsign:
            return vsign[(x, y)]
        return TB2.is_neg(t_of(x, y))
    for (i, j) in cells:
        for y in (j, j + 1):
            if solid(i, y) and not solid(i + 1, y):
                return True
    return False


def certify_group_branches(comp, phi_c, rphi, u_c, ru, consts, maxv=4, info=None, skip_hcross=False):
    """certify_group_tm2 for every feasible choice of the signs of the vertices that the box leaves
    undecided: on the part of the box where a choice holds, the matrices are the smooth formulas of
    this choice"""
    elems, group = elements_of(comp)
    cells = sorted(set(group))
    amb = ambiguous_vertices(phi_c, rphi, u_c, ru, cells)
    if len(amb) > maxv:
        if info is not None:
            info['error'] = f'{len(amb)} ambiguous vertices'
        return False
    from hho_local import InfeasibleSigns
    worst = None
    if skip_hcross:
        phi = T2(arb(phi_c), (arb(rphi), arb(0)))
        u = T2(arb(u_c), (arb(0), arb(ru)))
        t_of = t_builder(phi, u, arb)[2]
    nskip = 0
    for signs in itertools.product((True, False), repeat=len(amb)):
        vs = dict(zip(amb, signs))
        if skip_hcross and crosses_horizontal(cells, vs, t_of):
            nskip += 1
            continue          # a horizontal edge is crossed: chart ('x', j0)
        sub = {}
        try:
            ok = certify_group_tm2(comp, phi_c, rphi, u_c, ru, consts, cells=cells, info=sub, vsign=vs)
        except InfeasibleSigns:
            continue
        if not ok:
            if info is not None:
                info.update(sub)
                info['signs'] = str(vs)
            return False
        sl = sub['gersh'] - sub['eps']
        worst = sl if worst is None else min(worst, sl)
        if info is not None:
            info.setdefault('ratio', sub['ratio'])
    if info is not None:
        info['gersh'] = worst if worst is not None else 0.0
        info['eps'] = 0.0
        info['hskip'] = nskip
    return True


def certify_group_tm2(comp, phi_c, rphi, u_c, ru, consts, cells=None, verbose=False, info=None, vsign=None):
    """as certify_group_tm, with second-order Taylor models: the linear and quadratic parts enter the
    Gershgorin disks through the exact congruence, the remainder through eps"""
    g_lo, g_up, l_lo = consts[:3]
    elems, group = elements_of(comp)
    if cells is None:
        cells = sorted(set(group))
    ct = config_tm2(phi_c, rphi, u_c, ru, cells, vsign=vsign)
    def ok_box(e):
        p = ct.piece(e)
        return T2.lift(p[3] - p[2]).range().upper() > 0
    dofs, nc, Kt, Mt = assemble_group(ct, elems, group, ok_box, {c: T2(g_up) for c in group},
                                      dep_basis_at_partner=True)
    n = len(dofs)
    internal = sorted({d[1] for d in dofs[nc:]})
    cf = config_float(phi_c, u_c, cells)
    dofs_f, nc_f, Kf, Mf = assemble_group(cf, elems, group, ok_box, {c: float(g_up.mid()) for c in group},
                                          internal=internal, dep_basis_at_partner=True)
    assert dofs_f == dofs
    Kf, Mf = np.array(Kf, dtype=float), np.array(Mf, dtype=float)
    Kcc, Kcf, Kff = Kf[:nc, :nc], Kf[:nc, nc:], Kf[nc:, nc:]
    if n > nc:
        Z = -np.linalg.lstsq(Kff + 1e-14 * np.abs(Kff).max() * np.eye(n - nc), Kcf.T, rcond=None)[0]
        S = Kcc + Kcf @ Z
    else:
        Z = np.zeros((0, nc))
        S = Kcc
    S = (S + S.T) / 2
    w, V = scipy.linalg.eigh(S, Mf)
    Tm = np.vstack([np.eye(nc), Z])
    Ta = arb_mat([[arb(x) for x in row] for row in Tm])
    Ca = arb_mat([[arb(x) for x in row] for row in V])
    TaT, CaT = Ta.transpose(), Ca.transpose()
    aTa = mabs(Ta)
    KC, KA, KQ, KE = tmat2(Kt)
    MC, MA, MQ, ME = tmat2(Mt)
    cong = lambda Mx, Kx: CaT * (l_lo * Mx - TaT * Kx * Ta) * Ca
    Ac = cong(MC, KC)
    Ap = [cong(MA[k], KA[k]) for k in range(NP)] + [cong(MQ[k], KQ[k]) for k in range(NQ)]
    worst = None
    for i in range(nc):
        r = Ac[i, i]
        for X in Ap:
            r = r - abs(X[i, i])
        for j in range(nc):
            if j != i:
                r = r - abs(Ac[i, j])
                for X in Ap:
                    r = r - abs(X[i, j])
        lo = r.lower()
        if worst is None or lo < worst:
            worst = lo
    EA = l_lo * ME + aTa.transpose() * KE * aTa
    Pm = np.eye(nc)
    pos = {d: i for i, d in enumerate(dofs[:nc])}
    for el in elems:
        for dcell in el.deps:
            for (kind, cell, b, comp) in dofs[:nc]:
                if cell == dcell:
                    Pm[pos[('c', dcell, b, comp)], pos[('c', el.cell, b, comp)]] = 1.0
    sc = 1 / np.sqrt(np.diag(Pm.T @ Mf @ Pm))
    Pm = Pm * sc[None, :]
    Pa = arb_mat([[arb(x) for x in row] for row in Pm])
    G = mabs(Pa).transpose() * EA * mabs(Pa)
    rho = max(sum(up(G[i, j]) for j in range(nc)).upper() for i in range(nc))
    sig = float(scipy.linalg.eigvalsh(Pm.T @ Mf @ Pm)[0]) * 0.9
    Msh = Pa.transpose() * MC * Pa - arb_mat([[arb(sig) if i == j else arb(0) for j in range(nc)] for i in range(nc)])
    if not ldl_pd(Msh):
        return False
    eps = arb(rho) / sig
    ok = worst > eps.upper()
    marg = (1 - w[-1] / float(l_lo.mid())) * float(l_lo.mid())
    if info is not None:
        info.update(ratio=w[-1] / float(l_lo.mid()), margin=marg, gersh=float(worst), eps=float(eps.upper()))
    if verbose:
        print(f'   n {n} nc {nc}  lambda_G/l_lo {w[-1] / float(l_lo.mid()):.5f}  margin {marg:.3e}'
              f'  Gershgorin {float(worst):.3e}  eps {float(eps.upper()):.3e} (rho {float(rho):.2e} sig {sig:.2e})')
    return ok
