#!/usr/bin/env python3
"""Local matrices of a group of elements (second-order formulation, free surface)
in the model of hho_local.py, and the certificate of Theorem cert: the faces
internal to the group are eliminated, the others set to zero.

An element is a cell of the grid (its solid part), with
  ill   : ill-cut subcell (no reconstruction, stabilization with the weight of its partner)
  deps  : dependent ill-cut subcells (cluster reconstruction, s^N, mass stabilization eta_M)
  mdeps : thin elements tied to it by the mass stabilization eta_thin (on this element)
  gamma : weight of the stabilization (tau = gamma 2 mu / h)
"""
import math
import numpy as np
from hho_local import Poly, Config, FloatBackend, Fr


class Element:
    def __init__(self, cell, ill=False, deps=(), mdeps=(), gamma=None):
        self.cell, self.ill, self.deps, self.mdeps, self.gamma = cell, ill, list(deps), list(mdeps), gamma


def center(cell):
    return (cell[0] + 0.5, cell[1] + 0.5)


class Assembler:
    """Dense local matrices over a list of (cell or face) dofs, generic scalars"""

    def __init__(self, cfg, faces_ok):
        self.cfg = cfg
        self.B = cfg.B
        self.faces_ok = faces_ok   # edge -> bool: piece present (l > 0)
        self.bc = {}               # cell -> cell whose center centers its basis (dependents: partner)

    def basis_in(self, cell, region):
        """cell basis of the element of cell, in the local coordinates of the cell region"""
        b = self.bc.get(cell, cell)
        if b == region:
            return self.cfg.cb
        sh = (b[0] - region[0], b[1] - region[1])
        return [p.shift(-sh[0], -sh[1]) for p in self.cfg.cb]

    def element_faces(self, cell):
        return [(e, nrm) for (e, nrm) in Config.cell_edges(cell) if self.faces_ok(e)]

    # dofs: ('c', cell, b, comp) and ('f', edge, j, comp)
    def cell_dofs(self, cell):
        nb = len(self.cfg.cb)
        return [('c', cell, b, comp) for b in range(nb) for comp in range(2)]

    def face_dofs(self, edge):
        return [('f', edge, j, comp) for j in range(self.cfg.kf + 1) for comp in range(2)]

    def reconstruction(self, e, elems, split=False):
        """(cols, K) of the reconstruction energy of the cluster of e, K = B^T Mu^-1 W Mu^-1 B; split:
        the faces of the dependents have their own columns (tagged with the dependent), as in the
        local matrix of the C++ code (critical weight on the own faces)"""
        cfg, B = self.cfg, self.B
        ce = center(e.cell)
        members = [e.cell] + list(e.deps)
        cols = []
        tag = lambda x: (x,) if (split and x != e.cell) else ()
        for x in members:
            cols += self.cell_dofs(x)
            for (edge, nrm) in self.element_faces(x):
                cols += [d + tag(x) for d in self.face_dofs(edge)]
        idx = {d: i for i, d in enumerate(cols)}
        nd = len(cfg.db)
        rows = [(a, c) for a in range(nd) for c in range(3)]
        R = len(rows)
        Bm = [[B.zero] * len(cols) for _ in range(R)]
        Gm = [[B.zero] * nd for _ in range(nd)]
        for x in members:
            cx = center(x)
            sh = (cx[0] - ce[0], cx[1] - ce[1])
            geo = cfg.geo[x]
            psi = [p.shift(sh[0], sh[1]) for p in cfg.db]   # psi_a in the coordinates of x
            for a in range(nd):
                for a2 in range(nd):
                    Gm[a][a2] = Gm[a][a2] + geo.integrate(psi[a] * psi[a2])
            # cell term: sum_j (E_c)_{comp j} (psi_a, d_j phi_b)_x
            cbx = self.basis_in(x, x)
            for b, phi in enumerate(cbx):
                dphi = [phi.deriv(0), phi.deriv(1)]
                ints = [[geo.integrate(psi[a] * dphi[j]) for j in range(2)] for a in range(nd)]
                for a in range(nd):
                    for c, Ec in enumerate(cfg.E):
                        for comp in range(2):
                            v = B.zero
                            for j in range(2):
                                if Ec[comp][j] != 0:
                                    v = v + ints[a][j] * B.const(Ec[comp][j])
                            Bm[a * 3 + c][idx[('c', x, b, comp)]] += v
            # face terms
            for (edge, nrm) in self.element_faces(x):
                for a in range(nd):
                    bj, l = cfg.face_betas_k(psi[a], cx, edge)
                    I = [l * x for x in bj]
                    for c, Ec in enumerate(cfg.E):
                        En = [Ec[comp][0] * nrm[0] + Ec[comp][1] * nrm[1] for comp in range(2)]
                        for comp in range(2):
                            if En[comp] == 0:
                                continue
                            w = B.const(En[comp])
                            for j in range(cfg.kf + 1):
                                Bm[a * 3 + c][idx[('f', edge, j, comp) + tag(x)]] += w * I[j]
                            for b, phi in enumerate(cbx):
                                p0, _, _ = cfg.face_betas(psi[a] * phi, cx, edge)
                                Bm[a * 3 + c][idx[('c', x, b, comp)]] -= w * l * p0
        return cols, Bm, Gm

    def reconstruction_matrix_float(self, e, elems, split=False):
        cfg = self.cfg
        cols, Bm, Gm = self.reconstruction(e, elems, split)
        Bm = np.array(Bm, dtype=float)
        G = np.array(Gm, dtype=float)
        nd = G.shape[0]
        Mu = np.kron(G, np.eye(3))
        tr = np.array([1.0, 1.0, 0.0])
        W = 2 * cfg.mu * Mu + cfg.lam * np.kron(G, np.outer(tr, tr))
        X = np.linalg.solve(Mu, Bm)
        return cols, X.T @ W @ X

    def stabilization(self, cell, tau):
        """(cols, K): tau sum_F l sum_j (beta_j(v_T) - zeta_j)^2 componentwise"""
        cfg, B = self.cfg, self.B
        cx = center(cell)
        cols = list(self.cell_dofs(cell))
        faces = self.element_faces(cell)
        for (edge, nrm) in faces:
            cols += self.face_dofs(edge)
        idx = {d: i for i, d in enumerate(cols)}
        n = len(cols)
        K = [[B.zero] * n for _ in range(n)]
        for (edge, nrm) in faces:
            betas = [cfg.face_betas_k(phi, cx, edge) for phi in self.basis_in(cell, cell)]
            l = betas[0][1]
            betas = [b for b, _ in betas]
            for comp in range(2):
                for j in range(cfg.kf + 1):
                    r = {}
                    for b in range(len(cfg.cb)):
                        r[idx[('c', cell, b, comp)]] = betas[b][j]
                    r[idx[('f', edge, j, comp)]] = -B.one
                    for p, vp in r.items():
                        for q, vq in r.items():
                            K[p][q] = K[p][q] + tau * l * vp * vq
        return cols, K

    def face_mass(self, cells):
        """diagonal face mass (unit weight) on the faces of the cells: l per dof"""
        out = {}
        for cell in cells:
            for (edge, nrm) in self.element_faces(cell):
                l = self.cfg.piece(edge)[3] - self.cfg.piece(edge)[2]
                for d in self.face_dofs(edge):
                    out[d] = l
        return out

    def l2_tie(self, on_cell, other_cell):
        """(cols, R): int_{on} (v_other - v_on) . (v_other - v_on), componentwise"""
        cfg, B = self.cfg, self.B
        co, cx = center(on_cell), center(other_cell)
        sh = (cx[0] - co[0], cx[1] - co[1])
        geo = cfg.geo[on_cell]
        pe = self.basis_in(on_cell, on_cell)
        pd = self.basis_in(other_cell, on_cell)   # basis of other_cell in the coordinates of on_cell
        nb = len(pe)
        cols = self.cell_dofs(on_cell) + self.cell_dofs(other_cell)
        n = len(cols)
        K = [[B.zero] * n for _ in range(n)]
        for b in range(nb):
            for b2 in range(nb):
                ee = geo.integrate(pe[b] * pe[b2])
                ed = geo.integrate(pe[b] * pd[b2])
                dd = geo.integrate(pd[b] * pd[b2])
                for comp in range(2):
                    i, j = 2 * b + comp, 2 * b2 + comp
                    K[i][j] += ee
                    K[nb * 2 + i][nb * 2 + j] += dd
                    K[i][nb * 2 + j] -= ed
                    K[nb * 2 + j][i] -= ed
        return cols, K

    def cell_mass(self, cell):
        cfg = self.cfg
        geo = cfg.geo[cell]
        cols = self.cell_dofs(cell)
        nb = len(cfg.cb)
        K = [[self.B.zero] * len(cols) for _ in range(len(cols))]
        cb = self.basis_in(cell, cell)
        for b in range(nb):
            for b2 in range(nb):
                v = geo.integrate(cb[b] * cb[b2])
                for comp in range(2):
                    K[2 * b + comp][2 * b2 + comp] = v
        return cols, K


def float_add(A, index, cols, K, scale=1.0):
    K = np.asarray(K, dtype=float)
    ii = [index.get(c) for c in cols]
    for p, ip in enumerate(ii):
        if ip is None:
            continue
        for q, iq in enumerate(ii):
            if iq is None:
                continue
            A[ip, iq] += scale * K[p, q]


def critical_weight(asm, e, elems_by_cell):
    """gamma*_e = lambda_max(A_ff, (2 mu / h) S_ff) on the own faces of e (split_dep > 0: the faces of
    the dependents are not counted)"""
    cfg = asm.cfg
    cols, K = asm.reconstruction_matrix_float(e, elems_by_cell, split=True)
    fm = asm.face_mass([e.cell])
    idx = [i for i, d in enumerate(cols) if d[0] == 'f' and len(d) == 4 and fm.get(d, 0) > 0]
    A = K[np.ix_(idx, idx)]
    S = np.diag([fm[cols[i]] for i in idx]) * (2 * cfg.mu / cfg.h)
    import scipy.linalg
    return scipy.linalg.eigh(A, S, eigvals_only=True)[-1]


def float_group(cfg, elems, group, faces_ok, gamma):
    """K (cells + internal faces) and M (cells) of the group, float; gamma: cell -> weight"""
    asm = Assembler(cfg, faces_ok)
    E = {el.cell: el for el in elems}
    gset = set(group)
    # internal pieces: both adjacent cells in the group (pieces present)
    count = {}
    for cell in group:
        for (edge, nrm) in asm.element_faces(cell):
            count[edge] = count.get(edge, 0) + 1
    internal = [edge for edge, n in count.items() if n == 2]
    dofs = []
    for cell in group:
        dofs += asm.cell_dofs(cell)
    nc = len(dofs)
    for edge in internal:
        dofs += asm.face_dofs(edge)
    index = {d: i for i, d in enumerate(dofs)}
    n = len(dofs)
    K = np.zeros((n, n))
    M = np.zeros((nc, nc))
    for cell in group:
        el = E[cell]
        tau = gamma[cell] * 2 * cfg.mu / cfg.h
        if not el.ill:
            cols, Kr = asm.reconstruction_matrix_float(el, E)
            float_add(K, index, cols, Kr)
        cols, Ks = asm.stabilization(cell, tau)
        float_add(K, index, cols, Ks)
        cols, Mm = asm.cell_mass(cell)
        float_add(M, index, cols, Mm, cfg.rho)
        for d in el.deps:
            cols, R = asm.l2_tie(cell, d)
            wN = cfg.eta_N * (cfg.lam + 2 * cfg.mu) / cfg.h ** 2
            float_add(K, index, cols, R, wN)
            float_add(M, index, cols, R, cfg.eta_M * cfg.rho)
        for t in el.mdeps:
            cols, R = asm.l2_tie(cell, t)
            float_add(M, index, cols, R, cfg.eta_thin * cfg.rho)
    return K, M, nc


def schur_lambda(K, M, nc):
    import scipy.linalg
    Kcc, Kcf, Kff = K[:nc, :nc], K[:nc, nc:], K[nc:, nc:]
    S = Kcc - Kcf @ np.linalg.solve(Kff, Kcf.T) if Kff.size else Kcc
    return scipy.linalg.eigh(S, M, eigvals_only=True)[-1]


# ---------------------------------------------------------------------------
# generic assembly (float or arb), with the list of the dofs

def rec_energy(cfg, Bm, Gm):
    """B^T Mu^-1 W Mu^-1 B as a float numpy array or a flint arb_mat"""
    if cfg.B is FloatBackend:
        Bf = np.array(Bm, dtype=float)
        G = np.array(Gm, dtype=float)
        Mu = np.kron(G, np.eye(3))
        tr = np.array([1.0, 1.0, 0.0])
        Wm = 2 * float(cfg.mu) * Mu + float(cfg.lam) * np.kron(G, np.outer(tr, tr))
        X = np.linalg.solve(Mu, Bf)
        return X.T @ Wm @ X
    from flint import arb_mat, arb
    if cfg.B.__name__ == 'DualBackend':
        return rec_energy_dual(cfg, Bm, Gm)
    if cfg.B.__name__ == 'TMBackend':
        return rec_energy_tm(cfg, Bm, Gm)
    if cfg.B.__name__ == 'TM2Backend':
        return rec_energy_tm2(cfg, Bm, Gm)
    nd = len(Gm)
    Mu = [[arb(0)] * (3 * nd) for _ in range(3 * nd)]
    Wm = [[arb(0)] * (3 * nd) for _ in range(3 * nd)]
    tr = [1, 1, 0]
    for a in range(nd):
        for b in range(nd):
            for c in range(3):
                Mu[3 * a + c][3 * b + c] = Gm[a][b]
                for c2 in range(3):
                    v = cfg.lam * Gm[a][b] * (tr[c] * tr[c2])
                    if c == c2:
                        v = v + 2 * cfg.mu * Gm[a][b]
                    Wm[3 * a + c][3 * b + c2] = v
    X = arb_mat(Mu).solve(arb_mat(Bm))
    return X.transpose() * arb_mat(Wm) * X


def assemble_group(cfg, elems, group, faces_ok, gamma, internal=None, dep_basis_at_partner=False):
    """dofs (cells of the group, then internal faces), K (n x n) and M (nc x nc), entries of the
    backend of cfg; gamma: cell -> weight (backend scalar); internal: list of edges (default:
    the pieces shared by two cells of the group)"""
    B = cfg.B
    asm = Assembler(cfg, faces_ok)
    E = {el.cell: el for el in elems}
    if dep_basis_at_partner:
        for el in elems:
            for d in el.deps:
                asm.bc[d] = el.cell
    if internal is None:
        count = {}
        for cell in group:
            for (edge, nrm) in asm.element_faces(cell):
                count[edge] = count.get(edge, 0) + 1
        internal = sorted(edge for edge, n in count.items() if n == 2)
    dofs = []
    for cell in group:
        dofs += asm.cell_dofs(cell)
    nc = len(dofs)
    for edge in internal:
        dofs += asm.face_dofs(edge)
    index = {d: i for i, d in enumerate(dofs)}
    n = len(dofs)
    K = [[B.zero] * n for _ in range(n)]
    M = [[B.zero] * nc for _ in range(nc)]

    def add(A, cols, L, scale=None):
        ii = [index.get(c) for c in cols]
        isarr = not isinstance(L, list)
        for p, ip in enumerate(ii):
            if ip is None:
                continue
            for q, iq in enumerate(ii):
                if iq is None:
                    continue
                v = L[p, q] if isarr else L[p][q]
                if scale is not None:
                    v = v * scale
                A[ip][iq] = A[ip][iq] + v

    wN = cfg.eta_N * (cfg.lam + 2 * cfg.mu) / (cfg.h * cfg.h)
    for cell in group:
        el = E[cell]
        tau = gamma[cell] * 2 * cfg.mu / cfg.h
        if not el.ill:
            cols, Bm, Gm = asm.reconstruction(el, E)
            add(K, cols, rec_energy(cfg, Bm, Gm))
        cols, Ks = asm.stabilization(cell, tau)
        add(K, cols, Ks)
        cols, Mm = asm.cell_mass(cell)
        add(M, cols, Mm, cfg.rho)
        for d in el.deps:
            cols, R = asm.l2_tie(cell, d)
            add(K, cols, R, wN)
            add(M, cols, R, cfg.eta_M * cfg.rho)
        for t in el.mdeps:
            cols, R = asm.l2_tie(cell, t)
            add(M, cols, R, cfg.eta_thin * cfg.rho)
    return dofs, nc, K, M


def rec_energy_dual(cfg, Bm, Gm):
    """B^T Mu^-1 W Mu^-1 B with its gradient (values and gradients as arb_mat), returned as a list of
    lists of dual numbers"""
    from flint import arb_mat, arb
    from dual import D, NP
    nd = len(Gm)
    n = 3 * nd
    tr = [1, 1, 0]
    Mu = [[D(arb(0))] * n for _ in range(n)]
    Wm = [[D(arb(0))] * n for _ in range(n)]
    lam2, mu2 = cfg.lam, 2 * cfg.mu
    for a in range(nd):
        for b in range(nd):
            for c in range(3):
                Mu[3 * a + c][3 * b + c] = Gm[a][b]
                for c2 in range(3):
                    v = lam2 * Gm[a][b] * (tr[c] * tr[c2])
                    if c == c2:
                        v = v + mu2 * Gm[a][b]
                    Wm[3 * a + c][3 * b + c2] = v
    def split(L):
        L = [[D.lift(x) for x in row] for row in L]
        return arb_mat([[x.v for x in row] for row in L]), [arb_mat([[x.g[k] for x in row] for row in L]) for k in range(NP)]
    Mv, Mg = split(Mu)
    Bv, Bg = split(Bm)
    Wv, Wg = split(Wm)
    X = Mv.solve(Bv)
    Xt = X.transpose()
    K = Xt * Wv * X
    dK = []
    for k in range(NP):
        dX = Mv.solve(Bg[k] - Mg[k] * X)
        dK.append(dX.transpose() * Wv * X + Xt * Wg[k] * X + Xt * Wv * dX)
    r, c = K.nrows(), K.ncols()
    return [[D(K[i, j], tuple(dK[k][i, j] for k in range(NP))) for j in range(c)] for i in range(r)]


def rec_energy_tm(cfg, Bm, Gm):
    """B^T Mu^-1 W Mu^-1 B for Taylor models (lists of lists of T)"""
    from tm import T, tmat, tlist, tsolve, tmatmul, ttranspose
    from flint import arb
    nd = len(Gm)
    n = 3 * nd
    tr = [1, 1, 0]
    Z0 = T(arb(0))
    Mu = [[Z0] * n for _ in range(n)]
    Wm = [[Z0] * n for _ in range(n)]
    for a in range(nd):
        for b in range(nd):
            for c in range(3):
                Mu[3 * a + c][3 * b + c] = Gm[a][b]
                for c2 in range(3):
                    v = cfg.lam * Gm[a][b] * (tr[c] * tr[c2])
                    if c == c2:
                        v = v + 2 * cfg.mu * Gm[a][b]
                    Wm[3 * a + c][3 * b + c2] = v
    X = tsolve(tmat(Mu), tmat(Bm))
    K = tmatmul(tmatmul(ttranspose(X), tmat(Wm)), X)
    return tlist(*K)


def rec_energy_tm2(cfg, Bm, Gm):
    """B^T Mu^-1 W Mu^-1 B for second-order Taylor models"""
    from tm2 import T2, tmat2, tlist2, tsolve2, tmatmul2, ttranspose2
    from flint import arb
    nd = len(Gm)
    n = 3 * nd
    tr = [1, 1, 0]
    Z0 = T2(arb(0))
    Mu = [[Z0] * n for _ in range(n)]
    Wm = [[Z0] * n for _ in range(n)]
    for a in range(nd):
        for b in range(nd):
            for c in range(3):
                Mu[3 * a + c][3 * b + c] = Gm[a][b]
                for c2 in range(3):
                    v = cfg.lam * Gm[a][b] * (tr[c] * tr[c2])
                    if c == c2:
                        v = v + 2 * cfg.mu * Gm[a][b]
                    Wm[3 * a + c][3 * b + c2] = v
    X = tsolve2(tmat2(Mu), tmat2(Bm))
    K = tmatmul2(tmatmul2(ttranspose2(X), tmat2(Wm)), X)
    return tlist2(*K)
