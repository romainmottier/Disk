#!/usr/bin/env python3
"""Float exploration of the relaxed group certificate over straight lines (quadrangles,
free surface, k = 1): all the groups that the rules of the method can produce
around a cut root cell, with
  - the partner of an ill-cut subcell: any face neighbor whose solid part is
    fat (diagonal neighbors if there is none), which contains the choices of
    make_polynomial_extension (largest subcell, ties, steps 3-4 of the pairing);
  - the dependents of a partner: any subset of its candidate dependents;
  - mass ties: kept only for the elements whose own relative measure is below
    theta_M (dropping a tie lowers the mass: upper bound), the target being any
    fat neighbor (own measure >= theta_M) of largest own measure (ties: all);
  - stabilization weight gamma_reg for every element (gamma = min(gamma*,
    gamma_reg) <= gamma_reg, and lambda_G is nondecreasing in the weights).
usage: explore.py nphi nu [workers]"""
import sys, math, itertools
import numpy as np
from hho_local import Config, FloatBackend
from group import Element, float_group, schur_lambda, critical_weight, Assembler

THETA, THETA_M = 0.5, 0.9
W = 5   # window [-W, W]^2 around the root (0, 0)


def gamma_reg():
    cfg = Config(FloatBackend, 0.0, 1.0, 10.0, [(0, 0)])
    asm = Assembler(cfg, lambda e: True)
    return critical_weight(asm, Element((0, 0)), {})


def lambda_D(g):
    cfg = Config(FloatBackend, 0.0, 1.0, 10.0, [(0, 0)])
    K, M, nc = float_group(cfg, [Element((0, 0))], [(0, 0)], lambda e: True, {(0, 0): g})
    return schur_lambda(K[:nc, :nc], M, nc)


class Window:
    def __init__(self, phi, u):
        s, k = math.sin(phi), math.cos(phi)
        self.nx, self.ny = s, k
        # root (0, 0): center (0.5, 0.5), line at the local offset u (s + k) / 2
        self.c = s * 0.5 + k * 0.5 + u * (s + k) / 2
        cells = [(i, j) for i in range(-W, W + 1) for j in range(-W, W + 1)]
        self.cfg = Config(FloatBackend, s, k, self.c, cells)
        self.f = {cl: self.cfg.frac(cl) for cl in cells}
        self.present = {cl for cl in cells if self.f[cl] > 1e-14}

    def faces_ok(self, edge):
        p = self.cfg.piece(edge)
        return p[3] - p[2] > 1e-13

    def ill(self, cl):
        return self.f[cl] < THETA

    def nbrs4(self, cl):
        i, j = cl
        return [(i + 1, j), (i - 1, j), (i, j + 1), (i, j - 1)]

    def nbrsd(self, cl):
        i, j = cl
        return [(i + 1, j + 1), (i - 1, j + 1), (i + 1, j - 1), (i - 1, j - 1)]

    def inside(self, cl):
        return abs(cl[0]) <= W and abs(cl[1]) <= W

    # statuses of the cells: S uncut solid, V void (uncut), N solid ill-cut (KO_NEG), P solid fat cut (KO_POS)
    def status(self, cl):
        f = self.f[cl]
        if f >= 1 - 1e-13:
            return 'S'
        if f <= 1e-13:
            return 'V'
        return 'N' if f < THETA else 'P'

    @staticmethod
    def argmins(items, tol=1e-12):
        if not items:
            return []
        m = min(v for _, v in items)
        return [x for x, v in items if v <= m + tol]

    def best1(self, r):
        """find_good_neighbor(r, solid side, largest_subcell): candidates up to the ties"""
        items = [(p, 0.0 if self.status(p) == 'S' else 1 - self.f[p]) for p in self.nbrs4(r)
                 if self.inside(p) and self.status(p) in 'SP']
        if items:
            return self.argmins(items)
        items = [(p, 0.0) for p in self.nbrsd(r) if self.inside(p) and self.status(p) == 'S']
        if items:
            return self.argmins(items)
        return self.argmins([(p, 1 - self.f[p]) for p in self.nbrsd(r) if self.inside(p) and self.status(p) == 'P'])

    def void_targets(self, X):
        """find_good_neighbor(X, void side): the solid-ill cells X may target (empty if an uncut void
        neighbor is preferred)"""
        items = []
        for p in self.nbrs4(X):
            if not self.inside(p):
                continue
            st = self.status(p)
            if st == 'V':
                items.append((p, 0.0))
            elif st == 'N':
                items.append((p, self.f[p]))
        return [p for p in self.argmins(items) if self.status(p) == 'N']

    def pairing(self):
        """possible partners of every solid-ill cell (make_pairing_tables + step 4, up to the ties and
        the order of the cells): dict r -> set of partners"""
        cells = [cl for cl in self.f if self.status(cl) == 'N' and max(abs(cl[0]), abs(cl[1])) <= W - 1]
        b1 = {r: self.best1(r) for r in cells}
        forced = {b[0] for b in b1.values() if len(b) == 1}       # targeted for sure
        maybe = set(x for b in b1.values() for x in b)              # possibly targeted
        # void side: KO_POS cells X not surely targeted, targeting r
        xs = {}
        for X in self.f:
            if self.status(X) != 'P' or X in forced or max(abs(X[0]), abs(X[1])) > W - 1:
                continue
            for r in self.void_targets(X):
                xs.setdefault(r, set()).add(X)
        out = {}
        for r in cells:
            P = set()
            for c1 in b1[r]:
                if r not in xs:
                    P.add(c1)
                    continue
                # step 3: removal if c1 is not KO_POS, or if c1 may have several dependents
                shared = sum(1 for r2 in cells if c1 in b1[r2]) > 1
                if self.status(c1) == 'P' and not shared:
                    P.add(c1)
                else:
                    P |= xs[r]
                    if self.status(c1) == 'P':
                        P.add(c1)   # the count may drop below 2 when the other dependents move first
            out[r] = P
        return out

    def piece_nbrs(self, cl):
        """elements sharing a solid piece of face with cl"""
        out = []
        for (edge, nrm) in Config.cell_edges(cl):
            if not self.faces_ok(edge):
                continue
            i, j, o = edge
            # neighbor across the edge
            if o == 0:
                nb = (i, j - 1) if (i, j) == cl else (i, j)
            else:
                nb = (i - 1, j) if (i, j) == cl else (i, j)
            if self.inside(nb) and nb in self.present:
                out.append(nb)
        return out

    def tie_targets(self, e, D):
        ring = set()
        for x in [e] + list(D):
            ring.update(self.piece_nbrs(x))
        ring.discard(e)
        ok = [p for p in ring if not self.ill(p) and self.f[p] >= THETA_M]
        if not ok:
            # through a vertex: neighbors of the ring touching the cluster
            cl_cells = [e] + list(D)
            near = set()
            for n in ring:
                for p in self.piece_nbrs(n):
                    if p != e and not self.ill(p) and self.f[p] >= THETA_M and \
                            any(max(abs(p[0] - x[0]), abs(p[1] - x[1])) <= 1 for x in cl_cells):
                        near.add(p)
            ok = list(near)
        if not ok:
            return []
        m = max(self.f[p] for p in ok)
        return [p for p in ok if self.f[p] >= m - 1e-12]


def subsets(xs):
    for r in range(len(xs) + 1):
        for c in itertools.combinations(xs, r):
            yield list(c)


def components(w):
    """relaxed components (stars) containing the root"""
    root = (0, 0)
    out = set()
    pres = [cl for cl in w.present if max(abs(cl[0]), abs(cl[1])) <= W - 1]
    dep_cands = {}
    for r, P in w.pairing().items():
        for p in P:
            dep_cands.setdefault(p, []).append(r)
    # hubs: own >= theta_M (their own ties dropped); thin: theta <= own < theta_M
    near = [cl for cl in pres if max(abs(cl[0]), abs(cl[1])) <= 4]
    for q in near:
        if w.ill(q):
            continue
        Dq_all = dep_cands.get(q, [])
        if w.f[q] >= THETA_M:
            # thin elements that may tie to q
            thin = [t for t in pres if not w.ill(t) and w.f[t] < THETA_M and max(abs(t[0] - q[0]), abs(t[1] - q[1])) <= 2]
            for Dq in subsets(Dq_all):
                # options per thin element: not tied to q, or tied with a dependent set D_t
                opts = []
                for t in thin:
                    o = [None]
                    for Dt in subsets([d for d in dep_cands.get(t, []) if d not in Dq]):
                        if q in w.tie_targets(t, Dt):
                            o.append(tuple(Dt))
                    opts.append(o)
                for choice in itertools.product(*opts):
                    used = set(Dq)
                    comp = [q] + list(Dq)
                    ties = []
                    okc = True
                    for t, Dt in zip(thin, choice):
                        if Dt is None:
                            continue
                        if used & set(Dt):
                            okc = False
                            break
                        used |= set(Dt)
                        comp += [t] + list(Dt)
                        ties.append((t, Dt))
                    if not okc or root not in comp:
                        continue
                    out.add((q, tuple(sorted(Dq)), tuple(sorted((t, tuple(sorted(Dt))) for t, Dt in ties))))
        else:
            # thin element untied (no fat neighbor): its cluster alone
            for Dq in subsets(Dq_all):
                if not w.tie_targets(q, Dq) and root in [q] + Dq:
                    out.add((q, tuple(sorted(Dq)), ()))
    return out


def certify(w, comp, g, lD):
    q, Dq, ties = comp
    elems = {}
    elems[q] = Element(q, deps=list(Dq), mdeps=[t for t, _ in ties])
    for d in Dq:
        elems[d] = Element(d, ill=True)
    for t, Dt in ties:
        elems[t] = Element(t, deps=list(Dt))
        for d in Dt:
            elems[d] = Element(d, ill=True)
    group = list(elems)
    gam = {cl: g for cl in group}
    K, M, nc = float_group(w.cfg, list(elems.values()), group, w.faces_ok, gam)
    return schur_lambda(K, M, nc) / lD


def run(args):
    phi, u, g, lD = args
    w = Window(phi, u)
    res = []
    for comp in components(w):
        res.append((certify(w, comp, g, lD), comp))
    res.sort(key=lambda x: -x[0])
    return phi, u, res


if __name__ == '__main__':
    nphi, nu = int(sys.argv[1]), int(sys.argv[2])
    nw = int(sys.argv[3]) if len(sys.argv) > 3 else 8
    g = gamma_reg()
    lD = lambda_D(g)
    print(f'gamma_reg {g:.10f} lambda_D {lD:.10f}', flush=True)
    phis = [math.radians(45) * (i + 0.5) / nphi for i in range(nphi)] + [0.0, math.radians(45)]
    us = [-1 + 2 * (j + 0.5) / nu for j in range(nu)]
    tasks = [(p, u, g, lD) for p in phis for u in us]
    from multiprocessing import Pool
    worst = []
    ncomp = 0
    with Pool(nw) as pool:
        for phi, u, res in pool.imap_unordered(run, tasks, chunksize=4):
            ncomp += len(res)
            if res:
                worst.append((res[0][0], math.degrees(phi), u, res[0][1], len(res)))
    worst.sort(key=lambda x: -x[0])
    print(f'{len(tasks)} configurations, {ncomp} components; max ratio {worst[0][0]:.5f}')
    for r in worst[:12]:
        print(f'  {r[0]:.5f}  phi {r[1]:6.2f}  u {r[2]:+.3f}  ncomp {r[4]}  {r[3]}')
    h = np.histogram([r[0] for r in worst], bins=[0, 0.8, 0.85, 0.9, 0.95, 0.97, 0.98, 0.99, 1.0, 1.05, 2, 100])
    print('histogram of the worst per configuration', list(zip(h[1][:-1].round(2), h[0])))
