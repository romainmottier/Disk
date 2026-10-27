"""The groups that the rules of the method can produce around the root cell (0, 0)
for all the lines of a box of (phi, u): a superset, the statuses of the cells,
the pairing (make_polynomial_extension: largest subcell, steps 3-4 through the
void side) and the mass ties being decided in ball arithmetic, every undecided
comparison (ties, order of the cells) giving all its outcomes.

Statuses: S uncut solid, V void, N solid ill-cut (fraction < 1/2), P solid
well-cut (fraction >= 1/2).  Relaxations (upper bounds of lambda_G): the mass
ties of the elements whose own fraction is >= theta_M are dropped, and those
whose target is not found among the face and vertex neighbors (farther rings)
are dropped too."""
import itertools
from flint import arb
from arb_backend import ArbBackend as AB, hull
from hho_local import Config

THETA, THETA_M = 0.5, 0.9
TOL = 1e-12
W = 5


class BoxWindow:
    def __init__(self, phi0, phi1, u0, u1, chart=('u', None)):
        phi = hull(phi0, phi1)
        u = hull(u0, u1)
        s, k = phi.sin(), phi.cos()
        if s.lower() < 0:
            s = hull(0, s.upper())
        self.cells = [(i, j) for i in range(-W, W + 1) for j in range(-W, W + 1)]
        self.chart = chart
        if chart[0] == 'u':
            w = (1 + u) / 2
            t_of = lambda x, y: s * (arb(x) - w) + k * (arb(y) - w)
        elif chart[0] == 'h':
            # (phi, u) = (r, h): the line y - j0 = h - r h x (certify.t_builder)
            j0 = chart[1]
            tau = hull(0, (arb(phi1) * arb(u1)).upper()) if phi0 * u0 <= 0 else hull(arb(phi0) * arb(u0), arb(phi1) * arb(u1))
            t_of = lambda x, y: tau * arb(x) + (arb(y) - j0) - u
        else:
            j0 = chart[1]
            t_of = lambda x, y: s * (arb(x) - u) + k * (arb(y) - j0)
        self.u0, self.u1 = u0, u1
        self.t_of = t_of
        self.Fx = self.Lx = None
        if chart[0] in 'xh':
            self._chart_x(phi0, phi1, u0, u1)
        else:
            self.cfg = Config(AB, s, k, None, self.cells, t_of=t_of, fan=True)
        self.F = {}
        self.poss = {}
        if chart[0] == 'u':
            # t decreases with u (coefficient -(s + k) / 2): its extremes over the box are at the ends of u, which
            # are exact (a ball of u around u = 1 would make the corner (1, 1) of the root spuriously solid)
            w0, w1 = (1 + arb(u0)) / 2, (1 + arb(u1)) / 2
            t_min = lambda x, y: s * (arb(x) - w1) + k * (arb(y) - w1)
            t_max = lambda x, y: s * (arb(x) - w0) + k * (arb(y) - w0)
        else:
            t_min = t_max = t_of
        for cl in self.cells:
            i, j = cl
            # possible signs of the corners (True: solid); chart ('x', j0), phi > 0: the vertices of the grid
            # line y = j0 are solid iff x < x*
            sg = []
            for a in (0, 1):
                for b in (0, 1):
                    x, y = i + a, j + b
                    if chart[0] == 'x' and y == chart[1]:
                        sg.append({True} if x < u0 else ({False} if x > u1 else {True, False}))
                    elif chart[0] == 'h' and y == chart[1]:
                        sg.append({True} if x * phi1 < 1 else ({False} if x * phi0 > 1 else {True, False}))
                    else:
                        sg.append(({True} if t_min(x, y).lower() < 0 else set())
                                  | ({False} if t_max(x, y).upper() >= 0 else set()))
            can_S = all(True in g for g in sg)
            can_V = all(False in g for g in sg)
            can_cut = any(True in g for g in sg) and any(False in g for g in sg)
            if self.Fx is not None:
                lo, hi = self.Fx[cl]
            else:
                f = self.cfg.geo[cl].mom[(0, 0)]
                lo, hi = max(0.0, float(f.lower())), min(1.0, float(f.upper()))
            self.F[cl] = (lo, hi)
            ps = set()
            if can_S:
                ps.add('S')
            if can_V:
                ps.add('V')
            if can_cut:
                if lo < THETA and hi > 0:
                    ps.add('N')
                if hi >= THETA and lo < 1:
                    ps.add('P')
            if not ps:
                ps = {'S'} if lo >= 1 else {'V'}
            self.poss[cl] = ps
        self.L = {}

    def _chart_x(self, phi0, phi1, u0, u1):
        """chart ('x', j0): fractions and pieces enclosed by Taylor models, for every sign of the vertices of
        the grid line y = j0 that the box leaves undecided (no division by sin phi)"""
        import certify
        from tm2 import T2
        from hho_local import InfeasibleSigns
        certify.CHART = self.chart
        j0 = self.chart[1]
        pc, rp, uc, ru = (phi0 + phi1) / 2, (phi1 - phi0) / 2, (u0 + u1) / 2, (u1 - u0) / 2
        if self.chart[0] == 'x':
            amb = [(x, j0) for x in range(-W, W + 2) if u0 <= x <= u1]
        else:
            amb = [(x, j0) for x in range(-W, W + 2) if x * phi0 <= 1 <= x * phi1]
        F, L = {}, {}
        edges = set()
        for (i, j) in self.cells:
            for e in [(i, j, 0), (i + 1, j, 1), (i, j + 1, 0), (i, j, 1)]:
                edges.add(e)
        def upd(D, key, r):
            lo, hi = float(r.lower()), float(r.upper())
            if key in D:
                D[key] = (min(D[key][0], lo), max(D[key][1], hi))
            else:
                D[key] = (lo, hi)
        for signs in itertools.product((True, False), repeat=len(amb)):
            vs = dict(zip(amb, signs))
            try:
                ct = certify.config_tm2(pc, rp, uc, ru, self.cells, vsign=vs)
                for cl in self.cells:
                    upd(F, cl, T2.lift(ct.geo[cl].mom[(0, 0)]).range())
                for e in edges:
                    p = ct.piece(e)
                    upd(L, e, T2.lift(p[3] - p[2]).range())
            except InfeasibleSigns:
                continue
        self.Fx = {cl: (max(0.0, lo), min(1.0, hi)) for cl, (lo, hi) in F.items()}
        self.Lx = {e: (max(0.0, lo), hi) for e, (lo, hi) in L.items()}

    def piece_range(self, edge):
        if self.Lx is not None:
            return self.Lx.get(edge, (0.0, 0.0))
        if edge not in self.L:
            p = self.cfg.piece(edge)
            l = arb(p[3] - p[2])
            self.L[edge] = (max(0.0, float(l.lower())), float(l.upper()))
        return self.L[edge]

    def inside(self, cl, d=W - 1):
        return abs(cl[0]) <= d and abs(cl[1]) <= d

    def ambiguous(self, d=W - 1):
        return [cl for cl in self.cells if self.inside(cl, d) and len(self.poss[cl]) > 1]

    def assignments(self, limit=256):
        amb = self.ambiguous()
        base = {cl: next(iter(self.poss[cl])) for cl in self.cells if len(self.poss[cl]) == 1}
        n = 1
        for cl in amb:
            n *= len(self.poss[cl])
        if n > limit:
            return None
        out = []
        for combo in itertools.product(*[sorted(self.poss[cl]) for cl in amb]):
            st = dict(base)
            st.update(zip(amb, combo))
            for cl in self.cells:
                st.setdefault(cl, next(iter(self.poss[cl])))
            out.append(st)
        return out


def nbrs4(cl):
    i, j = cl
    return [(i + 1, j), (i - 1, j), (i, j + 1), (i, j - 1)]


def nbrsd(cl):
    i, j = cl
    return [(i + 1, j + 1), (i - 1, j + 1), (i + 1, j - 1), (i - 1, j - 1)]


def possible_min(items):
    """items: (x, lo, hi); the x that may be (one of) the smallest"""
    if not items:
        return []
    m = min(hi for _, _, hi in items)
    return [x for x, lo, hi in items if lo <= m + TOL]


def possible_max(items, certain):
    """items: (x, lo, hi); certain: those surely present"""
    if not items:
        return []
    ref = max((lo for x, lo, hi in items if x in certain), default=None)
    if ref is None:
        return [x for x, _, _ in items]
    return [x for x, lo, hi in items if hi >= ref - TOL]


class Rules:
    def __init__(self, bw, st):
        self.bw, self.st = bw, st
        self.F = bw.F

    def best1(self, r):
        st, F, bw = self.st, self.F, self.bw
        items = []
        for p in nbrs4(r):
            if not bw.inside(p, W):
                continue
            if st[p] == 'S':
                items.append((p, 0.0, 0.0))
            elif st[p] == 'P':
                items.append((p, 1 - F[p][1], 1 - F[p][0]))
        if items:
            return possible_min(items)
        items = [(p, 0.0, 0.0) for p in nbrsd(r) if bw.inside(p, W) and st[p] == 'S']
        if items:
            return possible_min(items)
        return possible_min([(p, 1 - F[p][1], 1 - F[p][0]) for p in nbrsd(r) if bw.inside(p, W) and st[p] == 'P'])

    def void_choice(self, X):
        """possible choices of find_good_neighbor(X, void side)"""
        st, F, bw = self.st, self.F, self.bw
        items = []
        for p in nbrs4(X):
            if not bw.inside(p, W):
                continue
            if st[p] == 'V':
                items.append((p, 0.0, 0.0))
            elif st[p] == 'N':
                items.append((p, F[p][0], F[p][1]))
        return possible_min(items)

    def pairing(self):
        st, bw = self.st, self.bw
        ill = [cl for cl in bw.cells if st[cl] == 'N' and bw.inside(cl)]
        b1 = {r: self.best1(r) for r in ill}
        maybe_t = set(x for b in b1.values() for x in b)
        forced = {b[0] for b in b1.values() if len(b) == 1}
        xs_pos, xs_cert = {}, {}
        for X in bw.cells:
            if st[X] != 'P' or X in forced or not bw.inside(X):
                continue
            ch = self.void_choice(X)
            for r in ch:
                if st[r] == 'N':
                    xs_pos.setdefault(r, set()).add(X)
                    if len(ch) == 1 and X not in maybe_t:
                        xs_cert.setdefault(r, set()).add(X)
        out = {}
        for r in ill:
            P = set()
            if not b1[r]:
                raise RuntimeError(f'ill-cut cell {r} without candidate partner')
            for c1 in b1[r]:
                if r not in xs_pos:
                    P.add(c1)
                    continue
                if r not in xs_cert:
                    P.add(c1)
                shared = sum(1 for r2 in ill if c1 in b1[r2]) > 1
                if st[c1] == 'S' or shared:
                    P |= xs_pos[r]
                if st[c1] == 'P':
                    P.add(c1)
            out[r] = P
        return out

    def piece_nbrs(self, cl, certain=False):
        out = []
        for (edge, nrm) in Config.cell_edges(cl):
            lo, hi = self.bw.piece_range(edge)
            if (certain and lo <= 0) or hi <= 0:
                continue
            i, j, o = edge
            if o == 0:
                nb = (i, j - 1) if (i, j) == cl else (i, j)
            else:
                nb = (i - 1, j) if (i, j) == cl else (i, j)
            if self.bw.inside(nb, W) and self.st[nb] != 'V':
                out.append(nb)
        return out

    def fat_ok(self, p):
        return self.st[p] in 'SP' and self.F[p][1] >= THETA_M

    def fat_sure(self, p):
        return self.st[p] in 'SP' and self.F[p][0] >= THETA_M

    def tie_targets(self, e, D):
        """(possible targets, untied possible)"""
        ring, ring_c = set(), set()
        for x in [e] + list(D):
            ring.update(self.piece_nbrs(x))
            ring_c.update(self.piece_nbrs(x, certain=True))
        ring.discard(e)
        ring_c.discard(e)
        ok = [p for p in ring if self.fat_ok(p)]
        sure = {p for p in ring_c if self.fat_sure(p)}
        if ok:
            cand = possible_max([(p, self.F[p][0], self.F[p][1]) for p in ok], sure)
            if sure:
                return cand, False
        else:
            cand = []
        # through a vertex (if no face candidate surely exists)
        cl_cells = [e] + list(D)
        near, near_c = set(), set()
        for n in ring:
            for p in self.piece_nbrs(n):
                if p != e and self.fat_ok(p) and any(max(abs(p[0] - x[0]), abs(p[1] - x[1])) <= 1 for x in cl_cells):
                    near.add(p)
                    if n in ring_c and self.fat_sure(p):
                        near_c.add(p)
        if near and not ok:
            cand = possible_max([(p, self.F[p][0], self.F[p][1]) for p in near], near_c)
        elif near:
            cand = list(set(cand) | near)
        untied = not (sure or near_c)
        return cand, untied


def subsets(xs):
    for r in range(len(xs) + 1):
        for c in itertools.combinations(xs, r):
            yield list(c)


def components(bw, root=(0, 0), max_comps=2000):
    """set of (hub, deps, ((thin, deps), ...)) containing the root, over all the status assignments;
    None if the box is too ambiguous"""
    assigns = bw.assignments()
    if assigns is None:
        return None
    out = set()
    for st in assigns:
        if st[root] == 'V' or st[root] == 'S':
            continue        # the root is a cut cell (uncut roots: other boxes or the regular cell)
        R = Rules(bw, st)
        dep_cands = {}
        for r, P in R.pairing().items():
            for p in P:
                dep_cands.setdefault(p, []).append(r)
        pres = [cl for cl in bw.cells if bw.inside(cl) and st[cl] != 'V']
        near = [cl for cl in pres if max(abs(cl[0]), abs(cl[1])) <= 4]
        for q in near:
            if st[q] == 'N':
                continue
            Dq_all = sorted(dep_cands.get(q, []))
            if R.fat_ok(q):
                thin = [t for t in pres if st[t] == 'P' and bw.F[t][0] < THETA_M and t != q
                        and max(abs(t[0] - q[0]), abs(t[1] - q[1])) <= 2]
                for Dq in subsets(Dq_all):
                    opts = []
                    for t in thin:
                        o = [None]
                        for Dt in subsets([d for d in sorted(dep_cands.get(t, [])) if d not in Dq]):
                            cand, _ = R.tie_targets(t, Dt)
                            if q in cand:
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
                        if okc and root in comp:
                            out.add((q, tuple(sorted(Dq)), tuple(sorted((t, tuple(sorted(Dt))) for t, Dt in ties))))
                        if len(out) > max_comps:
                            return None
            if st[q] == 'P' and bw.F[q][0] < THETA_M:
                for Dq in subsets(Dq_all):
                    _, untied = R.tie_targets(q, Dq)
                    if untied and root in [q] + Dq:
                        out.add((q, tuple(sorted(Dq)), ()))
    return out
