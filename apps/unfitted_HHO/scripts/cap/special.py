#!/usr/bin/env python3
"""Boxes of (phi, u) left by run_proof.py and repair.py: lines through several collinear vertices of the grid
(rational slopes tan phi = 1/3, 1/2, 1) and nearly degenerate cuts.

Near a line through several collinear vertices, the statuses of many cells are undecided on every box, and
their product explodes, although few of the combinations are realized by a line.  Two exact facts prune them:
  * translation: for a vector v of the grid, t(X + v) = t(X) + delta_v with delta_v = s v_x + k v_y, of the
    sign of v_x tan(phi) + v_y; if delta_v <= 0 on the box, the solid part of the cell c + v contains the
    translate of that of c, so that its status is at least that of c in the order V < N < P < S, and a
    solid vertex X makes X + v solid (and conversely if delta_v >= 0);
  * the box is split at the critical slope tan(phi*) = r, each half carrying the exact bound tan(phi) <= r or
    >= r, which decides the sign of delta_v for the vectors along the critical line.
The signs of the vertices are moreover decided at the exact ends of u (t decreases with u).

usage: special.py out.jsonl extra_depth workers file1.jsonl [file2.jsonl ...]   (the failed boxes of the files)"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import sys, json, math, time, itertools
from fractions import Fraction as Fr
from multiprocessing import Pool
from flint import arb
import boxcomb, certify, run_proof
from tm2 import T2, TM2Backend as TB2
from hho_local import InfeasibleSigns

RANK = {'V': 0, 'N': 1, 'P': 2, 'S': 3}
SLOPES = (Fr(1, 3), Fr(1, 2), Fr(1, 1))
SMALL = math.radians(5) + 1e-12


def tan_end(phi, tau):
    """exact tangent of an end of the box (Fraction) or enclosure (arb)"""
    return tau if tau is not None else arb(phi).tan()


def certainly_le0(x):
    return x <= 0 if isinstance(x, Fr) else x.upper() <= 0


def certainly_ge0(x):
    return x >= 0 if isinstance(x, Fr) else x.lower() >= 0


class Signs:
    """sign of delta_v = s v_x + k v_y on the box (k > 0): -1 if <= 0, +1 if >= 0, 0 if undecided"""
    def __init__(self, phi0, phi1, tau):
        self.T = (tan_end(phi0, tau[0]), tan_end(phi1, tau[1]))
        self.memo = {}

    def __call__(self, a, b):
        if (a, b) not in self.memo:
            vals = [a * T + b if isinstance(T, Fr) else arb(a) * T + b for T in self.T]
            if all(certainly_le0(x) for x in vals):
                r = -1
            elif all(certainly_ge0(x) for x in vals):
                r = 1
            else:
                r = 0
            self.memo[(a, b)] = r
        return self.memo[(a, b)]


class PrunedWindow(boxcomb.BoxWindow):
    def __init__(self, phi0, phi1, u0, u1, tau=(None, None)):
        super().__init__(phi0, phi1, u0, u1)
        self.sgn = Signs(phi0, phi1, tau)
        # central symmetry: the cells are squares, so that |{t < 0} in c'| = 1 - |{t <= t(m_c) + t(m_c')} in c|,
        # m the centers; hence f(c) + f(c') >= 1 if t(m_c) + t(m_c') <= 0 (not both void or ill-cut), and
        # f(c) + f(c') <= 1 if it is >= 0 (an uncut cell makes the other void); t decreases with u
        phi = boxcomb.hull(phi0, phi1)
        s, k = phi.sin(), phi.cos()
        w0, w1 = (1 + arb(u0)) / 2, (1 + arb(u1)) / 2
        # t(m_c) + t(m_c') = s (a - 2 w) + k (b - 2 w), a and b integers (exact cancellations)
        tsum = lambda c, c2, w: s * (arb(c[0] + c2[0] + 1) - 2 * w) + k * (arb(c[1] + c2[1] + 1) - 2 * w)
        inner = [c for c in self.cells if self.inside(c)]
        self.csum = {}
        for i, c in enumerate(inner):
            for c2 in inner[i + 1:]:
                hi = tsum(c, c2, w0).upper()
                lo = tsum(c, c2, w1).lower()
                if hi <= 0:
                    self.csum[(c, c2)] = self.csum[(c2, c)] = -1
                elif lo >= 0:
                    self.csum[(c, c2)] = self.csum[(c2, c)] = 1

    def compatible(self, c, r, c2, r2):
        d = self.sgn(c2[0] - c[0], c2[1] - c[1])
        if (d < 0 and r2 < r) or (d > 0 and r2 > r):
            return False
        e = self.csum.get((c, c2), 0)
        if e < 0 and r <= 1 and r2 <= 1:
            return False
        if e > 0 and ((r == 3 and r2 > 0) or (r2 == 3 and r > 0)):
            return False
        return True

    def assignments(self, limit=400000):
        amb = self.ambiguous()
        base = {cl: next(iter(self.poss[cl])) for cl in self.cells if len(self.poss[cl]) == 1}
        sgn = self.sgn
        known = [(c, RANK[v]) for c, v in base.items()]
        # cells undecided outside the inner window: arbitrary, as in BoxWindow.assignments
        rest = {cl: next(iter(self.poss[cl])) for cl in self.cells if cl not in base and cl not in amb}
        # the base cells first restrict the possible statuses
        poss = {}
        for c in amb:
            ok = []
            for v in sorted(self.poss[c]):
                r = RANK[v]
                good = True
                for c2, r2 in known:
                    if not self.compatible(c, r, c2, r2):
                        good = False
                        break
                if good:
                    ok.append(v)
            poss[c] = ok
        order = sorted(amb, key=lambda c: (len(poss[c]), c))
        out = []
        st = {}

        def rec(i):
            if len(out) > limit:
                return
            if i == len(order):
                a = dict(base)
                a.update(rest)
                a.update(st)
                out.append(a)
                return
            c = order[i]
            for v in poss[c]:
                r = RANK[v]
                good = True
                for c2, v2 in st.items():
                    if not self.compatible(c, r, c2, RANK[v2]):
                        good = False
                        break
                if good:
                    st[c] = v
                    rec(i + 1)
                    del st[c]

        rec(0)
        return out if len(out) <= limit else None


def decided_vertex(phi0, phi1, u0, u1, x, y):
    """sign of the vertex (True: solid) from the exact ends of u, or None"""
    phi = boxcomb.hull(phi0, phi1)
    s, k = phi.sin(), phi.cos()
    w0, w1 = (1 + arb(u0)) / 2, (1 + arb(u1)) / 2
    if (s * (arb(x) - w1) + k * (arb(y) - w1)).lower() >= 0:
        return False
    if (s * (arb(x) - w0) + k * (arb(y) - w0)).upper() < 0:
        return True
    return None


def certify_branches(comp, phi0, phi1, u0, u1, sgn, consts, info, skip_hcross=False, maxv=12):
    """certify.certify_group_branches with the signs decided at the ends of u and the sign combinations
    pruned by translation"""
    phi_c, rphi, u_c, ru = (phi0 + phi1) / 2, (phi1 - phi0) / 2, (u0 + u1) / 2, (u1 - u0) / 2
    elems, group = certify.elements_of(comp)
    cells = sorted(set(group))
    amb0 = certify.ambiguous_vertices(phi_c, rphi, u_c, ru, cells)
    fixed, amb = {}, []
    for v in amb0:
        d = decided_vertex(phi0, phi1, u0, u1, *v)
        if d is None:
            amb.append(v)
        else:
            fixed[v] = d
    if len(amb) > maxv:
        info['error'] = f'{len(amb)} ambiguous vertices'
        return False
    if skip_hcross:
        phi = T2(arb(phi_c), (arb(rphi), arb(0)))
        u = T2(arb(u_c), (arb(0), arb(ru)))
        t_of = certify.t_builder(phi, u, arb)[2]
    worst = None
    nb = 0
    for signs in itertools.product((True, False), repeat=len(amb)):
        vs = dict(fixed)
        vs.update(zip(amb, signs))
        bad = False
        for (X, sX), (Y, sY) in itertools.combinations(vs.items(), 2):
            d = sgn(Y[0] - X[0], Y[1] - X[1])
            # d <= 0: t(Y) <= t(X); d >= 0: t(Y) >= t(X)  (solid iff t < 0)
            if (d < 0 and sX and not sY) or (d > 0 and sY and not sX):
                bad = True
                break
        if bad:
            continue
        if skip_hcross and certify.crosses_horizontal(cells, vs, t_of):
            continue
        sub = {}
        try:
            ok = certify.certify_group_tm2(comp, phi_c, rphi, u_c, ru, consts, cells=cells, info=sub, vsign=vs)
        except InfeasibleSigns:
            continue
        nb += 1
        if not ok:
            info.update(sub)
            info['signs'] = str({k: v for k, v in vs.items() if k in amb})
            return False
        sl = sub['gersh'] - sub['eps']
        worst = sl if worst is None else min(worst, sl)
        info.setdefault('ratio', sub['ratio'])
    info['gersh'] = worst if worst is not None else 0.0
    info['eps'] = 0.0
    info['branches'] = nb
    return True


def certify_box(phi0, phi1, tau, u0, u1, depth, maxdepth, log):
    t = time.time()
    skip_h = phi1 <= SMALL
    bw = PrunedWindow(phi0, phi1, u0, u1, tau)
    try:
        comps = boxcomb.components(bw)
    except RuntimeError:
        comps = None
    ok = comps is not None
    worst, ncorner, failed = None, 0, None
    if ok:
        for comp in sorted(comps):
            if comp == ((0, 0), (), ()) and bw.F[(0, 0)][0] >= boxcomb.THETA_M:
                ncorner += 1          # a fat cell alone: single.py and the corner lemma
                continue
            info = {}
            try:
                good = certify_branches(comp, phi0, phi1, u0, u1, bw.sgn, run_proof.CONSTS, info, skip_h)
            except (ArithmeticError, ZeroDivisionError, AssertionError, RuntimeError) as ex:
                good = False
                info['error'] = str(ex)[:80]
            if good:
                sl = info['gersh'] - info['eps']
                worst = sl if worst is None else min(worst, sl)
            else:
                ok = False
                failed = (comp, info)
                break
    tau_s = [str(x) if x is not None else None for x in tau]
    if ok:
        log.append(dict(box=[phi0, phi1, u0, u1], tau=tau_s, depth=depth, ncomp=len(comps), corner=ncorner,
                        slack=worst, t=round(time.time() - t, 2)))
        return
    if depth >= maxdepth:
        log.append(dict(box=[phi0, phi1, u0, u1], tau=tau_s, depth=depth, fail=True,
                        reason='ambiguous' if comps is None else str(failed[0]),
                        info={k: v for k, v in (failed[1] if failed else {}).items()}))
        return
    pm, um = (phi0 + phi1) / 2, (u0 + u1) / 2
    for (p0, p1, ta) in ((phi0, pm, (tau[0], None)), (pm, phi1, (None, tau[1]))):
        for (v0, v1) in ((u0, um), (um, u1)):
            certify_box(p0, p1, ta, v0, v1, depth + 1, maxdepth, log)


def split_critical(phi0, phi1):
    """[(phi0, phi1, (tau0, tau1))]: the box split at the critical slopes it contains, the ends at a critical
    slope carrying its exact tangent (and rounded outwards); phi = pi/4 is the end of the domain, and phi = 0
    (tan = 0, exact) its other end"""
    if phi0 == 0.0:
        return [(phi0, phi1, (Fr(0), None))]
    for r in SLOPES:
        pr = math.atan(float(r))
        if phi0 - 1e-12 <= pr <= phi1 + 1e-12:
            lo, hi = pr, pr
            for _ in range(3):
                lo, hi = math.nextafter(lo, -1.0), math.nextafter(hi, 2.0)
            parts = []
            if lo > phi0:
                parts.append((phi0, hi, (None, r)))
            if r != 1 and hi < phi1:
                parts.append((lo, phi1, (r, None)))
            if r == 1 and not parts:
                parts.append((phi0, hi, (None, r)))
            return parts
    return [(phi0, phi1, (None, None))]


def work(args):
    box, depth, extra = args
    if run_proof.CONSTS is None:
        run_proof.CONSTS = certify.constants()
    certify.CHART = ('u', None)
    log = []
    for (p0, p1, tau) in split_critical(box[0], box[1]):
        certify_box(p0, p1, tau, box[2], box[3], depth, depth + extra, log)
    return log


if __name__ == '__main__':
    out, extra, nw = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    tasks = []
    for f in sys.argv[4:]:
        if os.path.basename(f).startswith('x'):
            continue                      # charts ('x', j0): none failed
        for l in open(f):
            r = json.loads(l)
            if r.get('fail'):
                tasks.append((r['box'], r['depth'], extra))
    print(len(tasks), 'boxes', flush=True)
    nf = n = 0
    t0 = time.time()
    with open(out, 'w') as fo, Pool(nw) as pool:
        for log in pool.imap_unordered(work, tasks):
            for rec in log:
                fo.write(json.dumps(rec) + '\n')
                nf += rec.get('fail', False)
                n += 1
            fo.flush()
    print(f'done: {n} leaves, {nf} failures, {time.time() - t0:.0f}s')
