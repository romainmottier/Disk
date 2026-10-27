#!/usr/bin/env python3
"""Single-cell groups: a well-cut subcell alone in its group (all its faces set to
zero) only depends on the shape of its own cut.  With the normal in the sector
of the proof (solid below, slope in [-1, 0]) the fat cuts (fraction >= 1/2) are
  T1: void triangle at the top-right corner, legs a (top edge), b (right edge),
      0 <= b <= a <= 1 (b > a: mirror image),
  T2: the line crosses the left and right edges at the heights yL >= yR,
      yL + yR >= 1 (fraction >= 1/2), the top edge being void.
Both are certified in their own coordinates (second-order Taylor models, boxes
refined dyadically), the square [0, a0]^2 of T1 being the corner lemma
(corner.py).  usage: single.py out.jsonl a0 workers"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import sys, json, math, time
import numpy as np
import scipy.linalg
from multiprocessing import Pool
from flint import arb, arb_mat
from hho_local import Config, CellGeometryFan, FloatBackend as FB
from group import Element, assemble_group
from tm2 import T2, TM2Backend as TB2, tmat2, NQ, NP, mabs, up
import certify

CONSTS = None


def cell_config(B, kind, p, q):
    """cell (0, 0) = [0, 1]^2 cut as T1 (p = a, q = b) or T2 (p = yL, q = yR)"""
    cfg = Config(B, B.zero, B.one, None, [(0, 0)], t_of=lambda x, y: B.const(y) - 10)
    one, zero = B.one, B.zero
    if kind == 'T1':
        a, b = p, q
        pieces = {(0, 0, 0): (zero, one), (1, 0, 1): (zero, one - b), (0, 1, 0): (zero, one - a), (0, 0, 1): (zero, one)}
        labels = ['full', 'cross', 'cross', 'full']
        corners = [True, True, True, False]
    else:
        yL, yR = p, q
        pieces = {(0, 0, 0): (zero, one), (1, 0, 1): (zero, yR), (0, 1, 0): (zero, zero), (0, 0, 1): (zero, yL)}
        labels = ['full', 'cross', 'empty', 'cross']
        corners = [True, False, True, False]
    start = {(0, 0, 0): ((0, 0), (1, 0)), (1, 0, 1): ((1, 0), (0, 1)), (0, 1, 0): ((0, 1), (1, 0)),
             (0, 0, 1): ((0, 0), (0, 1))}
    cfg.piece = lambda e: start[e] + pieces[e]
    order = [(0, 0, 0), (1, 0, 1), (0, 1, 0), (0, 0, 1)]
    cfg.geo[(0, 0)] = CellGeometryFan(B, B.zero, B.one, B.zero, 2 * cfg.kc, portions=[pieces[e] for e in order],
                                      labels=labels, corners=corners)
    return cfg


def certify_cell(kind, pc, rp, qc, rq, consts, info=None):
    g_lo, g_up, l_lo = consts[:3]
    ok_all = lambda e: True
    ct = cell_config(TB2, kind, T2(arb(pc), (arb(rp), arb(0))), T2(arb(qc), (arb(0), arb(rq))))
    dofs, nc, Kt, Mt = assemble_group(ct, [Element((0, 0))], [(0, 0)], ok_all, {(0, 0): T2(g_up)}, internal=[])
    cf = cell_config(FB, kind, pc, qc)
    _, _, Kf, Mf = assemble_group(cf, [Element((0, 0))], [(0, 0)], ok_all, {(0, 0): float(g_up.mid())}, internal=[])
    Kf, Mf = np.array(Kf, dtype=float), np.array(Mf, dtype=float)
    S = (Kf + Kf.T) / 2
    w, V = scipy.linalg.eigh(S, Mf)
    Ca = arb_mat([[arb(x) for x in row] for row in V])
    CaT = Ca.transpose()
    KC, KA, KQ, KE = tmat2(Kt)
    MC, MA, MQ, ME = tmat2(Mt)
    cong = lambda Mx, Kx: CaT * (l_lo * Mx - Kx) * Ca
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
        worst = lo if worst is None or lo < worst else worst
    EA = l_lo * ME + KE
    sc = 1 / np.sqrt(np.diag(Mf))
    Pa = arb_mat([[arb(sc[j]) if i == j else arb(0) for j in range(nc)] for i in range(nc)])
    G = Pa * EA * Pa
    rho = max(sum(up(G[i, j]) for j in range(nc)).upper() for i in range(nc))
    Pm = np.diag(sc)
    sig = float(scipy.linalg.eigvalsh(Pm @ Mf @ Pm)[0]) * 0.9
    Msh = Pa * MC * Pa - arb_mat([[arb(sig) if i == j else arb(0) for j in range(nc)] for i in range(nc)])
    if not certify.ldl_pd(Msh):
        return False
    eps = arb(rho) / sig
    if info is not None:
        info.update(ratio=w[-1] / float(l_lo.mid()), gersh=float(worst), eps=float(eps.upper()))
    return worst > eps.upper()


def run_box(kind, p0, p1, q0, q1, a0, depth, maxdepth, log):
    # T1: skip the corner square, and the part b > a + (mirror) is harmless; T2: keep yL + yR >= 1
    # cells alone in their groups have an own fraction >= theta_M = 0.9 (the thinner ones are tied to a fat
    # neighbor; a thin cell left untied is certified by the driver of the lines)
    if kind == 'T1' and p0 * q0 / 2 > 0.1:
        return
    if kind == 'T2' and (p1 + q1) / 2 < 0.9:
        return
    if kind == 'T1':
        if p1 <= a0 and q1 <= a0:
            log.append(dict(kind=kind, box=[p0, p1, q0, q1], corner=True))
            return
        if q0 > p1:
            return          # b > a everywhere: mirror image of a certified box
        contains_corner = p0 <= 0 and q0 <= 0
    else:
        if p1 + q1 < 1 or q0 > p1:
            return          # thin (ill-cut) or yR > yL (not in the sector)
        contains_corner = False
    info = {}
    good = False
    if not contains_corner:
        try:
            good = certify_cell(kind, (p0 + p1) / 2, (p1 - p0) / 2, (q0 + q1) / 2, (q1 - q0) / 2, CONSTS, info)
        except (ArithmeticError, ZeroDivisionError, AssertionError) as ex:
            info['error'] = str(ex)[:80]
    if good:
        log.append(dict(kind=kind, box=[p0, p1, q0, q1], depth=depth, slack=info['gersh'] - info['eps'],
                        ratio=info['ratio']))
        return
    if depth >= maxdepth:
        log.append(dict(kind=kind, box=[p0, p1, q0, q1], depth=depth, fail=True, info=info))
        return
    pm, qm = (p0 + p1) / 2, (q0 + q1) / 2
    for (a, b) in ((p0, pm), (pm, p1)):
        for (c, d) in ((q0, qm), (qm, q1)):
            run_box(kind, a, b, c, d, a0, depth + 1, maxdepth, log)


def work(args):
    global CONSTS
    if CONSTS is None:
        CONSTS = certify.constants()
    log = []
    run_box(*args, 0, args[-1] if False else 18, log)
    return log


if __name__ == '__main__':
    out, a0, nw = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
    n = 16
    tasks = []
    for i in range(n):
        for j in range(n):
            tasks.append(('T1', i / n, (i + 1) / n, j / n, (j + 1) / n, a0))
            tasks.append(('T2', i / n, (i + 1) / n, j / n, (j + 1) / n, a0))
    t0 = time.time()
    with open(out, 'w') as f, Pool(nw) as pool:
        nl = nf = 0
        for log in pool.imap_unordered(work, tasks):
            for rec in log:
                f.write(json.dumps(rec) + '\n')
                nl += 1
                nf += rec.get('fail', False)
            f.flush()
    print(f'done: {nl} leaves, {nf} failures, {time.time() - t0:.0f}s')
