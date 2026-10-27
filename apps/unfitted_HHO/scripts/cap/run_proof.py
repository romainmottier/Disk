#!/usr/bin/env python3
"""Driver of the computer-assisted proof over boxes of (phi, u).

usage: run_proof.py out.jsonl phi0_deg phi1_deg nphi nu workers [a0] [maxdepth]

Every box of the initial grid is certified recursively: the components of the
box (boxcomb.components) are certified by certify_group_tm2 with the half-widths
of the box; a failure splits the box in four, down to maxdepth.  The single-cell
component of the root whose void corner legs are all <= a0 on the box is left to
the corner lemma (logged as 'corner').  One json line per leaf box."""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import sys, json, math, time
from multiprocessing import Pool
import certify
import boxcomb
from flint import arb

CONSTS = None
SKIP_H = False


def corner_legs(phi0, phi1, u0, u1):
    """upper bounds of the legs a = (1-u)(s+k)/(2s) (top edge), b = (1-u)(s+k)/(2k) (right edge) of the
    void corner of the root"""
    s0, s1 = math.sin(phi0), math.sin(phi1)
    k1 = math.cos(phi0)
    sk = math.sin(phi1) + math.cos(phi0)
    a = (1 - u0) * sk / (2 * s0) if s0 > 0 else math.inf
    b = (1 - u0) * sk / (2 * math.cos(phi1))
    return a * (1 + 1e-9), b * (1 + 1e-9)


def certify_box(phi0, phi1, u0, u1, a0, depth, maxdepth, log):
    phic, rphi = (phi0 + phi1) / 2, (phi1 - phi0) / 2
    uc, ru = (u0 + u1) / 2, (u1 - u0) / 2
    t = time.time()
    bw = boxcomb.BoxWindow(phi0, phi1, u0, u1, chart=certify.CHART)
    try:
        comps = boxcomb.components(bw)
    except RuntimeError as ex:
        comps = None
    ok = comps is not None
    worst = None
    ncorner = 0
    failed = None
    if ok:
        a, b = corner_legs(phi0, phi1, u0, u1)
        for comp in sorted(comps):
            if comp == ((0, 0), (), ()) and (a <= a0 and b <= a0 or a0 >= 1e9 or certify.CHART[0] == 'x') \
                    and bw.F[(0, 0)][0] >= boxcomb.THETA_M:
                # a fat cell (own fraction >= theta_M) alone: certified in the coordinates of its cut (single.py)
                ncorner += 1
                continue
            info = {}
            try:
                good = certify.certify_group_branches(comp, phic, rphi, uc, ru, CONSTS, info=info,
                                                      skip_hcross=SKIP_H)
            except (ArithmeticError, ZeroDivisionError, AssertionError, RuntimeError) as ex:
                good = False
                info['error'] = str(ex)[:80]
            if good:
                slack = info['gersh'] - info['eps']
                worst = slack if worst is None else min(worst, slack)
            else:
                ok = False
                failed = (comp, info)
                break
    if ok:
        log.append(dict(box=[phi0, phi1, u0, u1], depth=depth, ncomp=len(comps), corner=ncorner,
                        slack=worst, t=round(time.time() - t, 2)))
        return
    if depth >= maxdepth:
        log.append(dict(box=[phi0, phi1, u0, u1], depth=depth, fail=True,
                        reason='ambiguous' if comps is None else str(failed[0]),
                        info={k: v for k, v in (failed[1] if failed else {}).items()}))
        return
    pm, um = (phi0 + phi1) / 2, (u0 + u1) / 2
    for (p0, p1) in ((phi0, pm), (pm, phi1)):
        for (v0, v1) in ((u0, um), (um, u1)):
            certify_box(p0, p1, v0, v1, a0, depth + 1, maxdepth, log)


def work(args):
    global CONSTS, SKIP_H
    if CONSTS is None:
        CONSTS = certify.constants()
    phi0, phi1, u0, u1, a0, maxdepth, chart = args
    certify.CHART = chart
    SKIP_H = chart[0] == 'u' and phi1 <= math.radians(5) + 1e-12
    log = []
    certify_box(phi0, phi1, u0, u1, a0, 0, maxdepth, log)
    return log


if __name__ == '__main__':
    out = sys.argv[1]
    ph0, ph1 = math.radians(float(sys.argv[2])), math.radians(float(sys.argv[3]))
    nphi, nu, nw = int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
    a0 = float(sys.argv[7]) if len(sys.argv) > 7 else 0.02
    maxdepth = int(sys.argv[8]) if len(sys.argv) > 8 else 5
    chart = ('u', None) if len(sys.argv) <= 9 or sys.argv[9] == 'u' else ('x', int(sys.argv[9][1:]))
    q0, q1 = (-1.0, 1.0) if chart[0] == 'u' else (-5.0, 6.0)
    tasks = []
    for i in range(nphi):
        for j in range(nu):
            tasks.append((ph0 + (ph1 - ph0) * i / nphi, ph0 + (ph1 - ph0) * (i + 1) / nphi,
                          q0 + (q1 - q0) * j / nu, q0 + (q1 - q0) * (j + 1) / nu, a0, maxdepth, chart))
    t0 = time.time()
    nleaf = nfail = 0
    with open(out, 'w') as f, Pool(nw) as pool:
        for k, log in enumerate(pool.imap_unordered(work, tasks, chunksize=1)):
            for rec in log:
                f.write(json.dumps(rec) + '\n')
                nleaf += 1
                nfail += rec.get('fail', False)
            f.flush()
            if (k + 1) % max(1, len(tasks) // 20) == 0:
                print(f'{k + 1}/{len(tasks)} boxes, {nleaf} leaves, {nfail} failures, {time.time() - t0:.0f}s', flush=True)
    print(f'done: {nleaf} leaves, {nfail} failures, {time.time() - t0:.0f}s')
