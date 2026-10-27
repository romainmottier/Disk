#!/usr/bin/env python3
"""Blow-up of the corner (phi, u) = (0, -1) of the chart u: the lines y = h - r h x (tan(phi) = r h) with
h in (0, h1] and r in [0, 1/6], i.e. crossing the grid line y = 0 at x* = 1/r >= 6; the lines crossing it at
x* <= 6 are those of the chart ('x', 0).  usage: corner_h.py out.jsonl n_r n_h h1 workers maxdepth"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import sys, json, math, time
from multiprocessing import Pool
import run_proof

if __name__ == '__main__':
    out, nr, nh, h1, nw, md = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
    r1 = math.nextafter(1 / 6, 1)
    tasks = [(r1 * i / nr, r1 * (i + 1) / nr, h1 * j / nh, h1 * (j + 1) / nh, 1e9, md, ('h', 0))
             for i in range(nr) for j in range(nh)]
    t0 = time.time()
    n = nf = 0
    with open(out, 'w') as f, Pool(nw) as pool:
        for log in pool.imap_unordered(run_proof.work, tasks):
            for rec in log:
                f.write(json.dumps(rec) + '\n')
                n += 1
                nf += rec.get('fail', False)
    print(f'done: {n} leaves, {nf} failures, {time.time() - t0:.0f}s')
