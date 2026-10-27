#!/usr/bin/env python3
"""Second pass on the boxes that failed at the maximal depth of run_proof.py: each is certified again with a
deeper refinement.  usage: repair.py out.jsonl extra_depth workers file1.jsonl [file2.jsonl ...]"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
import sys, json
from multiprocessing import Pool
import run_proof, certify


def chart_of(path):
    b = os.path.basename(path)
    if b.startswith('x0'):
        return ('x', 0)
    if b.startswith('x1'):
        return ('x', 1)
    return ('u', None)


def work(args):
    box, depth, extra, chart, small = args
    if run_proof.CONSTS is None:
        run_proof.CONSTS = certify.constants()
    certify.CHART = chart
    run_proof.SKIP_H = small and chart[0] == 'u'
    log = []
    run_proof.certify_box(box[0], box[1], box[2], box[3], 1e9, depth, depth + extra, log)
    return log


if __name__ == '__main__':
    out, extra, nw = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    tasks = []
    for f in sys.argv[4:]:
        for l in open(f):
            r = json.loads(l)
            if r.get('fail'):
                tasks.append((r['box'], r['depth'], extra, chart_of(f), 'small' in f))
    print(len(tasks), 'boxes to repair', flush=True)
    nf = 0
    with open(out, 'w') as fo, Pool(nw) as pool:
        for log in pool.imap_unordered(work, tasks):
            for rec in log:
                fo.write(json.dumps(rec) + '\n')
                nf += rec.get('fail', False)
    print('remaining failures', nf)
