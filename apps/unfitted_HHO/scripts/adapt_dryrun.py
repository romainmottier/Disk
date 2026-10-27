#!/usr/bin/env python3
"""Second-order jobs of run_paper1.py with the adapted weights (--cfl-adapt 1):
the adaptation only changes the weights of the patches whose local eigenvalue
exceeds that of the uncut cells, so that a job in which no patch is adapted
gives the same results as without adaptation, bit for bit. For the jobs that
completed without adaptation, this script runs the setup and one time step
with the adaptation (dry run) and, if no patch is adapted at any level,
records the new arguments in args.txt (the scheduler then keeps the results);
the other jobs are left to be rerun by run_paper1.py.

usage: adapt_dryrun.py BINARY OUTDIR [--groups g1,g2] [--jobs n] [--mem GB] [--assume-quad]
--assume-quad: the quadrangle jobs of the circle (conv2d, total, cut) are recorded without dry run (no patch
is adapted on these meshes: sweeps of the group cfl, variant adapt)."""
import argparse
import os
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import run_paper1 as R   # noqa: E402

ADAPT = ' --cfl-adapt 1'


def old_args(args):
    return args.replace(ADAPT, '')


def completed(outdir, group, name, args):
    d = os.path.join(outdir, group, name)
    donep = os.path.join(outdir, group, 'done.txt')
    if not os.path.exists(donep) or not os.path.exists(os.path.join(d, 'args.txt')):
        return False
    ok = any(l.split()[:3] == [name, 'exit', '0'] for l in open(donep, errors='replace'))
    return ok and open(os.path.join(d, 'args.txt')).read().strip() == old_args(args).strip()


def dry(binary, args, workdir, threads):
    a = re.sub(r'--tf \S+', '', args) + ' --steps 1 --tf 1e-6'
    a = re.sub(r'--snapshots \S+', '', a)
    env = dict(os.environ, OMP_NUM_THREADS=str(threads), MKL_NUM_THREADS=str(threads), LC_ALL='C')
    p = subprocess.run([binary] + a.split(), cwd=workdir, env=env, capture_output=True, text=True)
    lines = [l for l in p.stdout.splitlines() if 'CFL adaptation' in l]
    if p.returncode != 0 or not lines:
        return None, p.stdout[-500:]
    # a patch too large to be adapted keeps its weights: the results do not change either
    untouched = all(re.search(r' 0 by the mass .* 0 by the stabilization .* 0 infeasible', l) for l in lines)
    return untouched, '\n'.join(lines)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('binary')
    ap.add_argument('outdir')
    ap.add_argument('--groups', default='conv2d,total,cut,contrast,lamb,bilayer,app,conv3d')
    ap.add_argument('--jobs', type=int, default=6)
    ap.add_argument('--threads', type=int, default=2)
    ap.add_argument('--assume-quad', action='store_true')
    ap.add_argument('--only-2d', action='store_true')
    o = ap.parse_args()
    outdir = os.path.abspath(o.outdir)
    groups = o.groups.split(',')
    todo = []
    for (g, name, args, mem, thr) in R.jobs(outdir):
        if g not in groups or ADAPT not in args or not completed(outdir, g, name, args):
            continue
        if o.only_2d and ('-M 3' in args or '-M 4' in args):
            continue
        todo.append((g, name, args))
    print(f'{len(todo)} completed jobs to check', flush=True)
    log = open(os.path.join(outdir, 'adapt_dryrun.log'), 'a')

    def record(g, name, args, note):
        open(os.path.join(outdir, g, name, 'args.txt'), 'w').write(args + '\n')
        log.write(f'{g} {name} unchanged ({note})\n')
        log.flush()

    def work(item):
        g, name, args = item
        quad_circle = ('-M 0 -i 0' in args) and g in ('conv2d', 'total', 'cut')
        if o.assume_quad and quad_circle:
            record(g, name, args, 'quadrangles, circle')
            return g, name, True
        with tempfile.TemporaryDirectory(dir=outdir) as wd:
            untouched, info = dry(o.binary, args, wd, o.threads)
        if untouched:
            record(g, name, args, 'dry run')
        else:
            log.write(f'{g} {name} {"ADAPTED" if untouched is False else "FAILED"}: {info}\n')
            log.flush()
        return g, name, untouched

    with ThreadPoolExecutor(o.jobs) as ex:
        for g, name, u in ex.map(work, todo):
            print(f'{g} {name}: {"unchanged" if u else ("adapted: rerun" if u is False else "dry run failed")}',
                  flush=True)


if __name__ == '__main__':
    main()
