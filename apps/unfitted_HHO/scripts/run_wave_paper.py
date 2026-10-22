#!/usr/bin/env python3
"""Campaigns of the preprint on unfitted HHO methods for elasto-acoustic waves
(unfitted_wave): convergence in 2D and 3D, CFL study, energy, application.

usage: run_wave_paper.py BINARY OUTDIR [--groups ...] [--jobs 20] [--mem 48]
                         [--threads 22] [--list]

Launch it outside the editor's process tree (it must survive a restart of the
editor), e.g. systemd-run --user --unit=wave-paper python3 run_wave_paper.py ...

Each job runs in OUTDIR/<group>/<name> (args.txt, out.txt and the files
written by unfitted_wave). A job is skipped when it completed with the same
arguments (OUTDIR/<group>/done.txt); changing its arguments reruns it.
"""
import argparse
import os
import subprocess
import time

R_CIRCLE = 1.0 / 3.0
MAT_APP = '--rho-s 2 --cp 2.2 --cs 1.2'

# CFL numbers c dt / h of the convergence runs (about 0.7 times the limits
# measured on all the levels, see the group cfl)
CFL2D = {(1, 'agglo'): {1: 0.13, 2: 0.06, 3: 0.035, 4: 0.023},
         (1, 'ext'):   {1: 0.13, 2: 0.06, 3: 0.035, 4: 0.023},
         (2, 'agglo'): {1: 0.07, 2: 0.038, 3: 0.024, 4: 0.016},
         (2, 'ext'):   {1: 0.07, 2: 0.038, 3: 0.024, 4: 0.011}}
ETA_M = 1000   # mass stabilization of the polynomial extension

# second order: fully explicit setting, gamma_D = 3 gamma*_D, faces by the
# conjugate gradient preconditioned by the block-diagonal part D of the
# splitting (modified on the faces of the ill-cut subcells for the extension)
SET2 = {'agglo': ' --gamma-factor 3 --gamma-local 1 --faces dpcg',
        'ext':   ' --gamma-factor 3 --gamma-local 1 --split-dep 2 --faces dpcg'}
# CFL numbers of the fully explicit second-order scheme (ERK(4), quadrangles)
CFLFE = {1: 0.05, 2: 0.027, 3: 0.017, 4: 0.011}
# manufactured solution vanishing with its first time derivative at t = 0:
# zero initial data, L2 projections (no global solve)
TIME = ' --time zero --init l2'


def method_args(m, eta_m=ETA_M):
    return f'--method {m}' + (f' --eta-M {eta_m}' if m == 'ext' else '')


def jobs():
    J = []

    def add(group, name, args, mem=None, thr=1):
        if mem is None:
            mem = 0.6 if group == 'cfl' else 2.0   # measured: CFL jobs (N = 40) below 0.5 GB
        J.append((group, name, args, mem, thr))

    # description of a cut mesh (figure)
    for m in ('agglo', 'ext'):
        add('mesh', m, f'-M 0 -i 0 -K 1 -k 1 -L 1 -l 1 --formulation 1 {method_args(m)} --steps 1 --dump 1', 1.0)

    # cut meshes of the 2D interfaces (figure of the geometries), N = 20,
    # polynomial extension: flower, ellipse, rounded square, annulus, tilted line
    for i in (1, 4, 5, 6, 9):
        add('mesh', f'geo_i{i}', f'-M 0 -i {i} -K 1 -k 1 -L 1 -l 1 --formulation 1 {method_args("ext")} --steps 1 --dump 1', 1.0)
    add('mesh', 'geo_i0_tri', f'-M 1 -i 0 -K 1 -k 1 -L 1 -l 1 --formulation 1 {method_args("ext")} --steps 1 --dump 1', 1.0)

    # 2D convergence: circle, quadrangles 10 2^l, l = 0..4, polynomial in time
    for f in (1, 2):
        for m in ('agglo', 'ext'):
            for k in (1, 2, 3, 4):
                cfl = CFL2D[(f, m)][k] if f == 1 else CFLFE[k]
                mem = 4.0 if k >= 3 else 2.0
                add('conv2d', f'f{f}_{m}_k{k}',
                    f'-M 0 -i 0 -K {k} -k {k} -L 0 -l 4 --formulation {f} {method_args(m)} '
                    f'--scheme erk4 --cfl {cfl}{SET2[m] if f == 2 else ""}{TIME}', mem, 4 if k >= 3 else 1)

    # 2D convergence on triangles (right triangles of the squares)
    for f in (1, 2):
        for m in ('agglo', 'ext'):
            for k in (1, 2, 3):
                cfl = round(0.5 * (CFL2D[(f, m)][k] if f == 1 else CFLFE[k]), 4)
                add('conv2dtri', f'f{f}_{m}_k{k}',
                    f'-M 1 -i 0 -K {k} -k {k} -L 0 -l 4 --formulation {f} {method_args(m)} '
                    f'--scheme erk4 --cfl {cfl}{SET2[m] if f == 2 else ""}{TIME}', 4.0 if k >= 3 else 2.0,
                    4 if k >= 3 else 1)

    # 3D convergence: sphere, hexahedra N^3 and tetrahedra 6 N^3 (one job per
    # mesh; meshes chosen so that every cell is cut once, without local
    # refinement); second order: faces by a direct solver (the conjugate
    # gradient needs 80-100 iterations per solve in 3D, 4x slower)
    for M, Ns, fac in ((3, (4, 5, 7, 10, 14), 0.6), (4, (5, 7, 9, 11, 13), 0.35)):
        for f in (1, 2):
            for m in ('agglo', 'ext'):
                for N in Ns:
                    for k in (1, 2, 3):
                        cfl = round(fac * (CFL2D[(f, m)][k] if f == 1 else CFLFE[k]), 4)
                        cells = N**3 * (6 if M == 4 else 1)
                        w = cells * (k + 1)**3 / 64
                        # matrix-free, no factorization (measured: tets N = 13, k = 3, below 2 GB for f = 1)
                        mem = 0.5 + (2.5e-4 if f == 1 else 6e-4) * w
                        add('conv3d', f'M{M}_f{f}_{m}_k{k}_N{N:02d}',
                            f'-M {M} -i 0 -N {N} -L 0 -l 0 -K {k} -k {k} --formulation {f} {method_args(m)} '
                            f'--scheme erk4 --cfl {cfl}{SET2[m] if f == 2 else ""}{TIME}', mem,
                            4 if w > 2000 else 1)

    # CFL study: circle of radius R swept over one cell of the mesh N = 40,
    # all the degrees in each job (no time integration)
    Rs = [0.30 + 0.025 * i / 25 for i in range(26)]
    for f in (1, 2):
        for m in ('agglo', 'ext'):
            for i, R in enumerate(Rs):
                add('cfl', f'f{f}_{m}_R{i:02d}',
                    f'-M 0 -i 0 -R {R:.6f} -N 40 -L 0 -l 0 -K 1 -k 4 --formulation {f} {method_args(m)} --cfl-study 1')
            for th in (0.1, 0.2, 0.4, 0.5):
                for i, R in enumerate(Rs[::2]):
                    add('cfl', f'f{f}_{m}_th{th}_R{i:02d}',
                        f'-M 0 -i 0 -R {R:.6f} -a {th} -N 40 -L 0 -l 0 -K 1 -k 4 --formulation {f} '
                        f'{method_args(m)} --cfl-study 1')
            # second order, weight of the splitting gamma_D = 3 gamma*_D (fully explicit setting)
            if f == 2:
                for i, R in enumerate(Rs):
                    sd = ' --split-dep 2' if m == 'ext' else ''
                    add('cfl', f'f2s_{m}_R{i:02d}',
                        f'-M 0 -i 0 -R {R:.6f} -N 40 -L 0 -l 0 -K 1 -k 4 --formulation 2 {method_args(m)} '
                        f'--gamma-factor 3 --gamma-local 1{sd} --cfl-study 1')
        for em in (1, 10, 100, 10000):
            for i, R in enumerate(Rs[::2]):
                add('cfl', f'f{f}_ext_eM{em}_R{i:02d}',
                    f'-M 0 -i 0 -R {R:.6f} -N 40 -L 0 -l 0 -K 1 -k 4 --formulation {f} '
                    f'{method_args("ext", em)} --cfl-study 1')
        # uncut references: the whole domain solid (negative side of a large circle) or fluid
        add('cfl', f'f{f}_uncut_solid', f'-M 0 -i 0 -R 2 -N 40 -L 0 -l 0 -K 1 -k 4 --formulation {f} --cfl-study 1')
        add('cfl', f'f{f}_uncut_fluid',
            f'-M 0 -i 0 -R 2 --solid pos -N 40 -L 0 -l 0 -K 1 -k 4 --formulation {f} --cfl-study 1')
    add('cfl', 'f2s_uncut_solid',
        '-M 0 -i 0 -R 2 -N 40 -L 0 -l 0 -K 1 -k 4 --formulation 2 --gamma-factor 3 --gamma-local 1 --cfl-study 1')
    add('cfl', 'f2s_uncut_fluid',
        '-M 0 -i 0 -R 2 --solid pos -N 40 -L 0 -l 0 -K 1 -k 4 --formulation 2 --gamma-factor 3 --gamma-local 1 '
        '--cfl-study 1')

    # energy: Ricker source then free evolution (2D, flower, k = 2)
    for f in (1, 2):
        for m in ('agglo', 'ext'):
            add('energy', f'f{f}_{m}',
                f'--test 1 -M 0 -i 1 -R 0.25 -k 2 -l 3 --formulation {f} {method_args(m)} --scheme leapfrog '
                f'{MAT_APP} --src 0.5,0.12 --src-width 0.02 --f0 10 --tf 3 --cfl {0.03 if f == 1 else 0.015}'
                f'{SET2[m] if f == 2 else ""} --energy-every 5', 3.0)

    # application: flower-shaped elastic inclusion in a fluid, Ricker source
    snaps = '0.15,0.3,0.45,0.6,0.75,0.9'
    add('app', 'f1_agglo_k3',
        f'--test 1 -M 0 -i 1 -R 0.25 -N 20 -k 3 -l 3 --formulation 1 --method agglo {MAT_APP} '
        f'--src 0.5,0.12 --src-width 0.012 --f0 15 --tf 0.9 --cfl 0.035 --snapshots {snaps} --grid 1000', 2.0, 4)
    add('app', 'f2_agglo_k3',
        f'--test 1 -M 0 -i 1 -R 0.25 -N 20 -k 3 -l 3 --formulation 2 --method agglo --scheme leapfrog {MAT_APP} '
        f'--src 0.5,0.12 --src-width 0.012 --f0 15 --tf 0.9 --cfl 0.01{SET2["agglo"]} --snapshots {snaps} '
        f'--grid 1000', 3.0, 4)
    # Ricker wavelet across a straight interface tilted by 20 degrees
    # (-i 9), initial Gaussian pressure, sensors compared with Gar6more2D
    # (scripts/wave_gar6more.py; same source, sensors and materials)
    import wave_gar6more as g6
    src = '{:.15g},{:.15g}'.format(*g6.source())
    sens = ';'.join('{:.15g},{:.15g}'.format(*pt) for _, pt, _ in g6.sensor_points())
    rmat = f'--rho-s {g6.SOLID[0]} --cp {g6.SOLID[1]} --cs {g6.SOLID[2]}'
    CFLR = {1: {1: 0.13, 2: 0.06, 3: 0.035}, 2: {1: 0.037, 2: 0.02, 3: 0.0128}}
    for f in (1, 2):
        for m in ('agglo', 'ext'):
            for k in (1, 2, 3):
                for l in range(5):
                    if f == 2 and k == 3 and l == 4:
                        continue
                    N = 20 * 2**l
                    snap = ' --snapshots 0.1,0.2,0.3 --grid 800' if (f, m, k, l) == (1, 'agglo', 3, 3) else ''
                    add('ricker', f'f{f}_{m}_k{k}_N{N:03d}',
                        f'--test 1 -M 0 -i 9 -N 20 -k {k} -l {l} --formulation {f} {method_args(m)} '
                        f'{"--scheme leapfrog " if f == 2 else ""}{rmat} --init-gauss 1 --f0 {g6.F0} --src {src} '
                        f'--sensors {sens} --tf {g6.T_END} --cfl {CFLR[f][k]}{SET2[m] if f == 2 else ""} '
                        f'--energy-every 20{snap}', 1.0 + 3.0 * (N / 320)**2 * (k + 1)**2 / 16 * (2 if f == 2 else 1),
                        4 if N >= 160 else 1)

    # convergence of the fully discrete schemes: sinusoidal solution in time
    # (fields vanishing at t = 0), dt proportional to h; second order: leapfrog
    # (order 2 in time) with k = 3, so that the time error dominates; first
    # order: degree k with ERK(k+1)
    for m in ('agglo', 'ext'):
        add('total', f'f2_{m}_k3_leapfrog',
            f'-M 0 -i 0 -K 3 -k 3 -L 0 -l 4 --formulation 2 {method_args(m)} --scheme leapfrog --cfl 0.0128 '
            f'--tf 0.75 --time sin0 --init l2{SET2[m]}', 3.0, 4)
        for k, s, cfl in ((1, 2, 0.08), (2, 3, 0.047), (3, 4, 0.035)):
            add('total', f'f1_{m}_k{k}_erk{s}',
                f'-M 0 -i 0 -K {k} -k {k} -L 0 -l 4 --formulation 1 {method_args(m)} --scheme erk{s} --cfl {cfl} '
                f'--tf 0.75 --time sin0', 3.0, 4 if k == 3 else 2)

    # robustness of the errors with respect to the position of the cuts:
    # the circle swept over one cell of the mesh N = 40 (as the CFL study)
    for f in (1, 2):
        for m in ('agglo', 'ext'):
            for k in (2, 3):
                for i, R in enumerate(Rs):
                    cfl = CFL2D[(f, m)][k] if f == 1 else CFLFE[k]
                    add('cut', f'f{f}_{m}_k{k}_R{i:02d}',
                        f'-M 0 -i 0 -R {R:.6f} -N 40 -L 0 -l 0 -K {k} -k {k} --formulation {f} {method_args(m)} '
                        f'--scheme erk4 --cfl {cfl}{SET2[m] if f == 2 else ""}{TIME}', 1.0)

    # robustness with respect to the density contrast rho_s / rho_f (wave
    # speeds fixed): errors on the mesh N = 80 and stable time step
    # (errors for rho_s >= rho_f only: the light solids need a smaller time
    # step, quantified by the CFL jobs)
    for r in (0.01, 0.1, 1, 10, 100, 1000):
        for f in (1, 2):
            for m in ('agglo', 'ext'):
                for k in ((1, 2, 3) if r >= 1 else ()):
                    cfl = CFL2D[(f, m)][k] if f == 1 else CFLFE[k]
                    add('contrast', f'f{f}_{m}_k{k}_r{r:g}',
                        f'-M 0 -i 0 -N 80 -L 0 -l 0 -K {k} -k {k} --formulation {f} {method_args(m)} '
                        f'--rho-s {r:g} --scheme erk4 --cfl {cfl}{SET2[m] if f == 2 else ""}{TIME}', 2.0,
                        4 if k == 3 else 1)
                for i, R in enumerate(Rs[::5]):
                    sd = (' --gamma-factor 3 --gamma-local 1' + (' --split-dep 2' if m == 'ext' else '')) if f == 2 else ''
                    add('contrast', f'cfl_f{f}_{m}_r{r:g}_R{i:02d}',
                        f'-M 0 -i 0 -R {R:.6f} -N 40 -L 0 -l 0 -K 1 -k 4 --formulation {f} {method_args(m)} '
                        f'--rho-s {r:g}{sd} --cfl-study 1', 0.6)
    # other interfaces (polynomial extension): 2D flower, ellipse, rounded
    # square, annulus (quadrangles, local refinement of the cells cut twice),
    # 3D ellipsoid, rounded cube, torus (hexahedra)
    for i in (1, 4, 5, 6):
        for f in (1, 2):
            for k in (2, 3):
                cfl = CFL2D[(f, 'ext')][k] if f == 1 else CFLFE[k]
                add('geom', f'2d_i{i}_f{f}_k{k}',
                    f'-M 0 -i {i} -K {k} -k {k} -L 0 -l 4 --formulation {f} {method_args("ext")} '
                    f'--scheme erk4 --cfl {cfl}{SET2["ext"] if f == 2 else ""}{TIME}', 4.0, 4)
    for i in (4, 5, 6):
        for f in (1, 2):
            for N in (4, 5, 7, 10):
                cfl = round(0.6 * (CFL2D[(f, 'ext')][2] if f == 1 else CFLFE[2]), 4)
                add('geom', f'3d_i{i}_f{f}_k2_N{N:02d}',
                    f'-M 3 -i {i} -N {N} -L 0 -l 0 -K 2 -k 2 --formulation {f} {method_args("ext")} '
                    f'--scheme erk4 --cfl {cfl}{SET2["ext"] if f == 2 else ""}{TIME}', 3.0, 4 if N >= 7 else 1)

    # cost: error against wall time on one thread, one computation at a time
    # (run alone: --groups eff --jobs 1); first order (ERK(4)), second order
    # fully explicit (ERK(4), faces by D-PCG) and with gamma = 1 and a
    # factorization of KFF (Pardiso), for the larger time step it allows
    CFLG1 = {1: 0.07, 2: 0.037, 3: 0.024}
    for m in ('agglo', 'ext'):
        for k in (1, 2, 3):
            for v, fargs in (('f1', f'--formulation 1 --cfl {CFL2D[(1, m)][k]}'),
                             ('f2fe', f'--formulation 2 --cfl {CFLFE[k]}{SET2[m]}'),
                             ('f2direct', f'--formulation 2 --cfl {CFLG1[k]} --faces direct')):
                add('eff', f'{v}_{m}_k{k}',
                    f'-M 0 -i 0 -K {k} -k {k} -L 0 -l 3 {fargs} {method_args(m)} --scheme erk4{TIME}', 3.0, 1)
    return J


def run(J, binary, outdir, nmax, mem_budget, thr_budget=22):
    done = {}
    for g in set(j[0] for j in J):
        p = os.path.join(outdir, g, 'done.txt')
        if os.path.exists(p):
            for l in open(p):
                t = l.split()
                if len(t) >= 3 and t[1] == 'exit' and t[2] == '0':
                    done[(g, t[0])] = True
    todo = []
    for g, name, args, mem, thr in J:
        d = os.path.join(outdir, g, name)
        old = os.path.join(d, 'args.txt')
        same = os.path.exists(old) and open(old).read().strip() == args.strip()
        if done.get((g, name)) and same:
            continue
        todo.append((g, name, args, mem, thr))
    todo.sort(key=lambda j: -j[3])
    print(f'{len(todo)} jobs to run', flush=True)
    running, used, used_thr = {}, 0.0, 0
    while todo or running:
        for j in list(todo):
            g, name, args, mem, thr = j
            if running and (len(running) >= nmax or used + mem > mem_budget or used_thr + thr > thr_budget):
                continue
            d = os.path.join(outdir, g, name)
            os.makedirs(d, exist_ok=True)
            # another runner may have run it or be running it
            lock = os.path.join(d, 'running.lock')
            donep = os.path.join(outdir, g, 'done.txt')
            if os.path.exists(donep) and any(l.split()[:3] == [name, 'exit', '0'] for l in open(donep)) \
                    and os.path.exists(os.path.join(d, 'args.txt')) and open(os.path.join(d, 'args.txt')).read().strip() == args.strip():
                todo.remove(j)
                continue
            if os.path.exists(lock):
                try:
                    os.kill(int(open(lock).read().split()[0]), 0)
                    todo.remove(j)
                    continue
                except (OSError, ValueError, IndexError):
                    pass
            for fn in ('cfl.txt', 'wave_errors.txt', 'energy.txt', 'sensors.txt'):
                if os.path.exists(os.path.join(d, fn)):
                    os.remove(os.path.join(d, fn))
            open(os.path.join(d, 'args.txt'), 'w').write(args + '\n')
            env = dict(os.environ, LC_ALL='C', OMP_NUM_THREADS=str(thr), MKL_NUM_THREADS=str(thr))
            p = subprocess.Popen([binary] + args.split(), cwd=d, env=env,
                                 stdout=open(os.path.join(d, 'out.txt'), 'w'), stderr=subprocess.STDOUT)
            open(lock, 'w').write(f'{p.pid}\n')
            running[p] = (j, time.time())
            used += mem
            used_thr += thr
            todo.remove(j)
        time.sleep(2)
        for p in list(running):
            if p.poll() is None:
                continue
            (g, name, args, mem, thr), t0 = running.pop(p)
            lockp = os.path.join(outdir, g, name, 'running.lock')
            if os.path.exists(lockp):
                os.remove(lockp)
            used -= mem
            used_thr -= thr
            with open(os.path.join(outdir, g, 'done.txt'), 'a') as f:
                f.write(f'{name} exit {p.returncode} {time.time() - t0:.0f}s\n')
            print(f'{g}/{name}: exit {p.returncode} ({time.time() - t0:.0f} s), {len(todo)} to start', flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('binary')
    ap.add_argument('outdir')
    ap.add_argument('--groups', default='mesh,conv2d,conv2dtri,conv3d,cfl,energy,app')
    ap.add_argument('--jobs', type=int, default=20)
    ap.add_argument('--mem', type=float, default=48.0)
    ap.add_argument('--threads', type=int, default=22)
    ap.add_argument('--list', action='store_true')
    a = ap.parse_args()
    groups = a.groups.split(',')
    J = [j for j in jobs() if j[0] in groups]
    if a.list:
        for j in J:
            print(j[0], j[1], j[2], f'{j[3]:.1f} GB', f'{j[4]} thr')
    else:
        run(J, os.path.abspath(a.binary), os.path.abspath(a.outdir), a.jobs, a.mem, a.threads)
