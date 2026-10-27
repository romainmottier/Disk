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

# time steps: FAC times the stability limits of the uncut meshes, which are
# those of the cut meshes with the final setting (group cfl): CFL numbers
# c_max dt / h of the uncut Cartesian mesh N = 40, ERK(4) first order (f1),
# ERK(4) fully explicit second order (f2fe) and leapfrog (lf)
FAC = 0.9
UNCUT_Q = {'f1': {1: 0.279, 2: 0.136, 3: 0.088, 4: 0.059}, 'f2fe': {1: 0.204, 2: 0.113, 3: 0.0714, 4: 0.050},
           'lf': {1: 0.146, 2: 0.081, 3: 0.051, 4: 0.035}}
CFL2D = {(1, m): {k: round(FAC * v, 4) for k, v in UNCUT_Q['f1'].items()} for m in ('agglo', 'ext')}
# previous values (kept for the previous setting of the CFL study)
CFL2D_PREV = {1: 0.13, 2: 0.06, 3: 0.035, 4: 0.023}
# stable CFL numbers of the uncut triangular and 3D meshes (runs/valid3, group
# cflval): first order ERK(4) and second order ERK(4), fully explicit setting;
# the convergence runs use FAC times them; leapfrog limits of the uncut
# hexahedral mesh N = 7 (fully explicit setting)
UNCUT = {'tri': ({1: 0.1584, 2: 0.0879, 3: 0.0588, 4: 0.0408}, {1: 0.1305, 2: 0.0723, 3: 0.0463, 4: 0.0321}),
         'hex': ({1: 0.1867, 2: 0.1018, 3: 0.0740}, {1: 0.1508, 2: 0.0857, 3: 0.0555}),
         'tet': ({1: 0.0769, 2: 0.0461, 3: 0.0333}, {1: 0.0713, 2: 0.0420, 3: 0.0280})}
UNCUT_LF = {'hex': {1: 0.1077, 2: 0.0612, 3: 0.0397}}
ETA_M = 1000   # mass stabilization of the polynomial extension
# final setting of the stabilizations (departures from [BCDE_2021, BEM_2025]
# justified by the CFL studies, groups cfl and cflval): pairing with the ties
# between equally good neighbors broken by the closest barycenter (-P 2;
# variant p1: the first one, which collects many dependents on tetrahedra);
# extension: threshold theta = 0.5 (variant th03: 0.3 of [BEM_2025], slivers
# of relative measure just above 0.3 on tetrahedra), a neighbor being fat for
# the mass stabilization of a thin cluster if its own subcell is (variant
# fatcl: --fat-own 0); agglomeration: theta = 0.3 [BCDE_2021]
MSET = {'agglo': '--method agglo -P 2', 'ext': '--method ext -a 0.5 -P 2'}

# second order: fully explicit setting, gamma_D = gamma*_D capped by the
# weight of the uncut cells on the cut subcells, faces by the conjugate
# gradient preconditioned by the block-diagonal part D of the splitting (exact
# blocks of KFF on the faces of the ill-cut and capped subcells); the other
# options of the final setting are the defaults of unfitted_wave (thin
# subcells and clusters theta_M 0.9, upwind coupling, clusters of the extension)
# near-tangential cuts (CFL and cut groups): circle at a distance d of mesh vertices
RT = {'T06': 0.3 + 1e-6, 'T09': 0.3 + 1e-9}
# extension, second order: weight of s^N eta_N = 20 (k+1)^2 (--eta-N -20:
# |x| (k+1)^2) instead of the value 20 of [BEM_2025], which makes the errors
# depend on the cuts (variant etaN20 of the group cut); the stable time step
# does not depend on it (identical to four digits)
ETAN = ' --eta-N -20'
SET2 = {'agglo': ' --gamma-factor 1 --gamma-local 1 --faces dpcg',
        'ext':   ' --gamma-factor 1 --gamma-local 1 --faces dpcg' + ETAN}
# CFL numbers of the fully explicit second-order scheme (ERK(4), gamma =
# gamma*): FAC times the uncut limits (quadrangles), previous values elsewhere
CFLFE = {k: round(FAC * v, 4) for k, v in UNCUT_Q['f2fe'].items()}
CFLFE_PREV = {1: 0.05, 2: 0.027, 3: 0.017, 4: 0.011}
# leapfrog, fully explicit setting (gamma = gamma*): FAC times the uncut limits
LEAPFROG = {k: round(FAC * v, 4) for k, v in UNCUT_Q['lf'].items()}
# manufactured solution vanishing with its first time derivative at t = 0:
# zero initial data, L2 projections (no global solve)
TIME = ' --time zero --init l2'


def method_args(m, eta_m=ETA_M):
    return MSET[m] + (f' --eta-M {eta_m}' if m == 'ext' else '')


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
                cfl = round(FAC * UNCUT['tri'][f - 1][k], 4)
                add('conv2dtri', f'f{f}_{m}_k{k}',
                    f'-M 1 -i 0 -K {k} -k {k} -L 0 -l 4 --formulation {f} {method_args(m)} '
                    f'--scheme erk4 --cfl {cfl}{SET2[m] if f == 2 else ""}{TIME}', 4.0 if k >= 3 else 2.0,
                    4 if k >= 3 else 1)

    # 3D convergence: sphere, hexahedra N^3 and tetrahedra 6 N^3 (one job per
    # mesh; meshes chosen so that every cell is cut once, without local
    # refinement); faces of the second order by the conjugate gradient
    # preconditioned by D; time steps: FAC times those of the uncut meshes
    for M, Ns in ((3, (4, 5, 7, 10, 14)), (4, (5, 7, 9, 11, 13))):
        for f in (1, 2):
            for m in ('agglo', 'ext'):
                for N in Ns:
                    for k in (1, 2, 3):
                        cfl = round(FAC * UNCUT['hex' if M == 3 else 'tet'][f - 1][k], 4)
                        cells = N**3 * (6 if M == 4 else 1)
                        w = cells * (k + 1)**3 / 64
                        # matrix-free, no factorization (measured: tets N = 13, k = 3, below 2 GB for f = 1;
                        # f = 2: peak 17 GB on tets N = 11, k = 3, during the setup)
                        mem = 0.5 + 5e-4 * w if f == 1 else 1.0 + 2.2e-3 * w
                        add('conv3d', f'M{M}_f{f}_{m}_k{k}_N{N:02d}',
                            f'-M {M} -i 0 -N {N} -L 0 -l 0 -K {k} -k {k} --formulation {f} {method_args(m)} '
                            f'--scheme erk4 --cfl {cfl}{SET2[m] if f == 2 else ""}{TIME}', mem,
                            4 if w > 2000 else 1)

    # CFL study: circle of radius R swept over one cell of the mesh N = 40,
    # all the degrees in each job (no time integration): final setting,
    # settings without one of its ingredients, previous setting, weight
    # eta_M of the extension, density contrast (as runs/final_cfl2)
    Rs = [0.30 + 0.025 * i / 25 for i in range(26)]
    F2 = '--formulation 2 --gamma-factor 1 --gamma-local 1'
    PREV = '--theta-mass 0 --gamma-cut local --coupling central --ext-mass own'

    def cfl(name, R, args):
        add('cfl', name, f'-M 0 -i 0 -R {R:.12f} -N 40 -L 0 -l 0 -K 1 -k 4 {args} --cfl-study 1'
            if name[-3] == 'T' else f'-M 0 -i 0 -R {R:.6f} -N 40 -L 0 -l 0 -K 1 -k 4 {args} --cfl-study 1')

    # near-tangential cuts: the circle passes at a distance d of the vertices
    # (0.8, 0.5), ... of the mesh, subcells of relative measure about d
    for tg, R in RT.items():
        for m in ('agglo', 'ext'):
            cfl(f'f2_{m}_final_{tg}', R, f'{MSET[m]} {F2}')
            cfl(f'f1_{m}_final_{tg}', R, f'{MSET[m]} --formulation 1')

    for i, R in enumerate(Rs):
        for m in ('agglo', 'ext'):
            cfl(f'f2_{m}_final_R{i:02d}', R, f'{MSET[m]} {F2}')
            cfl(f'f1_{m}_final_R{i:02d}', R, f'{MSET[m]} --formulation 1')
            cfl(f'f2_{m}_prev_R{i:02d}', R, f'{MSET[m]} {F2} {PREV}')
            cfl(f'f1_{m}_prev_R{i:02d}', R, f'{MSET[m]} --formulation 1 {PREV}')
            cfl(f'f2_{m}_notm_R{i:02d}', R, f'{MSET[m]} {F2} --theta-mass 0')
            cfl(f'f2_{m}_nogc_R{i:02d}', R, f'{MSET[m]} {F2} --gamma-cut local')
            cfl(f'f2_{m}_g3_R{i:02d}', R, f'{MSET[m]} {F2} --gamma-factor 3')
            cfl(f'f1_{m}_notm_R{i:02d}', R, f'{MSET[m]} --formulation 1 --theta-mass 0')
            # departures from [BCDE_2021, BEM_2025]: pairing, threshold and fat neighbors of the extension
            for v, va in (('p1', ' -P 1'), ('th03', ' -a 0.3'), ('fatcl', ' --fat-own 0')):
                if v != 'p1' and m != 'ext':
                    continue
                cfl(f'f2_{m}_{v}_R{i:02d}', R, f'{MSET[m]} {F2}{va}')
                cfl(f'f1_{m}_{v}_R{i:02d}', R, f'{MSET[m]} --formulation 1{va}')
    for i, R in enumerate(Rs[::5]):
        for em in (1, 10, 100, 1000):
            cfl(f'em_f2_cl{em}_R{i:02d}', R, f'{MSET["ext"]} {F2} --eta-M {em}')
            cfl(f'em_f1_cl{em}_R{i:02d}', R, f'{MSET["ext"]} --formulation 1 --eta-M {em}')
            cfl(f'em_f2_own{em}_R{i:02d}', R, f'{MSET["ext"]} {F2} --eta-M {em} --ext-mass own')
            cfl(f'em_f1_own{em}_R{i:02d}', R, f'{MSET["ext"]} --formulation 1 --eta-M {em} --ext-mass own')
        for r in (0.01, 0.1, 1, 10, 100, 1000):
            for m in ('agglo', 'ext'):
                cfl(f'rho_f1up_{m}_r{r:g}_R{i:02d}', R, f'{MSET[m]} --formulation 1 --rho-s {r:g}')
                cfl(f'rho_f1c_{m}_r{r:g}_R{i:02d}', R, f'{MSET[m]} --formulation 1 --coupling central --rho-s {r:g}')
                cfl(f'rho_f2_{m}_r{r:g}_R{i:02d}', R, f'{MSET[m]} {F2} --rho-s {r:g}')
    add('cfl', 'f1_uncut', '-M 0 -i 0 -R 2 -N 40 -L 0 -l 0 -K 1 -k 4 --formulation 1 --cfl-study 1')
    add('cfl', 'f2_uncut', f'-M 0 -i 0 -R 2 -N 40 -L 0 -l 0 -K 1 -k 4 {F2} --cfl-study 1')
    add('cfl', 'f2g3_uncut', f'-M 0 -i 0 -R 2 -N 40 -L 0 -l 0 -K 1 -k 4 {F2} --gamma-factor 3 --cfl-study 1')

    # stable time step on triangles (N = 40, 26 positions) and in 3D (sphere,
    # hexahedra N = 7 and tetrahedra N = 5, 12 positions over one cell), final
    # setting (tetrahedra N = 7: on N = 5, almost all the cells are cut and the
    # interface is not resolved); triangles: thin subcells measured as single
    # subcells (theta_M 0.8, no thin clusters) for the extension
    for mesh, M, N, K, nr in (('tri', 1, 40, 4, 26), ('hex', 3, 7, 3, 6), ('tet', 4, 7, 3, 6)):
        mem = 0.6 if M < 3 else (6.0 if M == 3 else 12.0)   # measured: hexahedra up to 5.2 GB
        for i in range(nr):
            # 3D: one cell at least between the sphere and the boundary of the cube
            # 3D, N = 7: the positions 0 and 4 cut cells twice (local refinement, smaller cells, excluded
            # from the study) and are skipped
            if M >= 3 and i in (0, 4):
                continue
            R = (0.30 if M < 3 else 0.5 - 2.0 / N) + (1.0 / N) * i / nr
            for m in ('agglo', 'ext'):
                a = f'-M {M} -i 0 -R {R:.6f} -N {N} -L 0 -l 0 -K 1 -k {K} {MSET[m]} --cfl-study 1'
                add('cflval', f'{mesh}_f2_{m}_R{i:02d}', f'{a} {F2}', mem)
                add('cflval', f'{mesh}_f1_{m}_R{i:02d}', f'{a} --formulation 1', mem)
                if mesh == 'tri' and m == 'ext':
                    add('cflval', f'{mesh}_f2_{m}_tm08_R{i:02d}', f'{a} {F2} --theta-mass 0.8 --thin-cluster 0', mem)
                    add('cflval', f'{mesh}_f2_{m}_tc0_R{i:02d}', f'{a} {F2} --thin-cluster 0', mem)
                if mesh == 'tet':
                    # settings without one of the departures (second order: k <= 2)
                    for v, va in (('p1', ' -P 1'), ('th03', ' -a 0.3'), ('fatcl', ' --fat-own 0')):
                        if v != 'p1' and m != 'ext':
                            continue
                        add('cflval', f'{mesh}_f2_{m}_{v}_R{i:02d}', f'{a.replace(f"-k {K}", "-k 2")} {F2}{va}', mem)
                        add('cflval', f'{mesh}_f1_{m}_{v}_R{i:02d}', f'{a} --formulation 1{va}', mem)
        add('cflval', f'{mesh}_f2_uncut', f'-M {M} -i 0 -R 2 -N {N} -L 0 -l 0 -K 1 -k {K} {F2} --cfl-study 1', mem)
        add('cflval', f'{mesh}_f1_uncut', f'-M {M} -i 0 -R 2 -N {N} -L 0 -l 0 -K 1 -k {K} --formulation 1 --cfl-study 1', mem)

    # energy: Ricker source then free evolution (2D, flower, k = 2)
    for f in (1, 2):
        for m in ('agglo', 'ext'):
            add('energy', f'f{f}_{m}',
                f'--test 1 -M 0 -i 1 -R 0.25 -k 2 -l 3 --formulation {f} {method_args(m)} --scheme leapfrog '
                f'{MAT_APP} --src 0.5,0.12 --src-width 0.02 --f0 10 --tf 3 --cfl {CFL2D[(1, m)][2] if f == 1 else LEAPFROG[2]}'
                f'{SET2[m] if f == 2 else ""} --energy-every 5', 3.0)

    # application: flower-shaped elastic inclusion in a fluid, Ricker source
    snaps = '0.15,0.3,0.45,0.6,0.75,0.9'
    add('app', 'f1_agglo_k3',
        f'--test 1 -M 0 -i 1 -R 0.25 -N 20 -k 3 -l 3 --formulation 1 {MSET["agglo"]} {MAT_APP} '
        f'--src 0.5,0.12 --src-width 0.012 --f0 15 --tf 0.9 --cfl {CFL2D[(1, "agglo")][3]} --snapshots {snaps} --grid 1000', 2.0, 4)
    add('app', 'f2_agglo_k3',
        f'--test 1 -M 0 -i 1 -R 0.25 -N 20 -k 3 -l 3 --formulation 2 {MSET["agglo"]} --scheme leapfrog {MAT_APP} '
        f'--src 0.5,0.12 --src-width 0.012 --f0 15 --tf 0.9 --cfl {LEAPFROG[3]}{SET2["agglo"]} --snapshots {snaps} '
        f'--grid 1000', 3.0, 4)
    # Ricker wavelet across a straight interface tilted by 20 degrees
    # (-i 9), initial Gaussian pressure, sensors compared with Gar6more2D
    # (scripts/wave_gar6more.py; same source, sensors and materials)
    import wave_gar6more as g6
    src = '{:.15g},{:.15g}'.format(*g6.source())
    sens = ';'.join('{:.15g},{:.15g}'.format(*pt) for _, pt, _ in g6.sensor_points())
    rmat = f'--rho-s {g6.SOLID[0]} --cp {g6.SOLID[1]} --cs {g6.SOLID[2]}'
    CFLR = {1: {k: CFL2D[(1, 'agglo')][k] for k in (1, 2, 3)}, 2: {k: LEAPFROG[k] for k in (1, 2, 3)}}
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

    # weights of the stabilization of the fully explicit second-order
    # formulation: gamma_T = gamma*_T against 3 gamma*_T [SEJD_2023], same
    # time step (stable for both), errors (the stable time steps are in the
    # group cfl)
    for m in ('agglo', 'ext'):
        for k in (2, 3):
            for gf in (1, 3):
                add('gamma', f'{m}_k{k}_g{gf}',
                    f'-M 0 -i 0 -K {k} -k {k} -L 0 -l 4 --formulation 2 {method_args(m)} --scheme erk4 '
                    f'--cfl {0.5 * CFLFE[k]:.4f} --gamma-factor {gf} --gamma-local 1 --faces dpcg'
                    f'{ETAN if m == "ext" else ""}{TIME}',
                    4.0 if k >= 3 else 2.0, 4 if k >= 3 else 1)

    # convergence of the fully discrete schemes: sinusoidal solution in time
    # (fields vanishing at t = 0), dt proportional to h; second order: leapfrog
    # (order 2 in time) with k = 2 at 0.7 times its stability limit, the error
    # O(h^4 + dt^2) being of order 2 on the fine meshes (with k = 3 and a small
    # time step, the time error falls below the floor of the space
    # discretization); first order: degree k with ERK(k+1)
    for m in ('agglo', 'ext'):
        add('total', f'f2_{m}_k2_leapfrog',
            f'-M 0 -i 0 -K 2 -k 2 -L 0 -l 4 --formulation 2 {method_args(m)} --scheme leapfrog --cfl {LEAPFROG[2]} '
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
                    if i == 0:
                        for tg, RR in RT.items():
                            add('cut', f'f{f}_{m}_k{k}_{tg}',
                                f'-M 0 -i 0 -R {RR:.12f} -N 40 -L 0 -l 0 -K {k} -k {k} --formulation {f} '
                                f'{method_args(m)} --scheme erk4 --cfl {cfl}{SET2[m] if f == 2 else ""}{TIME}', 1.0)
                    if f == 2 and m == 'ext':   # eta_N = 20 [BEM_2025]
                        add('cut', f'f2_ext_k{k}_etaN20_R{i:02d}',
                            f'-M 0 -i 0 -R {R:.6f} -N 40 -L 0 -l 0 -K {k} -k {k} --formulation 2 {method_args(m)} '
                            f'--scheme erk4 --cfl {cfl}{SET2["agglo"]} --eta-N 20{TIME}', 1.0)

    # robustness with respect to the density contrast rho_s / rho_f (wave
    # speeds fixed): errors on the mesh N = 80 with ERK(4) in both
    # formulations (errors of the space discretization; the leapfrog errors
    # are dominated by the time scheme). Second order: the centered coupling
    # restricts the ERK(4) time step for light solids (limits 0.19 and 0.57
    # times that of the uncut mesh for rho_s / rho_f = 0.01 and 0.1, group
    # cfl), hence the factors 0.19 and 0.57 (FAC times these limits); the
    # leapfrog keeps the time step of the uncut mesh (group cfl)
    for r in (0.01, 0.1, 1, 10, 100, 1000):
        for f in (1, 2):
            for m in ('agglo', 'ext'):
                for k in (1, 2, 3):
                    cfl = CFL2D[(f, m)][k] if f == 1 else round(CFLFE[k] * {0.01: 0.19, 0.1: 0.57}.get(r, 1.0), 5)
                    add('contrast', f'f{f}_{m}_k{k}_r{r:g}',
                        f'-M 0 -i 0 -N 80 -L 0 -l 0 -K {k} -k {k} --formulation {f} {method_args(m)} '
                        f'--rho-s {r:g} --scheme erk4 --cfl {cfl}{SET2[m] if f == 2 else ""}{TIME}', 2.0,
                        4 if k == 3 else 1)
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
                cfl = round(FAC * UNCUT['hex'][f - 1][2], 4)
                add('geom', f'3d_i{i}_f{f}_k2_N{N:02d}',
                    f'-M 3 -i {i} -N {N} -L 0 -l 0 -K 2 -k 2 --formulation {f} {method_args("ext")} '
                    f'--scheme erk4 --cfl {cfl}{SET2["ext"] if f == 2 else ""}{TIME}', 3.0, 4 if N >= 7 else 1)

    # cost: error against wall time on one thread, one computation at a time
    # (run alone: --groups eff --jobs 1); first order (ERK(4)), second order
    # fully explicit (ERK(4), faces by D-PCG) and with gamma = 1 and a
    # factorization of KFF (Pardiso), for the larger time step it allows
    CFLG1 = {1: 0.09, 2: 0.048, 3: 0.031}   # FAC times the limits with gamma = 1
    for m in ('agglo', 'ext'):
        for k in (1, 2, 3):
            for v, fargs in (('f1', f'--formulation 1 --cfl {CFL2D[(1, m)][k]}'),
                             ('f2fe', f'--formulation 2 --cfl {CFLFE[k]}{SET2[m]}'),
                             ('f2direct', f'--formulation 2 --cfl {CFLG1[k]} --faces direct'
                                          f'{ETAN if m == "ext" else ""}')):
                add('eff', f'{v}_{m}_k{k}',
                    f'-M 0 -i 0 -K {k} -k {k} -L 0 -l 3 {fargs} {method_args(m)} --scheme erk4{TIME}', 3.0, 1)
    # 3D application: flower-shaped elastic inclusion (sphere with 4 petals),
    # hexahedra N = 32, k = 3, polynomial extension, second order, leapfrog
    # in the fully explicit setting, snapshots in the plane z = 0.5
    add('app', 'f2_ext_k3_3d',
        f'--test 1 -M 3 -i 1 -R 0.25 -N 32 -k 3 -l 0 --formulation 2 {method_args("ext")} --scheme leapfrog {MAT_APP} '
        f'--src 0.5,0.12,0.5 --src-width 0.025 --f0 6 --tf 0.8 --cfl {round(FAC * UNCUT_LF["hex"][3], 4)}{SET2["ext"]} '
        f'--snapshots 0.3,0.4,0.5,0.6,0.7,0.8 --grid 600 --energy-every 10', 24.0, 8)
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
            # (outputs written in append mode by the code)
            for fn in ('cfl.txt', 'wave_errors.txt', 'energy.txt', 'sensors.txt', 'adapt.txt', 'patches.txt', 'cert.txt'):
                if os.path.exists(os.path.join(d, fn)):
                    os.remove(os.path.join(d, fn))
            open(os.path.join(d, 'args.txt'), 'w').write(args + '\n')
            # a previous 'exit 0' of this job (other arguments, or killed rerun) no longer holds
            if os.path.exists(donep):
                kept = [l for l in open(donep) if l.split()[:1] != [name]]
                open(donep, 'w').writelines(kept)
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
            # wait4: exit status and peak resident memory of the job
            try:
                pid, status, ru = os.wait4(p.pid, os.WNOHANG)
            except ChildProcessError:
                pid, status, ru = p.pid, 0, None
            if pid == 0:
                continue
            p.returncode = os.waitstatus_to_exitcode(status)
            peak = ru.ru_maxrss / 2**20 if ru else float('nan')
            (g, name, args, mem, thr), t0 = running.pop(p)
            lockp = os.path.join(outdir, g, name, 'running.lock')
            if os.path.exists(lockp):
                os.remove(lockp)
            used -= mem
            used_thr -= thr
            with open(os.path.join(outdir, g, 'done.txt'), 'a') as f:
                f.write(f'{name} exit {p.returncode} {time.time() - t0:.0f}s {peak:.2f}GB\n')
            print(f'{g}/{name}: exit {p.returncode} ({time.time() - t0:.0f} s, {peak:.2f} GB), {len(todo)} to start',
                  flush=True)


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
