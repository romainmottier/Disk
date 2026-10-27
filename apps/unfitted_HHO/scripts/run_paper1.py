#!/usr/bin/env python3
"""Campaigns of paper 1, unfitted HHO methods stabilized by polynomial
extension for elastic wave propagation (unfitted_wave --problem solid2|free):
every test case of the numerical section, with its exact arguments.

usage: run_paper1.py BINARY OUTDIR [--groups ...] [--jobs 20] [--mem 48]
                     [--threads 22] [--list]

Run the group cflref first: the time steps of the other groups are 0.9 times
the stable time steps of the uncut meshes (filled with each medium, those of
the applications with their own media) that it measures (the setting keeps
these time steps for all the cuts); the groups that need them are skipped
until they exist. The second-order jobs of the final method (adapted weights)
give the results of the method without adaptation, bit for bit, when no patch
is adapted: adapt_dryrun.py checks this by a dry run and keeps them. Launch the
script outside the editor's process tree (it must survive a restart of the
editor), e.g.
    systemd-run --user --unit=paper1 python3 run_paper1.py BIN OUT --groups cflref
Each job runs in OUTDIR/<group>/<name> (args.txt, out.txt and the files
written by unfitted_wave); a job is skipped when it completed with the same
arguments (OUTDIR/<group>/done.txt), changing its arguments reruns it.
The figures are made by figures_paper1.py from OUTDIR.
"""
import argparse
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from run_wave_paper import run   # noqa: E402  (scheduler: memory and thread budgets, locks)

# media: Omega^1 (inside the circle / sphere) and Omega^2 (outside; empty for
# the free surface)
MAT2 = '--rho-s2 2 --cp2 2 --cs2 1.2'
# second order: fully explicit setting (gamma_T = gamma*_T, capped on the cut
# subcells; faces by the conjugate gradient preconditioned by D)
F2 = '--formulation 2 --gamma-factor 1 --gamma-local 1 --faces dpcg'
F1 = '--formulation 1'
# second order, accuracy runs: weight of s^N eta_N = 20 (k+1)^2 (--eta-N -20:
# |x| (k+1)^2) instead of the value 20 of [BEM_2025], which makes the errors
# depend on the cuts (variant etaN20 of the group cut); the stable time step
# does not depend on it (identical to four digits, see the group cfl)
# second order, final method: weights of the mass stabilizations and of the stabilization of the cut
# elements adapted patch by patch so that the local eigenvalues do not exceed that of the uncut cells
# (--cfl-adapt 1, Section 6): the time step of the uncut mesh for all the cuts. The CFL studies of the
# ingredients (group cfl) use the method without adaptation, the variant 'adapt' the final method.
F2X = F2 + ' --cfl-adapt 1'
F2A = F2X + ' --eta-N -20'
# polynomial extension: reconstructions on the clusters, eta_M = 1000, thin
# subcells and clusters theta_M = 0.9, a neighbor being fat if its own
# subcell is (defaults of unfitted_wave). Departures from [BEM_2025] justified
# by the CFL studies (groups cfl and cfl_contrast): threshold of the ill-cut
# subcells theta = 0.5 (variant th03: 0.3 of [BEM_2025]; slivers of relative
# measure just above 0.3 on tetrahedra, contrasts at the interface), pairing
# with the ties between equally good neighbors broken by the closest
# barycenter (-P 2; variant p1: the first one, which collects many dependents
# on tetrahedra), pseudo-face weighted by the shear moduli (instead of the
# trace of the stiffer medium, variants bem, bem03); variant fatcl: a fat
# neighbor of a thin cluster must be a fat cluster (--fat-own 0)
EXTS = {'solid2': '--method ext --eta-M 1000 -a 0.5 -P 2 --pf-weights mu',
        'free': '--method ext --eta-M 1000 -a 0.5 -P 2 --pf-weights mu'}
EXT = EXTS['solid2']
# variants of the original setting of [BEM_2025]
BEM_PF = ' --pf-weights bem'
TH03 = ' -a 0.3'
P1 = ' -P 1'
FATCL = ' --fat-own 0'
# manufactured solution vanishing with its first time derivative at t = 0
TIME = ' --time zero --init l2'
PROBLEMS = {'solid2': f'--problem solid2 {MAT2}', 'free': '--problem free'}
# meshes: tag -> (mesh kind -M, N of the CFL references, k max)
MESHES = {'quad': (0, 40, 4), 'tri': (1, 40, 4), 'hex': (3, 7, 3), 'tet': (4, 7, 3)}
RS = [0.30 + 0.025 * i / 26 for i in range(26)]   # circle swept over one cell of N = 40
# near-tangential cuts: the circle passes at a distance d of the vertices (0.8, 0.5), ... of the mesh N = 40,
# which gives subcells of relative measure about d (2.6e-8 and 2.6e-11)
RT = {'T06': 0.3 + 1e-6, 'T09': 0.3 + 1e-9}


def cfl_columns(path):
    """per k: (ERK(4) of the first order or leapfrog of the second order, ERK(4) of the second order)"""
    out = {}
    if os.path.exists(path):
        for l in open(path):
            t = l.split()
            out[int(t[2])] = (float(t[12]), float(t[13]))
    return out


# media of the applications (the stable CFL number of an uncut mesh depends on the ratio c_S / c_P):
# references computed with these media
APP_MEDIA = {'bilayer': '--problem solid2 --rho-s 2 --cp 2.2 --cs 1.2 --rho-s2 1 --cp2 1.7320508075688772 --cs2 1',
             'inclusion': '--problem solid2 --rho-s 2 --cp 4.4 --cs 2.4 --rho-s2 1 --cp2 1.7320508075688772 --cs2 1'}


def ref_cfl(outdir, mesh, problem, f):
    """stable CFL numbers (c_max dt / h) of the uncut meshes, the smaller of the two media for solid2 (and
    for the media of the applications); None if the group cflref has not been run"""
    names = ['u1', 'u2'] if problem in ('solid2',) + tuple(APP_MEDIA) else ['u1']
    vals = [cfl_columns(os.path.join(outdir, 'cflref', f'{mesh}_{problem}_f{f}_{n}', 'cfl.txt')) for n in names]
    if any(not v for v in vals):
        return None
    # degrees present in all the files (a reference being computed has only its first degrees)
    ks = set.intersection(*(set(v) for v in vals))
    return {k: tuple(min(v[k][j] for v in vals) for j in (0, 1)) for k in sorted(ks)}


def jobs(outdir):
    J = []
    missing = []

    def add(group, name, args, mem=None, thr=1):
        if mem is None:
            mem = 0.6 if group.startswith('cfl') else 2.0
        J.append((group, name, args, mem, thr))

    # ---- description of the cut meshes (figure): circle, N = 20, interface and
    # free surface (elements, pairing and ties of the thin subcells)
    for pb, pa in PROBLEMS.items():
        add('mesh', pb, f'-M 0 -i 0 -K 1 -k 1 -L 1 -l 1 {F1} {EXTS[pb]} {pa} --steps 1 --dump 1', 1.0)
        add('mesh', f'{pb}_th03', f'-M 0 -i 0 -K 1 -k 1 -L 1 -l 1 {F1} {EXTS[pb]}{TH03} {pa} --steps 1 --dump 1', 1.0)

    # ---- stable time steps of the uncut meshes (references of all the groups)
    for mesh, (M, N, K) in MESHES.items():
        for pb, pa in PROBLEMS.items():
            for f, fa in ((1, F1), (2, F2)):
                mem = 0.6 if M < 3 else 8.0
                add('cflref', f'{mesh}_{pb}_f{f}_u1',
                    f'-M {M} -i 0 -R 2 -N {N} -L 0 -l 0 -K 1 -k {K} {EXTS[pb]} {fa} {pa} --cfl-study 1', mem)
                if pb == 'solid2':
                    add('cflref', f'{mesh}_{pb}_f{f}_u2',
                        f'-M {M} -i 0 -R 2 -N {N} -L 0 -l 0 -K 1 -k {K} {EXTS[pb]} {fa} {pa} --solid pos --cfl-study 1', mem)
    for app, media in APP_MEDIA.items():
        for f, fa in ((1, F1), (2, F2)):
            for u, ua in (('u1', ''), ('u2', ' --solid pos')):
                add('cflref', f'quad_{app}_f{f}_{u}',
                    f'-M 0 -i 0 -R 2 -N 40 -L 0 -l 0 -K 1 -k 4 {EXTS["solid2"]} {fa} {media}{ua} --cfl-study 1', 0.6)

    def cfl_of(mesh, pb, f, k, scheme, factor=0.9):
        r = ref_cfl(outdir, mesh, pb, f)
        if r is None or k not in r:
            missing.append(f'{mesh}/{pb}/f{f}')
            return None
        c = r[k][1] if (f == 2 and scheme == 'erk4') else r[k][0]
        return round(factor * c, 5)

    # ---- convergence in space, 2D: circle, quadrangles and triangles, l = 0..4
    for mesh, ks in (('quad', (1, 2, 3, 4)), ('tri', (1, 2, 3))):
        M = MESHES[mesh][0]
        for pb, pa in PROBLEMS.items():
            for f, fa in ((1, F1), (2, F2A)):
                for k in ks:
                    c = cfl_of(mesh, pb, f, k, 'erk4')
                    if c is None:
                        continue
                    add('conv2d', f'{mesh}_{pb}_f{f}_k{k}',
                        f'-M {M} -i 0 -K {k} -k {k} -L 0 -l 4 {fa} {EXTS[pb]} {pa} --scheme erk4 --cfl {c}{TIME}',
                        4.0 if k >= 3 else 2.0, 4 if k >= 3 else 1)

    # ---- convergence of the fully discrete schemes: sinusoidal solution, dt
    # proportional to h; second order: leapfrog with k = 2 at 0.7 times the
    # stability limit, the error O(h^4 + dt^2) being of order 2 on the fine
    # meshes, with b(t) = 1 - cos(pi t) (--time cos0: zero initial data, the
    # L2 projection of a nonzero initial velocity excites high-frequency modes
    # which the leapfrog scheme does not damp); first order: degree k with
    # ERK(k+1) (time steps relative to the ERK(4) limit, the stability regions
    # of ERK(2) and ERK(3) being smaller)
    for pb, pa in PROBLEMS.items():
        c = cfl_of('quad', pb, 2, 2, 'leapfrog', 0.9)
        if c is not None:
            add('total', f'{pb}_f2_k2_leapfrog',
                f'-M 0 -i 0 -K 2 -k 2 -L 0 -l 4 {F2A} {EXTS[pb]} {pa} --scheme leapfrog --cfl {c} --tf 0.75 --time cos0 '
                f'--init l2', 3.0, 4)
        for k, s, fac in ((1, 2, 0.29), (2, 3, 0.35), (3, 4, 0.4)):
            c = cfl_of('quad', pb, 1, k, 'erk4', fac)
            if c is not None:
                add('total', f'{pb}_f1_k{k}_erk{s}',
                    f'-M 0 -i 0 -K {k} -k {k} -L 0 -l 4 {F1} {EXTS[pb]} {pa} --scheme erk{s} --cfl {c} --tf 0.75 '
                    f'--time sin0', 3.0, 4 if k == 3 else 2)

    def mem2(mesh, pb, k, N):
        # second order, GB: dominated by the irregular (cut) cells, about N^2 (measured on tetrahedra: interface
        # 3.6, 10.3, 15.1 GB for (k, N) = (1, 11), (2, 9), (3, 7); free surface 1.3, 1.8, 4.3 for (1, 11), (2, 5),
        # (3, 7); hexahedra 7.6 GB for the interface, k = 3, N = 10)
        c = {'solid2': {1: 0.04, 2: 0.13, 3: 0.32}, 'free': {1: 0.015, 2: 0.08, 3: 0.09}}[pb][k]
        return 1.0 + c * N * N * (1.0 if mesh == 'tet' else 0.25)

    # ---- convergence in space, 3D: sphere, hexahedra and tetrahedra (every
    # cell cut at most once without local refinement)
    for mesh, Ns in (('hex', (4, 5, 7, 10)), ('tet', (5, 7, 9, 11))):
        M = MESHES[mesh][0]
        for pb, pa in PROBLEMS.items():
            for f, fa in ((1, F1), (2, F2A)):
                for k in (1, 2, 3):
                    # first order, interface, tetrahedra, k = 3: the stable time step of the mesh N = 11 is 0.86
                    # times that of the uncut mesh (no adaptation in the first order), hence 0.8
                    c = cfl_of(mesh, pb, f, k, 'erk4', 0.8 if (mesh, pb, f, k) == ('tet', 'solid2', 1, 3) else 0.9)
                    if c is None:
                        continue
                    for N in Ns:
                        cells = N**3 * (6 if M == 4 else 1)
                        w = cells * (k + 1)**3 / 64
                        add('conv3d', f'{mesh}_{pb}_f{f}_k{k}_N{N:02d}',
                            f'-M {M} -i 0 -N {N} -L 0 -l 0 -K {k} -k {k} {fa} {EXTS[pb]} {pa} --scheme erk4 --cfl {c}'
                            f'{TIME}', (0.5 + 1e-3 * w) if f == 1 else mem2(mesh, pb, k, N), 4 if w > 2000 else 1)

    # ---- stable time step along the cuts (quadrangles N = 40, 26 positions
    # of the circle): final setting and settings without one ingredient
    variants = {'final': '', 'notm': ' --theta-mass 0', 'notc': ' --thin-cluster 0', 'nogc': ' --gamma-cut local',
                'own': ' --ext-mass own', 'bem': BEM_PF, 'th03': TH03, 'bem03': BEM_PF + TH03,
                'p1': P1, 'fatcl': FATCL, 'up': ' --interface upwind'}
    for pb, pa in PROBLEMS.items():
        for i, R in enumerate(RS):
            for f, fa in ((1, F1), (2, F2)):
                for v, va in variants.items():
                    if (v == 'nogc' and f == 1) or (v == 'up' and f == 2) or (pb == 'free' and v in ('bem', 'bem03', 'up')):
                        continue
                    # reconstructions on T^i [BEM]: the pseudo-face of the second order needs the clusters,
                    # so that this ingredient of the extension is compared on the free surface (and on the
                    # interface in the first-order formulation)
                    if v == 'own' and pb == 'solid2' and f == 2:
                        continue
                    if v != 'final' and i % 2:   # the variants on every other position
                        continue
                    add('cfl', f'{pb}_f{f}_{v}_R{i:02d}',
                        f'-M 0 -i 0 -R {R:.6f} -N 40 -L 0 -l 0 -K 1 -k 4 {fa} {EXTS[pb]} {pa}{va} --cfl-study 1')
        for tg, R in RT.items():
            for f, fa in ((1, F1), (2, F2)):
                add('cfl', f'{pb}_f{f}_final_{tg}',
                    f'-M 0 -i 0 -R {R:.12f} -N 40 -L 0 -l 0 -K 1 -k 4 {fa} {EXTS[pb]} {pa} --cfl-study 1')
        # final method of the second order: adapted weights
        for i, R in list(enumerate(RS)) + list(RT.items()):
            tg = f'R{i:02d}' if isinstance(i, int) else i
            add('cfl', f'{pb}_f2_adapt_{tg}',
                f'-M 0 -i 0 -R {R:.12f} -N 40 -L 0 -l 0 -K 1 -k 4 {F2X} {EXTS[pb]} {pa} --cfl-study 1')
        # weight of the mass stabilization of the ill-cut subcells, reconstructions on the clusters or on T^i
        for i, R in enumerate(RS[::5]):
            if pb == 'solid2':   # free surface: the comparison of the reconstructions does not involve the interface
                continue
            for em in (1, 10, 100, 1000):
                for f, fa in ((1, F1), (2, F2)):
                    for rec in ('cluster', 'own'):
                        add('cfl', f'{pb}_em_f{f}_{rec}{em}_R{i:02d}',
                            f'-M 0 -i 0 -R {R:.6f} -N 40 -L 0 -l 0 -K 1 -k 4 {fa} {EXTS[pb]} --eta-M {em} '
                            f'--ext-mass {rec} {pa} --cfl-study 1')
    # other meshes, final setting: triangles (26 positions), hexahedra and
    # tetrahedra (12 positions over one cell of N = 7)
    for mesh, nr in (('tri', 26), ('hex', 6), ('tet', 6)):
        M, N, K = MESHES[mesh]
        for pb, pa in PROBLEMS.items():
            for i in range(nr):
                # 3D: the sphere swept over one cell at least one cell away from the boundary of the cube (the
                # medium outside the sphere must contain uncut cells: interface resolved by the mesh)
                # 3D, N = 7: the positions 0 and 4 cut cells twice (local refinement, smaller cells, excluded
                # from the study) and are skipped
                if M >= 3 and i in (0, 4):
                    continue
                R = (0.30 if M < 3 else 0.5 - 2.0 / N) + (1.0 / N) * i / nr
                if mesh == 'tri' and i % 2 == 0:
                    # thin clusters and theta_M on triangles, where partners with two dependents occur
                    for v, va in (('notc', ' --thin-cluster 0'), ('tm08', ' --theta-mass 0.8')):
                        add('cfl', f'{mesh}_{pb}_f2_{v}_R{i:02d}',
                            f'-M {M} -i 0 -R {R:.6f} -N {N} -L 0 -l 0 -K 1 -k {K} {F2} {EXTS[pb]} {pa}{va} --cfl-study 1')
                for f, fa in ((1, F1), (2, F2)):
                    add('cfl', f'{mesh}_{pb}_f{f}_R{i:02d}',
                        f'-M {M} -i 0 -R {R:.6f} -N {N} -L 0 -l 0 -K 1 -k {K} {fa} {EXTS[pb]} {pa} --cfl-study 1',
                        0.6 if M < 3 else (4.0 if f == 1 else 16.0 if pb == 'solid2' else 6.0))   # measured: up to 15 GB
                # final method of the second order: adapted weights
                add('cfl', f'{mesh}_{pb}_f2_adapt_R{i:02d}',
                    f'-M {M} -i 0 -R {R:.6f} -N {N} -L 0 -l 0 -K 1 -k {K} {F2X} {EXTS[pb]} {pa} --cfl-study 1',
                    0.6 if M < 3 else (18.0 if pb == 'solid2' else 8.0))
                if mesh == 'tet':
                    # tetrahedra, settings without one of the departures (k <= 2 in the second order)
                    for v, va in (('th03', TH03), ('p1', P1), ('fatcl', FATCL)):
                        for f, fa in ((1, F1), (2, F2)):
                            add('cfl', f'{mesh}_{pb}_f{f}_{v}_R{i:02d}',
                                f'-M {M} -i 0 -R {R:.6f} -N {N} -L 0 -l 0 -K 1 -k {K if f == 1 else 2} {fa} {EXTS[pb]} {pa}{va} '
                                f'--cfl-study 1', 4.0 if f == 1 else (10.0 if pb == 'solid2' else 5.0))

    # ---- stable time step with a strong contrast between the two media
    # (quadrangles N = 40, 6 positions of the circle): density contrast (same
    # wave speeds) and stiffness contrast (same density), with the uncut
    # meshes filled with each medium as references
    for r in (0.001, 0.01, 0.1, 1, 10, 100, 1000):
        for fam in ('rho', 'mod'):
            m2 = (f'--rho-s2 {r:g} --cp2 {math.sqrt(3):.15g} --cs2 1' if fam == 'rho'
                  else f'--rho-s2 1 --cp2 {math.sqrt(3 * r):.15g} --cs2 {math.sqrt(r):.15g}')
            base = f'-M 0 -N 40 -L 0 -l 0 -K 1 -k 3 {EXT} --problem solid2 {m2}'
            for f, fa in ((1, F1), (2, F2)):
                add('cfl_contrast', f'{fam}_r{r:g}_f{f}_u2', f'-i 0 -R 2 {base} {fa} --solid pos --cfl-study 1')
                for i, R in enumerate(RS[::5]):
                    for v, va in (('final', ''), ('th03', TH03), ('bem03', BEM_PF + TH03), ('up', ' --interface upwind'),
                                  ('adapt', ' --cfl-adapt 1')):
                        if (v == 'up' and f == 2) or (v == 'adapt' and f == 1):
                            continue
                        add('cfl_contrast', f'{fam}_r{r:g}_f{f}_{v}_R{i:02d}',
                            f'-i 0 -R {R:.6f} {base} {fa}{va} --cfl-study 1')
    for f, fa in ((1, F1), (2, F2)):
        add('cfl_contrast', f'f{f}_u1', f'-M 0 -i 0 -R 2 -N 40 -L 0 -l 0 -K 1 -k 3 {EXT} --problem solid2 {fa} '
            f'--cfl-study 1')

    # ---- robustness of the errors with respect to the cuts (N = 40, 26
    # positions) and to the contrast (N = 80)
    for pb, pa in PROBLEMS.items():
        for f, fa in ((1, F1), (2, F2A)):
            for k in (2, 3):
                c = cfl_of('quad', pb, f, k, 'erk4')
                if c is None:
                    continue
                for i, R in enumerate(RS):
                    add('cut', f'{pb}_f{f}_k{k}_R{i:02d}',
                        f'-M 0 -i 0 -R {R:.6f} -N 40 -L 0 -l 0 -K {k} -k {k} {fa} {EXTS[pb]} {pa} --scheme erk4 '
                        f'--cfl {c}{TIME}', 1.0)
                for tg, R in RT.items():
                    add('cut', f'{pb}_f{f}_k{k}_{tg}',
                        f'-M 0 -i 0 -R {R:.12f} -N 40 -L 0 -l 0 -K {k} -k {k} {fa} {EXTS[pb]} {pa} --scheme erk4 '
                        f'--cfl {c}{TIME}', 1.0)
                for i, R in enumerate(RS):
                    if f == 2:   # eta_N = 20 [BEM_2025]
                        add('cut', f'{pb}_f2_k{k}_etaN20_R{i:02d}',
                            f'-M 0 -i 0 -R {R:.6f} -N 40 -L 0 -l 0 -K {k} -k {k} {F2X} --eta-N 20 {EXTS[pb]} {pa} '
                            f'--scheme erk4 --cfl {c}{TIME}', 1.0)
    for r in (0.001, 0.01, 0.1, 1, 10, 100, 1000):
        for fam in ('rho', 'mod'):
            m2 = (f'--rho-s2 {r:g} --cp2 {math.sqrt(3):.15g} --cs2 1' if fam == 'rho'
                  else f'--rho-s2 1 --cp2 {math.sqrt(3 * r):.15g} --cs2 {math.sqrt(r):.15g}')
            # c_max = max(cp1, cp2): CFL numbers of the uncut meshes of medium 1 (rho family) or of the faster medium
            for f, fa in ((1, F1), (2, F2A)):
                for k in (1, 2, 3):
                    base = 0.9 * {1: {1: 0.279, 2: 0.136, 3: 0.088}, 2: {1: 0.205, 2: 0.113, 3: 0.072}}[f][k]
                    add('contrast', f'{fam}_r{r:g}_f{f}_k{k}',
                        f'-M 0 -i 0 -N 80 -L 0 -l 0 -K {k} -k {k} {fa} {EXT} --problem solid2 {m2} --scheme erk4 '
                        f'--cfl {base:.4f}{TIME}', 2.0, 4 if k == 3 else 1)

    # ---- free surface (Lamb) and interface between two elastic media, straight
    # line tilted by 20 degrees (-i 9), P point source in the upper medium
    # (initial velocity grad psi, --init-gauss 1), sensors compared with
    # Gar6more2D (scripts/wave_gar6more_elastic.py: same source, sensors and
    # media); k = 3, N = 40, 80 (and 160 for the snapshots)
    import wave_gar6more_elastic as g6
    src = '{:.15g},{:.15g}'.format(*g6.source())
    up, lo = g6.UPPER, g6.LOWER
    for case in ('lamb', 'bilayer'):
        sens = ';'.join('{:.15g},{:.15g}'.format(*pt) for _, pt in g6.sensor_points(case))
        if case == 'lamb':
            media = f'--problem free --solid pos --rho-s {up[0]} --cp {up[1]:.15g} --cs {up[2]}'
        else:
            media = (f'--problem solid2 --rho-s {lo[0]} --cp {lo[1]} --cs {lo[2]} --rho-s2 {up[0]} '
                     f'--cp2 {up[1]:.15g} --cs2 {up[2]}')
        # time steps: 0.9 times the stable time steps of the uncut meshes (k = 3)
        pbr = 'free' if case == 'lamb' else 'bilayer'
        cf1, cf2 = cfl_of('quad', pbr, 1, 3, 'erk4'), cfl_of('quad', pbr, 2, 3, 'leapfrog')
        if cf1 is None or cf2 is None:
            continue
        for f, fa in ((1, f'{F1} --cfl {cf1}'), (2, f'{F2A} --scheme leapfrog --cfl {cf2}')):
            for l in (1, 2, 3):
                N = 20 * 2**l
                snap = ' --snapshots 0.1,0.2,0.3 --grid 800' if (f, l) == (1, 3) else ''
                add(case, f'f{f}_N{N:03d}',
                    f'--test 1 -M 0 -i 9 -N 20 -k 3 -l {l} {fa} {EXTS["free" if case == "lamb" else "solid2"]} {media} '
                    f'--init-gauss 1 --f0 {g6.F0} '
                    f'--src {src} --sensors {sens} --tf {g6.T_END} --energy-every 20{snap}',
                    1.0 + 3.0 * (N / 160)**2, 4 if N >= 160 else 1)

    # ---- application: P wave scattered by a flower-shaped cavity (free
    # surface) and by a stiff flower-shaped inclusion (contrast 10 in the
    # shear modulus), second order, leapfrog, k = 3, N = 160, snapshots
    snaps = ' --snapshots 0.1,0.2,0.3,0.4,0.5,0.6 --grid 1000 --energy-every 10'
    for name, media in (('cavity', '--problem free --solid pos'),
                        ('inclusion', '--problem solid2 --rho-s 2 --cp 4.4 --cs 2.4 --rho-s2 1 --cp2 1.7320508075688772 '
                                      '--cs2 1')):
        ca = cfl_of('quad', 'free' if name == 'cavity' else 'inclusion', 2, 3, 'leapfrog')
        if ca is None:
            continue
        add('app', name, f'--test 1 -M 0 -i 1 -R 0.25 -N 20 -k 3 -l 3 {F2A} --scheme leapfrog --cfl {ca} {EXTS["free" if name == "cavity" else "solid2"]} {media} '
            f'--init-gauss 1 --f0 12 --src 0.5,0.12 --tf 0.6{snaps}', 4.0, 4)

    if missing:
        print(f'run the group cflref first (missing references: {", ".join(sorted(set(missing)))})', flush=True)
    return J


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('binary')
    ap.add_argument('outdir')
    ap.add_argument('--groups', default='cflref')
    ap.add_argument('--jobs', type=int, default=20)
    ap.add_argument('--mem', type=float, default=48.0)
    ap.add_argument('--threads', type=int, default=22)
    ap.add_argument('--list', action='store_true')
    a = ap.parse_args()
    groups = a.groups.split(',')
    J = [j for j in jobs(os.path.abspath(a.outdir)) if j[0] in groups]
    if a.list:
        for j in J:
            print(j[0], j[1], j[2], f'{j[3]:.1f} GB', f'{j[4]} thr')
    else:
        run(J, os.path.abspath(a.binary), os.path.abspath(a.outdir), a.jobs, a.mem, a.threads)
