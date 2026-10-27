#!/usr/bin/env python3
"""Figures of paper 1 (unfitted HHO methods stabilized by polynomial
extension for elastic waves) from the results of run_paper1.py, in the style
of wave_figures.py.

usage: figures_paper1.py RESULTS_DIR FIGURES_DIR [--only mesh,conv2d,total,conv3d,cfl,contrast,cut,traces,app,cap]
                         [--gar6more DIR] [--cap DIR]
--cap: results of the computer-assisted proof of Appendix B (cap/run_cap.sh), figure cap_margin.pdf.
"""
import argparse
import glob
import math
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from wave_figures import (RED, BLUE, BLACK, GREEN, GRAY, KSTY, paper_style, tag, curve, ref_slope, fix_ticks,  # noqa
                          read_errors, read_out, read_snapshot, read_elements)

PBS = (('solid2', 'interface'), ('free', 'free surface'))
RS = [0.30 + 0.025 * i / 26 for i in range(26)]


def combined(row, which):
    """errors of both media: which = 0 primal (u or v), 1 time derivative (2E) or stress (1E)"""
    e = row['e']
    return math.sqrt(e[which]**2 + e[2 + which]**2)


def legend_ks(ax, ks, extra=(), loc='lower right'):
    hs = [Line2D([], [], color=KSTY[k][0], marker=KSTY[k][1], label=f'$k={k}$') for k in ks] + list(extra)
    ax.legend(handles=hs, loc=loc, fontsize=6.5)


# --------------------------------------------------------------- convergence
def fig_conv2d(res, out):
    labels = {2: (r'$\|\mathbf{u}-\mathbf{u}_{\mathcal{T}}\|$', r'$\|\partial_t\mathbf{u}-\partial_t\mathbf{u}_{\mathcal{T}}\|$'),
              1: (r'$\|\mathbf{v}-\mathbf{v}_{\mathcal{T}}\|$', r'$\|\mathbb{s}-\mathbb{s}_{\mathcal{T}}\|$')}
    for mesh, ks in (('quad', (1, 2, 3, 4)), ('tri', (1, 2, 3))):
        for f in (2, 1):
            fig, axes = plt.subplots(2, 2, figsize=(7.0, 5.6))
            for r, (pb, pname) in enumerate(PBS):
                for c in range(2):
                    ax = axes[r, c]
                    for k in ks:
                        rows = read_errors(os.path.join(res, 'conv2d', f'{mesh}_{pb}_f{f}_k{k}', 'wave_errors.txt'))
                        if len(rows) < 2:
                            continue
                        h = [x['h'] for x in rows]
                        e = [combined(x, c) for x in rows]
                        col, mk = KSTY[k]
                        curve(ax, h, e, col, mk, '-', False, 'above')
                        p = (k + 2) if f == 2 else (k + 1)
                        ref_slope(ax, h[-3:], e[-3:], p, factor=0.15)
                    ax.set_xlabel('$h$')
                    fix_ticks(ax)
                    tag(ax, f'{pname}, {labels[f][c]}')
            legend_ks(axes[0, 0], ks)
            fig.tight_layout()
            fig.savefig(os.path.join(out, f'conv2d_{mesh}_f{f}.pdf'))
            plt.close(fig)


def fig_total(res, out):
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.0))
    for pb, ls in (('solid2', '-'), ('free', '--')):
        rows = read_errors(os.path.join(res, 'total', f'{pb}_f2_k2_leapfrog', 'wave_errors.txt'))
        if rows:
            h = [x['h'] for x in rows]
            curve(axes[0], h, [combined(x, 0) for x in rows], BLACK, 'o', ls, pb == 'free', 'above')
            curve(axes[0], h, [combined(x, 1) for x in rows], RED, '^', ls, pb == 'free', 'below')
            if pb == 'solid2':
                ref_slope(axes[0], h[-3:], [combined(x, 0) for x in rows][-3:], 2, factor=0.2)
        for k, s in ((1, 2), (2, 3), (3, 4)):
            rows = read_errors(os.path.join(res, 'total', f'{pb}_f1_k{k}_erk{s}', 'wave_errors.txt'))
            if not rows:
                continue
            h = [x['h'] for x in rows]
            e = [combined(x, 0) for x in rows]
            col, mk = KSTY[k]
            curve(axes[1], h, e, col, mk, ls, pb == 'free', 'above' if pb == 'solid2' else None)
            if pb == 'solid2':
                ref_slope(axes[1], h[-3:], e[-3:], k + 1, factor=0.2)
    tag(axes[0], r'second order, leapfrog, $k = 2$')
    tag(axes[1], r'first order, ERK$(k+1)$')
    for ax in axes:
        ax.set_xlabel('$h$')
        fix_ticks(ax)
    legend_ks(axes[1], (1, 2, 3), extra=(Line2D([], [], color=GRAY, ls='-', marker='o', label='interface'),
                                         Line2D([], [], color=GRAY, ls='--', marker='o', mfc='white',
                                                label='free surface')))
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'conv_total.pdf'))
    plt.close(fig)


def fig_conv3d(res, out):
    fig, axes = plt.subplots(2, 2, figsize=(7.0, 5.6))
    for r, mesh in enumerate(('hex', 'tet')):
        for c, f in enumerate((2, 1)):
            ax = axes[r, c]
            for pb, ls in (('solid2', '-'), ('free', '--')):
                for k in (1, 2, 3):
                    rows = []
                    for d in sorted(glob.glob(os.path.join(res, 'conv3d', f'{mesh}_{pb}_f{f}_k{k}_N*'))):
                        rows += read_errors(os.path.join(d, 'wave_errors.txt'))
                    if len(rows) < 2:
                        continue
                    rows.sort(key=lambda x: -x['h'])
                    h = [x['h'] for x in rows]
                    e = [combined(x, 0) for x in rows]
                    col, mk = KSTY[k]
                    curve(ax, h, e, col, mk, ls, pb == 'free', 'above' if pb == 'solid2' else None)
                    if pb == 'solid2':
                        ref_slope(ax, h[-3:], e[-3:], (k + 2) if f == 2 else (k + 1), factor=0.15)
            ax.set_xlabel('$h$')
            fix_ticks(ax)
            tag(ax, ('hexahedra' if mesh == 'hex' else 'tetrahedra') + (', second order' if f == 2 else ', first order'))
    legend_ks(axes[0, 0], (1, 2, 3), extra=(Line2D([], [], color=GRAY, ls='-', marker='o', label='interface'),
                                            Line2D([], [], color=GRAY, ls='--', marker='o', mfc='white',
                                                   label='free surface')))
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'conv3d.pdf'))
    plt.close(fig)


# ------------------------------------------------------------------------ CFL
def dt_crit(path):
    """per k: stable time step (first order ERK(4): 2.8 / rho; second order leapfrog: 2 / sqrt(lambda_max))"""
    out = {}
    if os.path.exists(path):
        for l in open(path):
            t = l.split()
            rho, lam = float(t[10]), float(t[11])
            out[int(t[2])] = 2.8 / rho if t[0] == '1' else 2.0 / math.sqrt(lam)
    return out


def ref_dt(res, mesh, pb, f, group='cflref'):
    names = ('u1', 'u2') if pb == 'solid2' else ('u1',)
    vals = [dt_crit(os.path.join(res, group, f'{mesh}_{pb}_f{f}_{n}', 'cfl.txt')) for n in names]
    if any(not v for v in vals):
        return {}
    return {k: min(v[k] for v in vals) for k in vals[0] if all(k in v for v in vals)}


def refined(d):
    p = os.path.join(d, 'out.txt')
    return os.path.exists(p) and 'does not cut once' in open(p, errors='replace').read()


def sweep(res, pattern, ref):
    """per k: list of (index, ratio) along the radii"""
    out = {}
    for d in sorted(glob.glob(os.path.join(res, 'cfl', pattern))):
        if refined(d):
            continue
        i = int(d[-2:])
        for k, v in dt_crit(os.path.join(d, 'cfl.txt')).items():
            if k in ref:
                out.setdefault(k, []).append((i, v / ref[k]))
    return out


def fig_cfl(res, out):
    # sweep of the cuts, final setting
    fig, axes = plt.subplots(2, 2, figsize=(7.0, 4.6), sharex=True)
    for r, f in enumerate((2, 1)):
        for c, (pb, pname) in enumerate(PBS):
            ax = axes[r, c]
            ref = ref_dt(res, 'quad', pb, f)
            # final method: adapted weights in the second order (variant adapt)
            for k, pts in sorted(sweep(res, f'{pb}_f{f}_{"adapt" if f == 2 else "final"}_R??', ref).items()):
                pts.sort()
                col, mk = KSTY[k]
                ax.plot([RS[i] for i, _ in pts], [v for _, v in pts], color=col, marker=mk, ms=2.5, lw=1.0)
            ax.axhline(1.0, color=GRAY, lw=0.8, ls=':')
            ax.set_ylim(0.9, 1.1)
            tag(ax, f'{pname}, ' + ('leapfrog' if f == 2 else 'ERK(4), first order'), loc='upper right')
            if r == 1:
                ax.set_xlabel('radius $R$')
    legend_ks(axes[0, 0], (1, 2, 3, 4), loc='lower left')
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'cfl_sweep.pdf'))
    plt.close(fig)

    # ablation: worst case over the cuts versus k
    variants = (('adapt', 'final method (adapted weights)', BLACK, '*'),
                ('final', 'without adaptation', GRAY, 'o'), ('notm', 'no mass stabilization of the thin subcells', RED, '^'),
                ('notc', 'clusters measured by their partner', GREEN, 's'),
                ('nogc', r'no cap of $\gamma_T$', BLUE, 'D'), ('own', r'reconstructions on $T^i$ [BEM]', '#7b3294', 'v'),
                ('bem', 'jump in the softer medium [BEM]', '#e66101', '<'), ('th03', r'$\vartheta = 0.3$ [BEM]', '#01665e', '>'),
                ('bem03', r'jump in the softer medium, $\vartheta = 0.3$ [BEM]', '#b2182b', 'x'),
                ('up', 'upwind interface states', '#8c8c00', 'P'))
    fig, axes = plt.subplots(2, 2, figsize=(7.0, 5.0), sharex=True)
    for r, f in enumerate((2, 1)):
        for c, (pb, pname) in enumerate(PBS):
            ax = axes[r, c]
            ref = ref_dt(res, 'quad', pb, f)
            for v, lab, col, mk in variants:
                sw = sweep(res, f'{pb}_f{f}_{v}_R??', ref)
                if not sw:
                    continue
                ks = sorted(sw)
                ax.plot(ks, [min(x for _, x in sw[k]) for k in ks], color=col, marker=mk, lw=1.0, label=lab)
            ax.axhline(1.0, color=GRAY, lw=0.8, ls=':')
            ax.set_xticks([1, 2, 3, 4])
            tag(ax, f'{pname}, ' + ('second order' if f == 2 else 'first order'), loc='lower left')
            if r == 1:
                ax.set_xlabel('$k$')
    # the variants of all the panels, in the order of the list above
    seen = {}
    for ax in axes.flat:
        for h, l in zip(*ax.get_legend_handles_labels()):
            seen.setdefault(l, h)
    labs = [lab for _, lab, _, _ in variants if lab in seen]
    fig.legend([seen[l] for l in labs], labs, loc='upper center', bbox_to_anchor=(0.5, 0.0), ncol=3, fontsize=6.5)
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'cfl_ablation.pdf'))
    plt.close(fig)

    # weight of the mass stabilization of the ill-cut subcells (free surface: the reconstructions on T^i of
    # [BEM] are compared without interface terms)
    fig, ax = plt.subplots(1, 1, figsize=(3.4, 2.6))
    for f, ls in ((2, '--'), (1, '-')):
        ref = ref_dt(res, 'quad', 'free', f)
        for rec, mk, op in (('cluster', 'o', False), ('own', 's', True)):
            ems, worst = [], []
            for em in (1, 10, 100, 1000):
                vals = []
                for d in glob.glob(os.path.join(res, 'cfl', f'free_em_f{f}_{rec}{em}_R??')):
                    vals += [v / ref[k] for k, v in dt_crit(os.path.join(d, 'cfl.txt')).items() if k == 4 and k in ref]
                if vals:
                    ems.append(em)
                    worst.append(min(vals))
            if ems:
                ax.semilogx(ems, worst, color=BLACK if rec == 'cluster' else RED, marker=mk, ls=ls,
                            mfc='white' if op else None, label=f"{'clusters' if rec == 'cluster' else '$T^i$ [BEM]'}, "
                                                            f"{'second' if f == 2 else 'first'} order")
    ax.set_yscale('log')
    ax.set_xlabel(r'$\eta_M$')
    ax.legend(fontsize=6)
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'cfl_etaM.pdf'))
    plt.close(fig)


def fig_cfl_meshes(res, out):
    """worst case over the cuts of the stable time step relative to the uncut mesh on triangles (N = 40),
    hexahedra and tetrahedra (N = 7), interface (solid lines) and free surface (dashed lines), second order
    (blue) and first order (red); triangles: thin subcells measured alone (gray); 3D: interface, first
    order, threshold 0.3 (green)"""
    def worst(pattern, ref):
        sw = sweep(res, pattern, ref)
        ks = sorted(sw)
        return ks, [min(x for _, x in sw[k]) for k in ks]

    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.6), sharey=True)
    for ax, (mesh, title) in zip(axes, (('tri', 'triangles, $N = 40$'), ('hex', 'hexahedra, $N = 7$'),
                                        ('tet', 'tetrahedra, $N = 7$'))):
        for pb, ls, op in (('solid2', '-', False), ('free', '--', True)):
            for f, col in ((2, BLUE), (1, RED)):
                ref = ref_dt(res, mesh, pb, f)
                if not ref:
                    continue
                ks, w = worst(f'{mesh}_{pb}_f{f}_R??', ref)
                if ks:
                    # second order: without adaptation (thin line), first order (no adaptation needed)
                    ax.plot(ks, w, color=col, ls=ls, marker='o', mfc='white' if op else col, mec=col,
                            lw=0.6 if f == 2 else 1.0, ms=3 if f == 2 else 4, alpha=0.6 if f == 2 else 1.0)
                if f == 2:
                    ks, w = worst(f'{mesh}_{pb}_f2_adapt_R??', ref)
                    if ks:
                        ax.plot(ks, w, color=col, ls=ls, marker='*', ms=6, mfc='white' if op else col, mec=col)
                if mesh == 'tri' and f == 2:
                    for tg, mk in (('notc', 's'), ('tm08', '^')):
                        ks, w = worst(f'{mesh}_{pb}_f2_{tg}_R??', ref)
                        if ks:
                            ax.plot(ks, w, color=GRAY, ls=ls, marker=mk, mfc='white')
                if mesh != 'tri' and pb == 'solid2' and f == 1:
                    ks, w = worst(f'{mesh}_{pb}_f1_th03_R??', ref)
                    if ks:
                        ax.plot(ks, w, color=GREEN, ls=':', marker='D', mfc='white', mec=GREEN)
        ax.axhline(1.0, color=GRAY, lw=0.8, ls=':')
        ax.set_xlabel('$k$')
        ax.set_xticks([1, 2, 3, 4] if mesh == 'tri' else [1, 2, 3])
        tag(ax, title, loc='lower left')
    axes[0].set_ylabel('worst case over the cuts')
    hs = [Line2D([], [], color=BLUE, marker='*', label='second order, adapted weights'),
          Line2D([], [], color=BLUE, marker='o', lw=0.6, alpha=0.6, label='second order, without adaptation'),
          Line2D([], [], color=RED, label='first order (ERK(4))'),
          Line2D([], [], color=GRAY, ls='-', marker='o', label='interface'),
          Line2D([], [], color=GRAY, ls='--', marker='o', mfc='white', label='free surface'),
          Line2D([], [], color=GRAY, ls='-', marker='s', mfc='white', label='clusters measured by their partner'),
          Line2D([], [], color=GRAY, ls='-', marker='^', mfc='white', label=r'$\vartheta_M = 0.8$'),
          Line2D([], [], color=GREEN, ls=':', marker='D', mfc='white', label=r'interface, first order, $\vartheta = 0.3$')]
    fig.legend(handles=hs, loc='upper center', bbox_to_anchor=(0.5, 0.0), ncol=4, fontsize=6.3)
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'cfl_meshes.pdf'))
    plt.close(fig)


def fig_cfl_contrast(res, out):
    ratios = (0.001, 0.01, 0.1, 1, 10, 100, 1000)
    variants = (('adapt', 'final method (adapted weights)', BLACK, '*'), ('final', 'without adaptation', GRAY, 'o'),
                ('th03', r'$\vartheta = 0.3$', BLUE, 's'),
                ('bem03', r'[BEM]: jump in the softer medium, $\vartheta = 0.3$', RED, '^'),
                ('up', 'upwind interface states', GREEN, 'D'))
    fig, axes = plt.subplots(2, 2, figsize=(7.0, 4.8), sharex=True)
    for r, f in enumerate((2, 1)):
        u1 = dt_crit(os.path.join(res, 'cfl_contrast', f'f{f}_u1', 'cfl.txt'))
        for c, fam in enumerate(('rho', 'mod')):
            ax = axes[r, c]
            for v, lab, col, mk in variants:
                xs, ys = [], []
                for x in ratios:
                    u2 = dt_crit(os.path.join(res, 'cfl_contrast', f'{fam}_r{x:g}_f{f}_u2', 'cfl.txt'))
                    vals = []
                    for d in glob.glob(os.path.join(res, 'cfl_contrast', f'{fam}_r{x:g}_f{f}_{v}_R*')):
                        vals += [w / min(u1[k], u2[k]) for k, w in dt_crit(os.path.join(d, 'cfl.txt')).items()
                                 if k in u1 and k in u2]
                    if vals:
                        xs.append(x)
                        ys.append(min(vals))
                if xs:
                    ax.semilogx(xs, ys, color=col, marker=mk, lw=1.0, label=lab)
            ax.axhline(1.0, color=GRAY, lw=0.8, ls=':')
            tag(ax, ('second order' if f == 2 else 'first order') + ', ' +
                (r'density contrast $\rho^2/\rho^1$' if fam == 'rho' else r'stiffness contrast $\mu^2/\mu^1$'),
                loc='lower left')
            if r == 1:
                ax.set_xlabel(r'$\rho^2/\rho^1$' if fam == 'rho' else r'$\mu^2/\mu^1 = \lambda^2/\lambda^1$')
    seen = {}
    for ax in axes.flat:
        for hh, ll in zip(*ax.get_legend_handles_labels()):
            seen.setdefault(ll, hh)
    labs = [lab for _, lab, _, _ in variants if lab in seen]
    fig.legend([seen[x] for x in labs], labs, loc='upper center', bbox_to_anchor=(0.5, 0.0), ncol=2, fontsize=6.5)
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'cfl_contrast.pdf'))
    plt.close(fig)


# ------------------------------------------------------------- robustness
def fig_cut(res, out):
    """errors along the sweep of the cuts: second order (interface, free surface) with eta_N = 20 (k+1)^2
    (filled markers) and the value 20 of [BEM] (open markers, dotted), first order"""
    def sweep_errors(pre):
        xs, ys = [], []
        for i, R in enumerate(RS):
            rows = read_errors(os.path.join(res, 'cut', f'{pre}_R{i:02d}', 'wave_errors.txt'))
            if rows:
                xs.append(R)
                ys.append(combined(rows[-1], 0))
        return xs, ys

    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.6), sharey=False)
    for ax, (pb, pname) in zip(axes[:2], PBS):
        for k in (2, 3):
            col, mk = KSTY[k]
            for pre, ls, op in ((f'{pb}_f2_k{k}', '-', False), (f'{pb}_f2_k{k}_etaN20', ':', True)):
                xs, ys = sweep_errors(pre)
                if xs:
                    ax.semilogy(xs, ys, color=col, marker=mk, ms=2.5, ls=ls, mfc='white' if op else col, mec=col)
        tag(ax, f'{pname}, second order', loc='upper left')
    ax = axes[2]
    for pb, ls in (('solid2', '-'), ('free', '--')):
        for k in (2, 3):
            col, mk = KSTY[k]
            xs, ys = sweep_errors(f'{pb}_f1_k{k}')
            if xs:
                ax.semilogy(xs, ys, color=col, marker=mk, ms=2.5, ls=ls, mfc='white' if pb == 'free' else col, mec=col)
    tag(ax, 'first order', loc='upper left')
    for ax in axes:
        ax.set_xlabel('radius $R$')
        lo, hi = ax.get_ylim()
        ax.set_ylim(lo, hi * 10)
    hs = [Line2D([], [], color=KSTY[k][0], marker=KSTY[k][1], label=f'$k={k}$') for k in (2, 3)]
    hs += [Line2D([], [], color=GRAY, ls='-', label=r'$\eta_{\mathcal{N}} = 20(k+1)^2$'),
           Line2D([], [], color=GRAY, ls=':', marker='o', mfc='white', label=r'$\eta_{\mathcal{N}} = 20$ [BEM]'),
           Line2D([], [], color=GRAY, ls='-', label='first order: interface'),
           Line2D([], [], color=GRAY, ls='--', marker='o', mfc='white', label='first order: free surface')]
    fig.legend(handles=hs, loc='upper center', bbox_to_anchor=(0.5, 0.0), ncol=6, fontsize=6.3)
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'cut.pdf'))
    plt.close(fig)


def fig_contrast(res, out):
    ratios = (0.001, 0.01, 0.1, 1, 10, 100, 1000)
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.8))
    for ax, f in zip(axes, (2, 1)):
        for fam, ls in (('rho', '-'), ('mod', '--')):
            for k in (1, 2, 3):
                xs, e1, e2 = [], [], []
                for x in ratios:
                    rows = read_errors(os.path.join(res, 'contrast', f'{fam}_r{x:g}_f{f}_k{k}', 'wave_errors.txt'))
                    if rows:
                        xs.append(x)
                        e1.append(rows[-1]['e'][2])
                        e2.append(rows[-1]['e'][0])
                if xs:
                    col, mk = KSTY[k]
                    ax.loglog(xs, e1, color=col, marker=mk, ls=ls)
                    ax.loglog(xs, e2, color=col, marker=mk, ls=ls, mfc='white', alpha=0.6)
        ax.set_xlabel('contrast')
        tag(ax, 'second order' if f == 2 else 'first order', loc='upper right')
    legend_ks(axes[0], (1, 2, 3), extra=(Line2D([], [], color=GRAY, ls='-', label=r'$\rho^2/\rho^1$'),
                                         Line2D([], [], color=GRAY, ls='--', label=r'$\mu^2/\mu^1$')), loc='lower left')
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'contrast.pdf'))
    plt.close(fig)


# ------------------------------------------------------------ Gar6more2D
def load_sensors(p):
    """sensors.txt (t, then the velocity components of each sensor), without an incomplete last line"""
    rows = [l.split() for l in open(p) if l.strip()]
    n = len(rows[0])
    return np.array([[float(x) for x in r] for r in rows if len(r) == n])


def fig_traces(res, out, refdir):
    import wave_gar6more_elastic as g6
    for case in ('lamb', 'bilayer'):
        sens = g6.sensor_points(case)
        fig, axes = plt.subplots(2, len(sens), figsize=(7.2, 4.0), sharex=True)
        for j, (name, pt) in enumerate(sens):
            try:
                ref = g6.load(refdir, case, name)
            except FileNotFoundError:
                continue
            tr = np.array(ref['t'])
            for c, key in enumerate(('vx', 'vy')):
                ax = axes[c, j]
                ax.plot(tr, ref[key], color=BLACK, lw=1.6, label='Gar6more2D')
                for f, col, ls in ((2, BLUE, '--'), (1, RED, ':')):
                    p = os.path.join(res, case, f'f{f}_N080', 'sensors.txt')
                    if not os.path.exists(p):
                        continue
                    D = load_sensors(p)
                    ax.plot(D[:, 0], D[:, 1 + 2 * j + c], color=col, ls=ls, lw=1.1,
                            label='second order' if f == 2 else 'first order')
                ax.set_xlim(0, g6.T_END)
                tag(ax, f'{name}, ${"v_x" if c == 0 else "v_y"}$', loc='upper right')
                if c == 1:
                    ax.set_xlabel('$t$')
        axes[0, 0].legend(fontsize=6, loc='lower left')
        fig.tight_layout()
        fig.savefig(os.path.join(out, f'{case}_traces.pdf'))
        plt.close(fig)


def trace_errors(res, refdir):
    """per sensor: maximum difference of the velocity components over t in [0.05, T_CMP], relative to the
    maximum of the reference velocity components at the sensor"""
    import wave_gar6more_elastic as g6
    out = {}
    for case in ('lamb', 'bilayer'):
        for d in sorted(glob.glob(os.path.join(res, case, 'f*_N*'))):
            p = os.path.join(d, 'sensors.txt')
            if not os.path.exists(p):
                continue
            D = load_sensors(p)
            errs = []
            for j, (name, _) in enumerate(g6.sensor_points(case)):
                ref = g6.load(refdir, case, name)
                tr = np.array(ref['t'])
                m = (tr >= 0.05) & (tr <= min(g6.T_CMP, D[-1, 0]))
                vmax = max(np.max(np.abs(np.array(ref[key])[m])) for key in ('vx', 'vy'))
                e = 0.0
                for c, key in enumerate(('vx', 'vy')):
                    rv = np.array(ref[key])
                    o = np.interp(tr, D[:, 0], D[:, 1 + 2 * j + c])
                    e = max(e, np.max(np.abs(o[m] - rv[m])) / vmax)
                errs.append(e)
            out[(case, os.path.basename(d))] = errs
    return out


def snapshots(files, path, clip=0.35, ncol=3, outline=None):
    snaps = [read_snapshot(f) for f in files]
    vm = max(np.sqrt((sn[3]**2).sum(axis=0)).max() for sn in snaps)
    nrow = (len(snaps) + ncol - 1) // ncol
    fig, axes = plt.subplots(nrow, ncol, figsize=(7.0, 2.4 * nrow), squeeze=False)
    for ax, (t, mask, pres, vel) in zip(axes.flat, snaps):
        ax.grid(False)
        vmag = np.sqrt((vel**2).sum(axis=0))
        im = ax.imshow(np.ma.masked_where(mask < 0.5, vmag), origin='lower', extent=(0, 1, 0, 1), cmap='magma',
                       vmin=0, vmax=clip * vm, interpolation='bilinear')
        if outline is not None:
            X, Y = np.meshgrid(np.linspace(0, 1, 600), np.linspace(0, 1, 600))
            ax.contour(X, Y, outline(X, Y), levels=[0.0], colors='w', linewidths=0.6)
        ax.set_title(f'$t = {t:.2f}$')
        ax.set_xticks([])
        ax.set_yticks([])
    for ax in axes.flat[len(snaps):]:
        ax.axis('off')
    fig.subplots_adjust(left=0.02, right=0.87, top=0.93, bottom=0.03, wspace=0.05, hspace=0.18)
    cv = fig.add_axes([0.89, 0.1, 0.015, 0.8])
    fig.colorbar(im, cax=cv).set_label('velocity magnitude', fontsize=7)
    fig.savefig(path, dpi=200)
    plt.close(fig)


def fig_app(res, out):
    key = lambda s: int(s.split('_')[-1].split('.')[0])
    from wave_figures import level_set_any_2d

    def flower(X, Y):
        th = np.arctan2(Y - 0.5, X - 0.5)
        return (X - 0.5)**2 + (Y - 0.5)**2 - 0.25**2 + 0.03 * np.cos(8 * th)

    for run, name, ls in ((os.path.join('lamb', 'f1_N160'), 'lamb_snapshots', lambda X, Y: level_set_any_2d(9, X, Y)),
                          (os.path.join('app', 'cavity'), 'app_cavity', flower),
                          (os.path.join('app', 'inclusion'), 'app_inclusion', flower)):
        files = sorted(glob.glob(os.path.join(res, run, 'snapshot_*.bin')), key=key)
        if files:
            snapshots(files, os.path.join(out, f'{name}.pdf'), outline=ls)


# ------------------------------------------------------------------ mesh
def fig_mesh(res, out, box=(0.08, 0.52, 0.08, 0.52), R=1.0 / 3.0):
    """cut mesh of the interface (N = 20): ill-cut subcells (dark) and their
    partners (arrows), thin subcells tied by the mass (dashed arrows), for the
    thresholds 0.3 and 0.5"""
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.6))
    n = 600
    X, Y = np.meshgrid(np.linspace(box[0], box[1], n), np.linspace(box[2], box[3], n))
    inside = (X - 0.5)**2 + (Y - 0.5)**2 < R**2
    for ax, (run, title) in zip(axes, (('solid2_th03', r'$\vartheta = 0.3$'), ('solid2', r'$\vartheta = 0.5$'))):
        ax.grid(False)
        p = os.path.join(res, 'mesh', run, 'elements_l1.txt')
        if not os.path.exists(p):
            ax.axis('off')
            continue
        cells, itf, elems = read_elements(p)

        def centroid(v, side_in):
            lo, hi = v.min(axis=0), v.max(axis=0)
            s = np.linspace(0, 1, 41)
            px, py = np.meshgrid(lo[0] + s * (hi[0] - lo[0]), lo[1] + s * (hi[1] - lo[1]))
            ins = ((px - 0.5)**2 + (py - 0.5)**2 < R**2) == side_in
            return np.array([px[ins].mean(), py[ins].mean()])

        shade = inside.astype(float)
        for E in elems:
            if not E['ill']:
                continue
            v = cells[E['members'][0]]
            lo, hi = v.min(axis=0), v.max(axis=0)
            side_in = E['side'].startswith('neg') or E['side'] == 'negative' or E['side'] == '0'
            inc = (X >= lo[0]) & (X <= hi[0]) & (Y >= lo[1]) & (Y <= hi[1]) & (inside == side_in)
            shade[inc] += 2.0
        ax.contourf(X, Y, shade, levels=[-0.5, 0.5, 1.5, 2.5, 3.5], colors=['#dbe9f6', '#f3dfc6', '#7fb0dd', '#d99b5a'])
        for c, v in cells.items():
            vv = np.vstack([v, v[:1]])
            ax.plot(vv[:, 0], vv[:, 1], color='0.55', lw=0.4)
        for c, pp in itf.items():
            o = np.argsort(np.arctan2(pp[:, 1] - 0.5, pp[:, 0] - 0.5))
            ax.plot(pp[o, 0], pp[o, 1], 'k', lw=1.2)
        for E in elems:
            if E['partner'] < 0:
                continue
            side_in = E['side'].startswith('neg') or E['side'] == 'negative' or E['side'] == '0'
            S = centroid(cells[E['members'][0]], side_in)
            T = centroid(cells[elems[E['partner']]['members'][0]], side_in)
            ax.annotate('', xy=T, xytext=S, arrowprops=dict(arrowstyle='-|>', color='k', lw=0.8 if E['ill'] else 0.6,
                                                             ls='-' if E['ill'] else '--', shrinkA=0, shrinkB=0,
                                                             mutation_scale=6))
        ax.set_title(title)
        ax.set_xlim(box[0], box[1])
        ax.set_ylim(box[2], box[3])
        ax.set_aspect('equal')
        ax.set_xticks([])
        ax.set_yticks([])
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'mesh.pdf'))
    plt.close(fig)


def fig_cap(capdir, out, lam_d=280.6179516699):
    """computer-assisted proof (Appendix B): certified margin of the boxes of (phi, u), i.e. the smallest lower
    bound of lambda_D - lambda_G over the groups of the box (Gershgorin), relative to lambda_D, for the chart u
    (all angles); the boxes where only the cells alone remained (certified in their own coordinates) are gray"""
    import json
    from matplotlib.collections import PatchCollection
    from matplotlib.patches import Rectangle
    col0 = math.radians(0.2) + 1e-15      # first column of the chart u at small angles, redone (small/u_phi0)
    load = lambda f: [json.loads(l) for l in open(f)] if os.path.exists(f) else []
    recs = []
    for f in sorted(glob.glob(os.path.join(capdir, 'full3', '*.jsonl'))):
        recs += load(f)
    recs += [r for r in load(os.path.join(capdir, 'small', 'u.jsonl')) if r['box'][1] > col0]
    recs += load(os.path.join(capdir, 'small', 'u_phi0.jsonl'))
    recs += [r for r in load(os.path.join(capdir, 'repair.jsonl')) if r['box'][1] > col0]
    for f in ('special.jsonl', 'special2.jsonl'):
        recs += load(os.path.join(capdir, f))
    recs = [r for r in recs if not r.get('fail')]
    if not recs:
        return
    fig, ax = plt.subplots(1, 1, figsize=(6.0, 3.2))
    rects, vals = [], []
    for r in recs:
        p0, p1, u0, u1 = r['box']
        rects.append(Rectangle((math.degrees(p0), u0), math.degrees(p1 - p0), u1 - u0))
        # no slack: only cells alone (or no feasible branch) were left in the box
        vals.append(r['slack'] / lam_d if r.get('slack') else float('nan'))
    import numpy as np
    vals = np.array(vals)
    cmap = plt.get_cmap('viridis').copy()
    cmap.set_bad('0.75')
    pc = PatchCollection(rects, cmap=cmap, edgecolor='none')
    pc.set_rasterized(True)
    pc.set_array(np.ma.masked_invalid(np.clip(vals, 0, 0.2)))
    pc.set_clim(0, 0.2)
    ax.add_collection(pc)
    ax.set_xlim(0, 45)
    ax.set_ylim(-1, 1)
    ax.set_xlabel(r'angle $\varphi$ (degrees)')
    ax.set_ylabel('offset $u$ of the line in the root cell')
    cb = fig.colorbar(pc, ax=ax)
    cb.set_label(r'certified margin $/\lambda_D$')
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'cap_margin.pdf'), dpi=300)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('results')
    ap.add_argument('figures')
    ap.add_argument('--only', default='mesh,conv2d,total,conv3d,cfl,contrast,cut,traces,app')
    ap.add_argument('--gar6more', default=os.path.expanduser('~/Github/Diskpp/wave_work/gar6more/elastic'))
    ap.add_argument('--cap', default=os.path.expanduser('~/Github/Diskpp/wave_work/feasibility/proof'),
                    help='results of the computer-assisted proof (cap/run_proof.py)')
    a = ap.parse_args()
    os.makedirs(a.figures, exist_ok=True)
    paper_style()
    only = a.only.split(',')
    if 'mesh' in only:
        fig_mesh(a.results, a.figures)
    if 'conv2d' in only:
        fig_conv2d(a.results, a.figures)
    if 'total' in only:
        fig_total(a.results, a.figures)
    if 'conv3d' in only:
        fig_conv3d(a.results, a.figures)
    if 'cfl' in only:
        fig_cfl(a.results, a.figures)
        fig_cfl_meshes(a.results, a.figures)
        fig_cfl_contrast(a.results, a.figures)
    if 'contrast' in only:
        fig_contrast(a.results, a.figures)
    if 'cut' in only:
        fig_cut(a.results, a.figures)
    if 'traces' in only:
        fig_traces(a.results, a.figures, a.gar6more)
        for k, v in trace_errors(a.results, a.gar6more).items():
            print('traces', k, ' '.join(f'{x:.1e}' for x in v))
    if 'app' in only:
        fig_app(a.results, a.figures)
    if 'cap' in only:
        fig_cap(a.cap, a.figures)


if __name__ == '__main__':
    main()
