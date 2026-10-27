#!/usr/bin/env python3
"""Figures of the preprint on unfitted HHO methods for elasto-acoustic waves,
from the results of run_wave_paper.py (style of the LTS-HHO and BVC
preprints: Computer Modern, observed orders on the segments, dashed gray
reference slopes, red / blue / black).

usage: wave_figures.py RESULTS_DIR FIGURES_DIR [--only mesh,conv2d,total,conv3d,ricker,cfl,cflfinal,cflval,cut,
                                                   contrast,geom,energy,fe,app] [--cfl-final DIR]
"""
import argparse
import glob
import math
import os
import re
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

RED, BLUE, BLACK, GREEN, GRAY = '#ac1117', '#1764ab', '#000000', '#238b45', '#666666'
KSTY = {1: (BLACK, 'o'), 2: (RED, '^'), 3: (BLUE, 'D'), 4: (GREEN, 's')}
METHODS = (('agglo', '-', 'agglomeration', False), ('ext', '--', 'extension', True))
FIELDS1 = (r'$\|p-p_{\mathcal{T}}\|$, fluid', r'$\|\mathbf{v}^{\rm F}-\mathbf{v}_{\mathcal{T}}\|$, fluid',
           r'$\|\mathbf{v}^{\rm S}-\mathbf{v}_{\mathcal{T}}\|$, solid', r'$\|\mathbb{s}-\mathbb{s}_{\mathcal{T}}\|$, solid')
FIELDS2 = (r'$\|u-u_{\mathcal{T}}\|$, fluid', r'$\|\partial_t u-\partial_t u_{\mathcal{T}}\|$, fluid',
           r'$\|\mathbf{u}-\mathbf{u}_{\mathcal{T}}\|$, solid',
           r'$\|\partial_t\mathbf{u}-\partial_t\mathbf{u}_{\mathcal{T}}\|$, solid')


def paper_style():
    plt.rcParams.update({
        'font.family': 'serif', 'font.serif': ['cmr10'], 'mathtext.fontset': 'cm',
        'axes.formatter.use_mathtext': True, 'axes.unicode_minus': False,
        'font.size': 8, 'axes.labelsize': 9, 'xtick.labelsize': 8, 'ytick.labelsize': 8, 'legend.fontsize': 7,
        'axes.titlesize': 8.5,
        'figure.facecolor': 'white', 'axes.facecolor': 'white', 'savefig.facecolor': 'white',
        'axes.edgecolor': 'black', 'axes.linewidth': 0.8,
        'axes.grid': True, 'axes.grid.which': 'major', 'grid.linestyle': ':', 'grid.color': '#999999',
        'grid.linewidth': 0.7, 'axes.axisbelow': True,
        'lines.linewidth': 1.3, 'lines.markersize': 4.0,
        'legend.frameon': True, 'legend.fancybox': False, 'legend.edgecolor': '#999999', 'legend.framealpha': 1.0,
        'legend.borderpad': 0.4, 'legend.handlelength': 2.2,
        'axes.titlelocation': 'left', 'savefig.bbox': 'tight', 'savefig.dpi': 300,
    })


def tag(ax, text, loc='upper left'):
    x, ha = (0.04, 'left') if 'left' in loc else (0.96, 'right')
    y, va = (0.95, 'top') if 'upper' in loc else ((0.5, 'center') if loc.startswith('center') else (0.05, 'bottom'))
    ax.text(x, y, text, transform=ax.transAxes, ha=ha, va=va, fontsize=7.5, zorder=6,
            bbox=dict(boxstyle='round,pad=0.35', facecolor='white', edgecolor='#999999', linewidth=0.8))


def curve(ax, h, e, color, marker, ls='-', open_marker=False, orders=None, label=None):
    """error e against h, observed order written on each segment ('above' / 'below')"""
    o = np.argsort(h)
    h, e = np.asarray(h)[o], np.asarray(e)[o]
    keep = e > 0
    h, e = h[keep], e[keep]
    if len(h) == 0:
        return
    ax.loglog(h, e, color=color, marker=marker, linestyle=ls, label=label, zorder=3,
              markerfacecolor='white' if open_marker else color, markeredgecolor=color, markeredgewidth=1.0)
    if orders:
        up = orders == 'above'
        for i in range(len(h) - 1):
            p = math.log(e[i + 1] / e[i]) / math.log(h[i + 1] / h[i])
            ax.annotate(f'{p:.2f}', (math.sqrt(h[i] * h[i + 1]), math.sqrt(e[i] * e[i + 1])),
                        xytext=(-4, 3) if up else (4, -3), textcoords='offset points',
                        ha='right' if up else 'left', va='bottom' if up else 'top', color=color, fontsize=5.8,
                        zorder=4)


def ref_slope(ax, h, e, p, factor=0.25):
    """dashed gray reference line of slope p below the points (h, e)"""
    pts = [(a, b) for a, b in zip(h, e) if b > 0]
    if not pts:
        return
    c = min(b / a**p for a, b in pts) * factor
    lo, hi = min(a for a, _ in pts), max(a for a, _ in pts)
    hs = np.array([lo / 1.1, hi * 1.1])
    ax.loglog(hs, c * hs**p, linestyle='--', color=GRAY, linewidth=0.9, zorder=2)
    ax.annotate(f'{p}', (hs[0], c * hs[0]**p), xytext=(-3, 0), textcoords='offset points', ha='right',
                va='center', color=GRAY, fontsize=6.5)


def fig_legend(fig, ks, extra=(), methods=True, y=-0.02):
    hs = [Line2D([], [], color=KSTY[k][0], marker=KSTY[k][1], label=f'$k={k}$') for k in ks]
    if methods:
        hs += [Line2D([], [], color=GRAY, ls='-', marker='o', mfc=GRAY, label='agglomeration'),
               Line2D([], [], color=GRAY, ls='--', marker='o', mfc='white', label='extension')]
    hs += list(extra)
    fig.legend(handles=hs, loc='upper center', bbox_to_anchor=(0.5, y), ncol=len(hs), fontsize=7,
               handlelength=2.6)


def legend_k(ax, ks, loc='lower right', methods=True):
    hs = [Line2D([], [], color=KSTY[k][0], marker=KSTY[k][1], label=f'$k={k}$') for k in ks]
    if methods:
        hs += [Line2D([], [], color=GRAY, ls='-', marker='o', mfc=GRAY, label='agglomeration'),
               Line2D([], [], color=GRAY, ls='--', marker='o', mfc='white', label='extension')]
    ax.legend(handles=hs, loc=loc, fontsize=6.5, ncol=2 if methods else 1, handlelength=2.6)


def read_errors(path):
    """wave_errors.txt: k level h dt steps e1 e2 e3 e4"""
    rows = []
    if not os.path.exists(path):
        return rows
    for l in open(path):
        if l.startswith('#') or not l.strip():
            continue
        t = l.split()
        rows.append(dict(k=int(t[0]), l=int(t[1]), h=float(t[2]), dt=float(t[3]), e=[float(x) for x in t[5:9]]))
    return rows


def read_out(path):
    """per level: time loop, assembly, face iterations (out.txt of a convergence run)"""
    info = {}
    if not os.path.exists(path):
        return info
    for l in open(path):
        m = re.search(r'k = (\d+), l = (\d+).*?assembly ([0-9.e+-]+) s, time loop ([0-9.e+-]+) s', l)
        if not m:
            continue
        d = dict(asm=float(m.group(3)), loop=float(m.group(4)))
        it = re.search(r'face iterations: ([0-9.]+) its on average, max (\d+)', l)
        if it:
            d['its'], d['itmax'] = float(it.group(1)), int(it.group(2))
        info[(int(m.group(1)), int(m.group(2)))] = d
    return info


def fix_ticks(ax, axis='x'):
    """plain labels for the minor ticks 2, 3, 5 x 10^n of a logarithmic axis (few decades)"""
    from matplotlib.ticker import FuncFormatter, NullFormatter

    def fmt(x, _):
        m = f'{x:.1e}'
        return f'{x:g}' if m[0] in '235' and m[1:3] == '.0' else ''
    a = ax.xaxis if axis == 'x' else ax.yaxis
    lo, hi = (ax.get_xlim() if axis == 'x' else ax.get_ylim())
    if hi / lo < 30:
        a.set_minor_formatter(FuncFormatter(fmt))
    else:
        a.set_minor_formatter(NullFormatter())


def conv_panel(ax, data, field, ks, order, orders=True):
    allh, alle = [], []
    for m, ls, _, op in METHODS:
        for k in ks:
            rows = data.get((m, k), [])
            if len(rows) < 2:
                continue
            h = [r['h'] for r in rows]
            e = [r['e'][field] for r in rows]
            col, mk = KSTY[k]
            curve(ax, h, e, col, mk, ls, op, 'above' if (orders and m == 'agglo') else None)
            if m == 'agglo':
                allh.append(h)
                alle.append(e)
    for k, h, e in zip(ks, allh, alle):
        ref_slope(ax, h[-3:] if len(h) > 3 else h, e[-3:] if len(e) > 3 else e, order(k), factor=0.15)
    ax.set_xlabel('$h$')
    fix_ticks(ax)


def fig_conv2d(res, out, group='conv2d', forms=(1, 2), ks=(1, 2, 3, 4)):
    for f in forms:
        names = FIELDS1 if f == 1 else FIELDS2
        data = {}
        for m, _, _, _ in METHODS:
            for k in ks:
                data[(m, k)] = read_errors(os.path.join(res, group, f'f{f}_{m}_k{k}', 'wave_errors.txt'))
        if not any(data.values()):
            continue
        fig, axes = plt.subplots(2, 2, figsize=(7.0, 6.4))
        order = (lambda k: k + 1) if f == 1 else (lambda k: k + 2)
        for ax, i in zip(axes.flat, range(4)):
            conv_panel(ax, data, i, ks, order)
            tag(ax, names[i])
        legend_k(axes[1, 1], ks)
        fig.tight_layout()
        fig.savefig(os.path.join(out, f'{group}_f{f}.pdf'))
        plt.close(fig)


def fig_total(res, out):
    """convergence of the fully discrete schemes (sinusoidal solution, dt ~ h):
    L2 error of the primal variables, fluid and solid together"""
    base = os.path.join(res, 'total')
    if not os.path.isdir(base):
        return
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.3))
    for m, ls, _, op in METHODS:
        rows = read_errors(os.path.join(base, f'f2_{m}_k2_leapfrog', 'wave_errors.txt'))
        if len(rows) >= 2:
            h = [r['h'] for r in rows]
            e = [math.hypot(r['e'][0], r['e'][2]) for r in rows]
            curve(axes[0], h, e, KSTY[2][0], KSTY[2][1], ls, op, 'above' if m == 'agglo' else None)
            if m == 'agglo':
                ref_slope(axes[0], h[-3:], e[-3:], 2, factor=0.3)
        for k, sch in ((1, 2), (2, 3), (3, 4)):
            rows = read_errors(os.path.join(base, f'f1_{m}_k{k}_erk{sch}', 'wave_errors.txt'))
            if len(rows) >= 2:
                h = [r['h'] for r in rows]
                e = [math.hypot(r['e'][0], r['e'][2]) for r in rows]
                curve(axes[1], h, e, KSTY[k][0], KSTY[k][1], ls, op, 'above' if m == 'agglo' else None)
                if m == 'agglo':
                    ref_slope(axes[1], h[-3:], e[-3:], k + 1, factor=0.2)
    tag(axes[0], 'second order, leapfrog, $k=2$')
    tag(axes[1], 'first order, ERK$(k+1)$')
    for ax in axes:
        ax.set_xlabel('$h$')
        fix_ticks(ax)
    axes[0].set_ylabel('$L^2$ error of the primal variables at $T_{\\rm f}$')
    hs = [Line2D([], [], color=KSTY[k][0], marker=KSTY[k][1], label=f'$k={k}$') for k in (1, 2, 3)]
    hs += [Line2D([], [], color=GRAY, ls='-', marker='o', mfc=GRAY, label='agglomeration'),
           Line2D([], [], color=GRAY, ls='--', marker='o', mfc='white', label='extension')]
    axes[1].legend(handles=hs, loc='lower right', fontsize=6.5)
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'conv_total.pdf'))
    plt.close(fig)


def fig_conv3d(res, out):
    for f in (1, 2):
        names = FIELDS1 if f == 1 else FIELDS2
        fig, axes = plt.subplots(2, 2, figsize=(7.0, 6.4))
        for row, (M, mname) in enumerate(((3, 'hexahedra'), (4, 'tetrahedra'))):
            data = {}
            for m, _, _, _ in METHODS:
                for k in (1, 2, 3):
                    rows = []
                    for d in sorted(glob.glob(os.path.join(res, 'conv3d', f'M{M}_f{f}_{m}_k{k}_N*'))):
                        rows += read_errors(os.path.join(d, 'wave_errors.txt'))
                    data[(m, k)] = sorted(rows, key=lambda r: r['h'])
            order = (lambda k: k + 1) if f == 1 else (lambda k: k + 2)
            for col, i in enumerate((0, 2)):
                ax = axes[row, col]
                conv_panel(ax, data, i, (1, 2, 3), order)
                tag(ax, f'{mname}: {names[i]}')
        legend_k(axes[1, 1], (1, 2, 3))
        fig.tight_layout()
        fig.savefig(os.path.join(out, f'conv3d_f{f}.pdf'))
        plt.close(fig)


# ----------------------------------------------------------------- Ricker

def ricker_sensors():
    import wave_gar6more as g6
    return g6


def load_traces(d):
    p = os.path.join(d, 'sensors.txt')
    if not os.path.exists(p):
        return None
    try:
        a = np.loadtxt(p)
    except ValueError:
        return None
    return a if a.ndim == 2 and len(a) > 2 else None


def trace_columns(g6):
    """columns of sensors.txt: (sensor, field) -> column (fluid: p; solid: vx, vy)"""
    cols, c = {}, 1
    for name, _, fluid in g6.sensor_points():
        if fluid:
            cols[(name, 'p')] = c
            c += 1
        else:
            cols[(name, 'vx')] = c
            cols[(name, 'vy')] = c + 1
            c += 2
    return cols


def trace_error(a, ref, g6, T=None):
    """relative L2(0,T) error over all the sensors and fields"""
    from scipy.interpolate import CubicSpline
    cols = trace_columns(g6)
    t = a[:, 0]
    T = T or g6.T_END
    sel = t <= T - 1e-3
    num = den = 0.0
    for (s, f), c in cols.items():
        r = ref[s]
        y = CubicSpline(r['t'], r[f])(t[sel])
        num += np.trapz((a[sel, c] - y)**2, t[sel])
        den += np.trapz(y**2, t[sel])
    return math.sqrt(num / den)


def fig_ricker(res, out, refdir):
    g6 = ricker_sensors()
    ref = {s: g6.load(refdir, s) for s, _, _ in g6.sensor_points()}
    base = os.path.join(res, 'ricker')
    # traces: reference and HHO (k = 3, N = 40, both formulations and both
    # stabilizations); bottom: zoom on the late, weaker arrivals
    fig, axes = plt.subplots(2, 3, figsize=(7.2, 4.6))
    cols = trace_columns(g6)
    t_n = g6.frame()[1]
    panels = (('Sf', 'p', r'$p$ at $S_1$ (fluid)'), ('Ss', 'vn', r'$\mathbf{v}^{\rm S}{\cdot}\mathbf{n}_\Gamma$ at $S_2$ (solid)'),
              ('Sf2', 'p', r'$p$ at $S_3$ (fluid)'))

    def field(a, s, f):
        if f == 'vn':
            return a[:, cols[(s, 'vx')]] * t_n[0] + a[:, cols[(s, 'vy')]] * t_n[1]
        return a[:, cols[(s, f)]]

    def rfield(r, f):
        if f == 'vn':
            return np.array(r['vx']) * t_n[0] + np.array(r['vy']) * t_n[1]
        return np.array(r[f])

    runs = (('f2_agglo_k3_N040', BLUE, '--', 'second order, agglomeration'),
            ('f2_ext_k3_N040', BLUE, ':', 'second order, extension'),
            ('f1_agglo_k3_N040', RED, '--', 'first order, agglomeration'),
            ('f1_ext_k3_N040', RED, ':', 'first order, extension'))
    zoom = (0.2, g6.T_END)
    for j, (s, f, title) in enumerate(panels):
        rt, ry = np.array(ref[s]['t']), rfield(ref[s], f)
        for row in (0, 1):
            ax = axes[row, j]
            sel = rt <= g6.T_END
            ax.plot(rt[sel], ry[sel], color=BLACK, lw=1.8, label='Gar6more2D')
            for run, col, ls, lab in runs:
                a = load_traces(os.path.join(base, run))
                if a is not None:
                    ax.plot(a[:, 0], field(a, s, f), color=col, ls=ls, lw=1.1, label=lab)
            if row == 0:
                ax.set_title(title)
            else:
                ax.set_xlim(*zoom)
                m = (rt >= zoom[0]) & (rt <= zoom[1])
                lo, hi = ry[m].min(), ry[m].max()
                ax.set_ylim(lo - 0.1 * (hi - lo), hi + 0.1 * (hi - lo))
                ax.set_xlabel('$t$')
    axes[0, 0].legend(loc='upper right', fontsize=5.5)
    tag(axes[0, 2], '$k=3$, $N=40$', loc='upper right')
    tag(axes[1, 2], 'zoom', loc='upper right')
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'ricker_traces.pdf'))
    plt.close(fig)

    # (3) snapshots
    run = os.path.join(base, 'f1_agglo_k3_N160')
    files = sorted(glob.glob(os.path.join(run, 'snapshot_*.bin')), key=lambda s: int(s.split('_')[-1].split('.')[0]))
    if files:
        snapshots_figure([read_snapshot(f) for f in files], os.path.join(out, 'ricker_snapshots.pdf'), clip=0.3,
                         ncol=3, sensors=[(pt, name) for name, pt, _ in g6.sensor_points()], source=g6.source(),
                         labels={'Sf': '$S_1$', 'Ss': '$S_2$', 'Sf2': '$S_3$'})


# -------------------------------------------------------------------- CFL

def read_cfl(path):
    """cfl.txt: f method k l R theta etaM etaN fmin h rho lam cfl_a cfl_b"""
    rows = []
    if os.path.exists(path):
        for l in open(path):
            t = l.split()
            rows.append(dict(f=int(t[0]), m=int(t[1]), k=int(t[2]), R=float(t[4]), th=float(t[5]),
                             etaM=float(t[6]), fmin=float(t[8]), h=float(t[9]), a=float(t[12]), b=float(t[13])))
    return rows


def refined(d):
    """configuration with cells cut twice, locally refined (smaller cells): excluded from the CFL studies"""
    p = os.path.join(d, 'out.txt')
    return os.path.exists(p) and 'does not cut once' in open(p, errors='replace').read()


def cfl_sweep(base, prefix, key='a'):
    out = {}
    for d in sorted(glob.glob(os.path.join(base, prefix + '_R??'))):
        if refined(d):
            continue
        for r in read_cfl(os.path.join(d, 'cfl.txt')):
            out.setdefault(r['k'], []).append((r['R'], r[key], r['fmin']))
    for k in out:
        out[k].sort()
    return out


def fig_cfl(res, out):
    base = os.path.join(res, 'cfl')
    ref = {}
    for tg in ('f1', 'f2', 'f2s'):
        for r in read_cfl(os.path.join(base, f'{tg}_uncut_solid', 'cfl.txt')):
            ref[(tg, r['k'])] = r['a']
    tags = (('f2', r'second order, leapfrog, $\gamma_T=1$'),
            ('f2s', r'second order, leapfrog, $\gamma_T=3\gamma_T^\star$'), ('f1', 'first order, ERK$(4)$'))
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.7), sharey=True)
    for ax, (tg, title) in zip(axes, tags):
        for m, ls, _, op in METHODS:
            sw = cfl_sweep(base, f'{tg}_{m}')
            for k in sorted(sw):
                if (tg, k) not in ref:
                    continue
                R = np.array([x[0] for x in sw[k]])
                c = np.array([x[1] for x in sw[k]]) / ref[(tg, k)]
                col, mk = KSTY[k]
                ax.plot(R, c, color=col, ls=ls, marker=mk, ms=2.6, mfc='white' if op else col, mec=col)
        tag(ax, title, loc='lower left')
        ax.set_xlabel('radius $R$')
        ax.set_ylim(0.15, 1.1)
    axes[0].set_ylabel(r'$\Delta t_{\rm crit}/\Delta t_{\rm crit}^{\rm uncut}$')
    fig.tight_layout()
    fig_legend(fig, (1, 2, 3, 4))
    fig.savefig(os.path.join(out, 'cfl_sweep.pdf'))
    plt.close(fig)

    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.7))
    for ax, tg, title in ((axes[0], 'f2', r'second order, $\gamma_T=1$'), (axes[1], 'f1', 'first order')):
        for m, ls, _, op in METHODS:
            worst = {}
            for th in (0.1, 0.2, 0.3, 0.4, 0.5):
                prefix = f'{tg}_{m}' if th == 0.3 else f'{tg}_{m}_th{th}'
                sw = cfl_sweep(base, prefix)
                for k in sw:
                    worst.setdefault(k, []).append((th, min(x[1] for x in sw[k]) / ref.get((tg, k), np.nan)))
            for k in sorted(worst):
                col, mk = KSTY[k]
                ax.plot([w[0] for w in worst[k]], [w[1] for w in worst[k]], color=col, ls=ls, marker=mk,
                        mfc='white' if op else col, mec=col)
        tag(ax, title, loc='lower right')
        ax.set_xlabel(r'threshold $\vartheta$')
        ax.set_ylim(0, 1.05)
    axes[0].set_ylabel('worst case over the cuts')
    ax = axes[2]
    for tg, ls, title in (('f2', '--', 'second order'), ('f1', '-', 'first order')):
        worst = {}
        for em in (1, 10, 100, 1000, 10000):
            prefix = f'{tg}_ext' if em == 1000 else f'{tg}_ext_eM{em}'
            sw = cfl_sweep(base, prefix)
            for k in sw:
                worst.setdefault(k, []).append((em, min(x[1] for x in sw[k]) / ref.get((tg, k), np.nan)))
        for k in sorted(worst):
            col, mk = KSTY[k]
            ax.loglog([w[0] for w in worst[k]], [w[1] for w in worst[k]], color=col, ls=ls, marker=mk,
                      mfc=col if tg == 'f1' else 'white', mec=col)
    ax.set_xlabel(r'$\eta_M$')
    tag(ax, 'extension: dashed second order,\nsolid first order', loc='lower right')
    fig.tight_layout()
    fig_legend(fig, (1, 2, 3, 4))
    fig.savefig(os.path.join(out, 'cfl_parameters.pdf'))
    plt.close(fig)


# ------------------------------------------- CFL of the final setting

def cfl_worst(base, prefix, key='a'):
    """worst case over the radii of the stable time step, by degree"""
    sw = cfl_sweep(base, prefix, key)
    return {k: min(x[1] for x in v) for k, v in sw.items()}


def fig_cfl_final(res, out):
    """results of runs/final_cfl: sweep of the cuts (final and previous setting), ablations,
    weight of the mass stabilization of the extension, density contrast"""
    base = res
    ref = {}
    for tg in ('f1', 'f2'):
        for r in read_cfl(os.path.join(base, f'{tg}_uncut', 'cfl.txt')):
            ref[(tg, r['k'])] = r['a']
    if not ref:
        # partial results: references of the debugging runs
        dbg = os.path.expanduser('~/Github/Diskpp/wave_work/runs/cfldebug')
        for tg, d in (('f1', 'f1_uncut'), ('f2', 'f2s_uncut')):
            for r in read_cfl(os.path.join(dbg, d, 'cfl.txt')):
                ref[(tg, r['k'])] = r['a']
    titles = (('f2', 'second order, leapfrog'), ('f1', 'first order, ERK$(4)$'))
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.8), sharey=True)
    for ax, (tg, title) in zip(axes, titles):
        for setting, alpha, lw in (('prev', 0.35, 0.8), ('final', 1.0, 1.1)):
            for m, ls, _, op in METHODS:
                sw = cfl_sweep(base, f'{tg}_{m}_{setting}')
                for k in sorted(sw):
                    R = np.array([x[0] for x in sw[k]])
                    c = np.array([x[1] for x in sw[k]]) / ref[(tg, k)]
                    col, mk = KSTY[k]
                    ax.plot(R, c, color=col, ls=ls, marker=mk, ms=2.4, lw=lw, alpha=alpha,
                            mfc='white' if op else col, mec=col)
        tag(ax, title, loc='lower left')
        ax.set_xlabel('radius $R$')
        ax.set_ylim(0.0, 1.12)
    axes[0].set_ylabel(r'$\Delta t_{\rm crit}/\Delta t_{\rm crit}^{\rm uncut}$')
    fig.tight_layout()
    fig_legend(fig, (1, 2, 3, 4))
    fig.savefig(os.path.join(out, 'cfl_sweep.pdf'))
    plt.close(fig)

    # ablations (worst case over the cuts versus k), weight eta_M of the extension, density contrast
    fig, axs = plt.subplots(2, 2, figsize=(7.0, 5.4))
    axes = axs.ravel()
    variants = {'f2': (('final', 'final setting', '-'), ('notm', r'without~\eqref{eq:mthin}', '--'),
                       ('nogc', r'without the cap~\eqref{eq:gamma_cut}', ':'), ('g3', r'$3\gamma_T^\star$', (0, (5, 1, 1, 1))),
                       ('prev', 'previous setting', '-.')),
                'f1': (('final', 'final setting', '-'), ('notm', r'without~\eqref{eq:mthin}', '--'),
                       ('prev', 'previous setting', '-.'))}
    labels = {'final': 'final setting', 'notm': 'no mass stab. of thin subcells', 'nogc': 'no cap of $\\gamma_T$',
              'g3': r'$\gamma_T = 3\gamma_T^\star$', 'prev': 'previous setting'}
    for ax, (tg, title) in zip(axes[:2], titles):
        for v, _, ls in variants[tg]:
            for m, _, _, op in METHODS:
                w = cfl_worst(base, f'{tg}_{m}_{v}')
                ks = sorted(w)
                if not ks:
                    continue
                ax.plot(ks, [w[k] / ref[(tg, k)] for k in ks], color=GRAY if v != 'final' else BLACK, ls=ls,
                        marker='o' if m == 'agglo' else 's', mfc='white' if op else (GRAY if v != 'final' else BLACK),
                        mec=GRAY if v != 'final' else BLACK, ms=3.5)
        ax.set_xlabel('$k$')
        ax.set_xticks((1, 2, 3, 4))
        ax.set_ylim(0, 1.1)
        tag(ax, title, loc='lower left')
    axes[0].set_ylabel('worst case over the cuts')
    hs = [Line2D([], [], color=BLACK if v == 'final' else GRAY, ls=ls, label=labels[v])
          for v, _, ls in variants['f2']]
    hs += [Line2D([], [], color=GRAY, ls='', marker='o', label='agglomeration'),
           Line2D([], [], color=GRAY, ls='', marker='s', mfc='white', label='extension')]
    axes[0].legend(handles=hs, loc='lower right', fontsize=5.6)
    axes[1].set_ylabel('worst case over the cuts')
    ax = axes[2]
    for tg, ls in (('f2', '--'), ('f1', '-')):
        for var, mfc in (('cl', None), ('own', 'white')):
            pts = {}
            for em in (1, 10, 100, 1000):
                w = cfl_worst(base, f'em_{tg}_{var}{em}')
                for k, val in w.items():
                    pts.setdefault(k, []).append((em, val / ref[(tg, k)]))
            for k in sorted(pts):
                col, mk = KSTY[k]
                ax.semilogx([p[0] for p in pts[k]], [p[1] for p in pts[k]], color=col, ls=ls, marker=mk, ms=3,
                            mfc=mfc if mfc else col, mec=col, alpha=1.0 if var == 'cl' else 0.5)
    ax.set_xlabel(r'$\eta_M$')
    ax.set_ylabel('worst case over the cuts')
    ax.set_ylim(0, 1.1)
    tag(ax, 'extension: clusters (filled),\non $T^i$ (open); second\norder dashed, first solid', loc='center left')
    cfl_contrast_panel(axes[3], base)
    fig.tight_layout()
    fig_legend(fig, (1, 2, 3, 4), methods=False)
    fig.savefig(os.path.join(out, 'cfl_parameters.pdf'))
    plt.close(fig)

    # density contrast: worst case over six radii
    fig, ax = plt.subplots(1, 1, figsize=(3.5, 2.8))
    cfl_contrast_panel(ax, base)
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'cfl_contrast.pdf'))
    plt.close(fig)


def cfl_contrast_panel(ax, base):
    """worst case over six radii and both stabilizations of the stable time step versus the density
    contrast (runs/final_cfl2), relative to the uncut mesh with rho_s = rho_f"""
    ref = {}
    for tg in ('f1', 'f2'):
        for r in read_cfl(os.path.join(base, f'{tg}_uncut', 'cfl.txt')):
            ref[(tg, r['k'])] = r['a']
    if not ref:
        dbg = os.path.expanduser('~/Github/Diskpp/wave_work/runs/cfldebug')
        for tg, d in (('f1', 'f1_uncut'), ('f2', 'f2s_uncut')):
            for r in read_cfl(os.path.join(dbg, d, 'cfl.txt')):
                ref[(tg, r['k'])] = r['a']
    ratios = (0.01, 0.1, 1, 10, 100, 1000)
    for prefix, tg, ls, op in (('rho_f2', 'f2', '--', True), ('rho_f1up', 'f1', '-', False),
                               ('rho_f1c', 'f1', ':', False)):
        for k in (1, 2, 3, 4):
            xs, ys = [], []
            for r in ratios:
                vals = []
                for m in ('agglo', 'ext'):
                    for d in glob.glob(os.path.join(base, f'{prefix}_{m}_r{r:g}_R??')):
                        vals += [c['a'] for c in read_cfl(os.path.join(d, 'cfl.txt')) if c['k'] == k]
                if vals:
                    xs.append(r)
                    ys.append(min(vals) / ref[(tg, k)])
            if xs:
                col, mk = KSTY[k]
                ax.semilogx(xs, ys, color=col, ls=ls, marker=mk, mfc='white' if op else col, mec=col, ms=3)
    ax.set_xlabel(r'$\rho^{\rm S}/\rho^{\rm F}$')
    ax.set_ylabel('worst case over the cuts')
    ax.set_ylim(0, 1.1)
    hs = [Line2D([], [], color=GRAY, ls='--', label='second order, leapfrog'),
          Line2D([], [], color=GRAY, ls='-', label='first order, upwind coupling'),
          Line2D([], [], color=GRAY, ls=':', label='first order, centered coupling')]
    hs += [Line2D([], [], color=KSTY[k][0], marker=KSTY[k][1], ls='', label=f'$k={k}$') for k in (1, 2, 3, 4)]
    ax.legend(handles=hs, loc='lower right', fontsize=5.6, ncol=2)


# -------------------------------------------------------- cut, contrast

def fig_cut(res, out):
    base = os.path.join(res, 'cut')
    if not os.path.isdir(base):
        return
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.8), sharey=False)
    for ax, f, (i_f, i_s), title in ((axes[0], 2, (0, 2), 'second order'), (axes[1], 1, (0, 2), 'first order')):
        for m, ls, _, op in METHODS:
            for k in (2, 3):
                pts = []
                for d in glob.glob(os.path.join(base, f'f{f}_{m}_k{k}_R??')):
                    rows = read_errors(os.path.join(d, 'wave_errors.txt'))
                    args = open(os.path.join(d, 'args.txt')).read()
                    R = float(re.search(r'-R ([0-9.]+)', args).group(1))
                    if rows:
                        pts.append((R, rows[0]['e'][i_f], rows[0]['e'][i_s]))
                pts.sort()
                if not pts:
                    continue
                col, mk = KSTY[k]
                R = [p[0] for p in pts]
                ax.semilogy(R, [p[1] for p in pts], color=col, ls=ls, marker=mk, ms=2.6, mfc='white' if op else col,
                            mec=col)
                ax.semilogy(R, [p[2] for p in pts], color=col, ls=ls, marker=mk, ms=2.6, mfc='white' if op else col,
                            mec=col, alpha=0.45)
        ax.set_xlabel('radius $R$')
        tag(ax, title + (': $p$ (dark), $\\mathbf{v}$ (light)' if f == 1 else
                         ': $u$ (dark), $\\mathbf{u}$ (light)'), loc='upper left')
    # extension, second order: solid errors with eta_N = 20 (k+1)^2 and with the value 20 of [BEM_2025]
    ax = axes[2]
    for k in (2, 3):
        col, mk = KSTY[k]
        for pre, ls, op in ((f'f2_ext_k{k}', '--', True), (f'f2_ext_k{k}_etaN20', ':', False)):
            pts = []
            for d in glob.glob(os.path.join(base, pre + '_R??')):
                rows = read_errors(os.path.join(d, 'wave_errors.txt'))
                R = float(re.search(r'-R ([0-9.]+)', open(os.path.join(d, 'args.txt')).read()).group(1))
                if rows:
                    pts.append((R, rows[0]['e'][2]))
            pts.sort()
            if pts:
                ax.semilogy([p[0] for p in pts], [p[1] for p in pts], color=col, ls=ls, marker=mk, ms=2.6,
                            mfc='white' if op else col, mec=col, alpha=0.6 if op else 1.0)
    ax.set_xlabel('radius $R$')
    tag(ax, 'extension, second order, $\\mathbf{u}$:\n$\\eta_{\\mathcal{N}} = 20(k+1)^2$ (open),\n$\\eta_{\\mathcal{N}} = 20$ [BEM] (filled)',
        loc='upper left')
    axes[0].set_ylabel('$L^2$ error at $T_{\\rm f}$')
    legend_k(axes[1], (2, 3), loc='lower right')
    for ax in axes:
        lo, hi = ax.get_ylim()
        ax.set_ylim(lo, hi * 30)
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'cut.pdf'))
    plt.close(fig)


def fig_contrast(res, out, cfl_final):
    base = os.path.join(res, 'contrast')
    if not os.path.isdir(base):
        return
    ratios = (0.01, 0.1, 1, 10, 100, 1000)
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.9))
    for ax, f, title in ((axes[0], 2, 'second order'), (axes[1], 1, 'first order')):
        for m, ls, _, op in METHODS:
            for k in (1, 2, 3):
                xs, ef, es = [], [], []
                for r in ratios:
                    rows = read_errors(os.path.join(base, f'f{f}_{m}_k{k}_r{r:g}', 'wave_errors.txt'))
                    if rows:
                        xs.append(r)
                        ef.append(rows[0]['e'][0])
                        es.append(rows[0]['e'][2])
                if not xs:
                    continue
                col, mk = KSTY[k]
                ax.loglog(xs, ef, color=col, ls=ls, marker=mk, mfc='white' if op else col, mec=col)
                ax.loglog(xs, es, color=col, ls=ls, marker=mk, mfc='white' if op else col, mec=col, alpha=0.45)
        ax.set_xlabel(r'$\rho^{\rm S}/\rho^{\rm F}$')
        tag(ax, title, loc='upper left')
    axes[0].set_ylabel('$L^2$ error at $T_{\\rm f}$ ($N=80$)')
    legend_k(axes[1], (1, 2, 3, 4), loc='lower right')
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'contrast.pdf'))
    plt.close(fig)


# ----------------------------------------------------- fully explicit

def fig_fe(res, out):
    """face iterations of the second-order formulation and cost (error against wall time)"""
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.1))
    ax = axes[0]
    for grp, lab, col in (('conv2d', 'quadrangles', BLACK), ('conv2dtri', 'triangles', GRAY)):
        for m, ls, _, op in METHODS:
            ks, its = [], []
            for k in (1, 2, 3, 4):
                info = read_out(os.path.join(res, grp, f'f2_{m}_k{k}', 'out.txt'))
                if info:
                    lmax = max(l for (kk, l) in info if kk == k)
                    ks.append(k)
                    its.append(info[(k, lmax)].get('its', np.nan))
            ax.plot(ks, its, color=col, ls=ls, marker='o', mfc='white' if op else col, mec=col,
                    label=f'{lab}, {"agglomeration" if m == "agglo" else "extension"}')
    for M, lab, col in ((3, 'hexahedra', BLUE), (4, 'tetrahedra', RED)):
        for m, ls, _, op in METHODS:
            ks, its = [], []
            for k in (1, 2, 3):
                ds = sorted(glob.glob(os.path.join(res, 'conv3d', f'M{M}_f2_{m}_k{k}_N*')))
                if not ds:
                    continue
                info = read_out(os.path.join(ds[-1], 'out.txt'))
                if info:
                    ks.append(k)
                    its.append(list(info.values())[0].get('its', np.nan))
            ax.plot(ks, its, color=col, ls=ls, marker='D', mfc='white' if op else col, mec=col,
                    label=f'{lab}, {"agglomeration" if m == "agglo" else "extension"}')
    for m, ls, _, op in METHODS:
        ks, its = [], []
        for k in (3, 4):
            info = read_out(os.path.join(res, 'conv2dfe', f'f2_{m}_k{k}', 'out.txt'))
            if info:
                lmax = max(l for (kk, l) in info if kk == k)
                ks.append(k)
                its.append(info[(k, lmax)].get('its', np.nan))
        if ks:
            ax.plot(ks, its, color=GREEN, ls=ls, marker='s', mfc='white' if op else GREEN, mec=GREEN,
                    label=f'fixed point, quadrangles $N=40$, {"agglomeration" if m == "agglo" else "extension"}')
    ax.set_xlabel('$k$')
    ax.set_ylabel('iterations per face solve (finest mesh)')
    ax.set_xticks((1, 2, 3, 4))
    ax.legend(fontsize=5.5, loc='upper left')
    ax = axes[1]
    base = os.path.join(res, 'eff')
    for v, col, lab in (('f2fe', RED, r'second order, $\gamma_T=\gamma_T^\star$, CG'),
                        ('f2direct', BLUE, r'second order, $\gamma_T=1$, factorization'), ('f1', BLACK, 'first order')):
        for m, ls, _, op in METHODS[:1]:
            for k in (1, 2, 3):
                d = os.path.join(base, f'{v}_{m}_k{k}')
                rows = read_errors(os.path.join(d, 'wave_errors.txt'))
                info = read_out(os.path.join(d, 'out.txt'))
                if not rows or not info:
                    continue
                t = [info[(k, r['l'])]['loop'] for r in rows if (k, r['l']) in info]
                e = [math.hypot(r['e'][0], r['e'][2]) for r in rows if (k, r['l']) in info]
                ax.loglog(t, e, color=col, ls=ls, marker=KSTY[k][1], mfc='white' if op else col, mec=col)
    hs = [Line2D([], [], color=c, label=l) for c, l in ((RED, r'second order, $\gamma_T=\gamma_T^\star$, CG'),
                                                          (BLUE, r'second order, $\gamma_T=1$, factorization'),
                                                          (BLACK, 'first order'))]
    hs += [Line2D([], [], color=GRAY, marker=KSTY[k][1], ls='none', label=f'$k={k}$') for k in (1, 2, 3)]
    ax.legend(handles=hs, fontsize=5.5, loc='lower left')
    ax.set_xlabel('wall time of the time loop [s]')
    ax.set_ylabel('$L^2$ error (fluid and solid primal)')
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'fully_explicit.pdf'))
    plt.close(fig)


# ------------------------------------------------------- other interfaces

def level_set_2d(i, X, Y):
    """2D level sets of the preprocessor (-i 1, 4, 5, 6)"""
    a = 0.4
    x, y = X - 0.5, Y - 0.5
    y0, y1 = math.cos(a) * x + math.sin(a) * y, -math.sin(a) * x + math.cos(a) * y
    if i == 1:
        return x**2 + y**2 - (1 / 3)**2 + 0.03 * np.cos(8 * np.arctan2(y, x))
    if i == 4:
        return (y0 / 0.36)**2 + (y1 / 0.2)**2 - 1
    if i == 5:
        return (y0 / 0.3)**4 + (y1 / 0.3)**4 - 1
    if i == 6:
        return (np.sqrt(x**2 + y**2) - 0.3)**2 - 0.12**2
    raise ValueError(i)


GEOM2D = ((1, 'flower', BLACK, 'o'), (4, 'ellipse', RED, '^'), (5, 'rounded square', BLUE, 'D'),
          (6, 'annulus', GREEN, 's'))
GEOM3D = ((4, 'ellipsoid', RED, '^'), (5, 'rounded cube', BLUE, 'D'), (6, 'torus', GREEN, 's'))


def fig_geom(res, out):
    base = os.path.join(res, 'geom')
    if not os.path.isdir(base):
        return
    fig = plt.figure(figsize=(7.0, 8.2))
    gs = fig.add_gridspec(3, 4, height_ratios=(0.55, 1, 1), hspace=0.32, wspace=0.35)
    n = 400
    X, Y = np.meshgrid(np.linspace(0, 1, n), np.linspace(0, 1, n))
    for j, (i, name, col, mk) in enumerate(GEOM2D):
        ax = fig.add_subplot(gs[0, j])
        ax.grid(False)
        phi = level_set_2d(i, X, Y)
        ax.contourf(X, Y, phi, levels=[-1e9, 0, 1e9], colors=['#f3dfc6', '#dbe9f6'])
        ax.contour(X, Y, phi, levels=[0], colors=[col], linewidths=1.2)
        ax.set_aspect('equal')
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(name, fontsize=7.5)
    for c, (dim, f, title) in enumerate(((2, 2, '2D, second order'), (2, 1, '2D, first order'),
                                         (3, 2, '3D (hexahedra, $k=2$), second order'),
                                         (3, 1, '3D (hexahedra, $k=2$), first order'))):
        ax = fig.add_subplot(gs[1 + c // 2, 2 * (c % 2):2 * (c % 2) + 2])
        if dim == 2:
            for i, name, col, mk in GEOM2D:
                for k, ls in ((2, '-'), (3, '--')):
                    rows = read_errors(os.path.join(base, f'2d_i{i}_f{f}_k{k}', 'wave_errors.txt'))
                    if len(rows) < 2:
                        continue
                    h = [r['h'] for r in rows]
                    e = [math.hypot(r['e'][0], r['e'][2]) for r in rows]
                    curve(ax, h, e, col, mk, ls, k == 3, 'above' if k == 2 else 'below')
            for k in (2, 3):
                rows = read_errors(os.path.join(base, f'2d_i1_f{f}_k{k}', 'wave_errors.txt'))
                if rows:
                    ref_slope(ax, [r['h'] for r in rows][-3:], [math.hypot(r['e'][0], r['e'][2]) for r in rows][-3:],
                              k + f, factor=0.15)
        else:
            for i, name, col, mk in GEOM3D:
                rows = []
                for d in sorted(glob.glob(os.path.join(base, f'3d_i{i}_f{f}_k2_N*'))):
                    rows += read_errors(os.path.join(d, 'wave_errors.txt'))
                if len(rows) < 2:
                    continue
                h = [r['h'] for r in rows]
                e = [math.hypot(r['e'][0], r['e'][2]) for r in rows]
                curve(ax, h, e, col, mk, '-', False, 'above')
                ref_slope(ax, sorted(h)[:3], [x for _, x in sorted(zip(h, e))][:3], 2 + f, factor=0.3)
        ax.set_xlabel('$h$')
        fix_ticks(ax)
        tag(ax, title)
    hs = [Line2D([], [], color=c, marker=m, label=nm) for _, nm, c, m in GEOM2D[:1] + GEOM3D]
    hs += [Line2D([], [], color=GRAY, ls='-', marker='o', label='$k=2$'),
           Line2D([], [], color=GRAY, ls='--', marker='o', mfc='white', label='$k=3$')]
    fig.legend(handles=[Line2D([], [], color=c, marker=m, label=nm) for _, nm, c, m in GEOM2D] +
               [Line2D([], [], color=c, marker=m, label=nm) for _, nm, c, m in GEOM3D] + hs[-2:],
               loc='upper center', bbox_to_anchor=(0.5, 0.06), ncol=5, fontsize=6.5)
    fig.savefig(os.path.join(out, 'geometries.pdf'))
    plt.close(fig)


# ------------------------------------------------------------- energy

def fig_energy(res, out, t_off=0.3):
    fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.8))
    cols = {1: RED, 2: BLUE}
    for f in (2, 1):
        for m, ls, mlab, _ in METHODS:
            p = os.path.join(res, 'energy', f'f{f}_{m}', 'energy.txt')
            if not os.path.exists(p):
                continue
            d = np.loadtxt(p)
            lab = ('first order, ERK$(4)$' if f == 1 else 'second order, leapfrog') + f', {mlab}'
            ax[0].plot(d[:, 0], d[:, 1] / d[:, 1].max(), color=cols[f], ls=ls, label=lab)
            sel = d[:, 0] >= t_off
            e0 = d[sel][0, 1]
            ax[1].semilogy(d[sel, 0], np.maximum(np.abs(d[sel, 1] - e0) / e0, 1e-17), color=cols[f], ls=ls, label=lab)
    ax[0].set_xlabel('$t$')
    ax[0].set_ylabel(r'$\mathcal{E}_h(t)/\max_t\mathcal{E}_h$')
    ax[0].legend(fontsize=6)
    ax[1].set_xlabel('$t$')
    ax[1].set_ylabel(rf'$|\mathcal{{E}}_h(t)-\mathcal{{E}}_h({t_off})|/\mathcal{{E}}_h({t_off})$')
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'energy.pdf'))
    plt.close(fig)


# ---------------------------------------------------------- snapshots

def read_snapshot(path):
    with open(path, 'rb') as f:
        nx, ny = np.frombuffer(f.read(8), dtype=np.int32)
        t = np.frombuffer(f.read(8), dtype=np.float64)[0]
        data = np.frombuffer(f.read(), dtype=np.float32)
    n = nx * ny
    return t, data[:n].reshape(ny, nx), data[n:2*n].reshape(ny, nx), data[2*n:].reshape(-1, ny, nx)


def snapshots_figure(snaps, path, clip=0.35, ncol=3, sensors=(), source=None, labels=None):
    from matplotlib.colors import TwoSlopeNorm
    pm = max(np.abs(sn[2]).max() for sn in snaps)
    vm = max(np.sqrt((sn[3]**2).sum(axis=0)).max() for sn in snaps)
    nrow = (len(snaps) + ncol - 1) // ncol
    fig, axes = plt.subplots(nrow, ncol, figsize=(7.0, 2.45 * nrow), squeeze=False)
    for ax, (t, mask, pres, vel) in zip(axes.flat, snaps):
        ax.grid(False)
        vmag = np.sqrt((vel**2).sum(axis=0))
        ext = (0, 1, 0, 1)
        ip = ax.imshow(np.ma.masked_where(mask != 0, pres), origin='lower', extent=ext, cmap='RdBu_r',
                       norm=TwoSlopeNorm(0.0, -clip * pm, clip * pm), interpolation='bilinear')
        iv = ax.imshow(np.ma.masked_where(mask != 1, vmag), origin='lower', extent=ext, cmap='magma',
                       vmin=0, vmax=clip * vm, interpolation='bilinear')
        ax.contour(np.linspace(0, 1, mask.shape[1]), np.linspace(0, 1, mask.shape[0]), mask, levels=[0.5],
                   colors='k', linewidths=0.5)
        for pt, name in sensors:
            ax.plot(pt[0], pt[1], marker='v', color='w', mec='k', ms=4, mew=0.6)
            if labels:
                ax.annotate(labels.get(name, name), pt, xytext=(3, 3), textcoords='offset points', fontsize=6.5,
                            color='k', bbox=dict(boxstyle='round,pad=0.1', fc='w', ec='none', alpha=0.7))
        if source is not None:
            ax.plot(source[0], source[1], marker='*', color='w', mec='k', ms=6, mew=0.6)
        ax.set_title(f'$t = {t:.2f}$')
        ax.set_xticks([])
        ax.set_yticks([])
    for ax in axes.flat[len(snaps):]:
        ax.axis('off')
    fig.subplots_adjust(left=0.02, right=0.86, top=0.93, bottom=0.03, wspace=0.05, hspace=0.18)
    if nrow == 1:
        cp = fig.add_axes([0.88, 0.52, 0.013, 0.40])
        cv = fig.add_axes([0.88, 0.05, 0.013, 0.40])
    else:
        cp = fig.add_axes([0.88, 0.55, 0.015, 0.38])
        cv = fig.add_axes([0.88, 0.07, 0.015, 0.38])
    fig.colorbar(ip, cax=cp).set_label('pressure (fluid)', fontsize=7)
    fig.colorbar(iv, cax=cv).set_label('velocity magnitude (solid)', fontsize=7)
    fig.savefig(path, dpi=200)
    plt.close(fig)


def fig_app3d(res, out, run='f2_ext_k3_3d', clip=0.35, name='snapshots3d'):
    """3D application: the inclusion with the plane of the snapshots, then the
    snapshots in the plane z = 0.5"""
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    files = sorted(glob.glob(os.path.join(res, 'app', run, 'snapshot_*.bin')),
                   key=lambda s: int(s.split('_')[-1].split('.')[0]))
    if not files:
        return
    snaps = [read_snapshot(f) for f in files]
    from matplotlib.colors import TwoSlopeNorm
    pm = max(np.abs(sn[2]).max() for sn in snaps)
    vm = max(np.sqrt((sn[3]**2).sum(axis=0)).max() for sn in snaps)
    nsn = len(snaps)
    ncol = 4
    nrow = (nsn + 1 + ncol - 1) // ncol
    fig = plt.figure(figsize=(7.2, 1.95 * nrow + 0.2))
    ax = fig.add_subplot(nrow, ncol, 1, projection='3d')
    tris = iso_surface('flower3d', n=40)
    light = np.array([0.4, -0.5, 0.75])
    light /= np.linalg.norm(light)
    nrm = np.cross(tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0])
    nrm /= np.maximum(np.linalg.norm(nrm, axis=1)[:, None], 1e-30)
    shade = 0.35 + 0.65 * np.abs(nrm @ light)
    ax.add_collection3d(Poly3DCollection(tris, facecolors=np.clip(shade[:, None] * np.array([[0.85, 0.55, 0.25]]), 0, 1),
                                         edgecolors='none'))
    plane = [[(0, 0, 0.5), (1, 0, 0.5), (1, 1, 0.5), (0, 1, 0.5)]]
    ax.add_collection3d(Poly3DCollection(plane, facecolors=(0.2, 0.4, 0.8, 0.12), edgecolors=(0.2, 0.4, 0.8, 0.6)))
    ax.plot([0.5], [0.12], [0.5], marker='*', color='k', ms=6)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_zlim(0, 1)
    ax.set_box_aspect((1, 1, 1))
    ax.view_init(elev=24, azim=-60)
    ax.set_axis_off()
    for j, (t, mask, pres, vel) in enumerate(snaps):
        ax = fig.add_subplot(nrow, ncol, j + 2)
        ax.grid(False)
        vmag = np.sqrt((vel**2).sum(axis=0))
        ext = (0, 1, 0, 1)
        ip = ax.imshow(np.ma.masked_where(mask != 0, pres), origin='lower', extent=ext, cmap='RdBu_r',
                       norm=TwoSlopeNorm(0.0, -clip * pm, clip * pm), interpolation='bilinear')
        iv = ax.imshow(np.ma.masked_where(mask != 1, vmag), origin='lower', extent=ext, cmap='magma',
                       vmin=0, vmax=clip * vm, interpolation='bilinear')
        ax.contour(np.linspace(0, 1, mask.shape[1]), np.linspace(0, 1, mask.shape[0]), mask, levels=[0.5],
                   colors='k', linewidths=0.5)
        ax.set_title(f'$t = {t:.2f}$', fontsize=7.5)
        ax.set_xticks([])
        ax.set_yticks([])
    fig.subplots_adjust(left=0.01, right=0.88, top=0.93, bottom=0.02, wspace=0.06, hspace=0.2)
    cp = fig.add_axes([0.9, 0.55, 0.013, 0.36])
    cv = fig.add_axes([0.9, 0.08, 0.013, 0.36])
    fig.colorbar(ip, cax=cp).set_label('pressure (fluid)', fontsize=6.5)
    fig.colorbar(iv, cax=cv).set_label('velocity magnitude (solid)', fontsize=6.5)
    fig.savefig(os.path.join(out, f'{name}.pdf'), dpi=200)
    plt.close(fig)


def fig_app(res, out, run='f1_agglo_k3', clip=0.35, name='snapshots'):
    files = sorted(glob.glob(os.path.join(res, 'app', run, 'snapshot_*.bin')),
                   key=lambda s: int(s.split('_')[-1].split('.')[0]))
    if files:
        snapshots_figure([read_snapshot(f) for f in files], os.path.join(out, f'{name}.pdf'), clip=clip)


# --------------------------------------------------------------- mesh

def read_elements(path):
    cells, itf, elems = {}, {}, []
    for l in open(path):
        t = l.split()
        if t[0] == 'cell':
            v = np.array([float(x) for x in t[2:]]).reshape(-1, 2)
            c = v.mean(axis=0)
            cells[int(t[1])] = v[np.argsort(np.arctan2(v[:, 1] - c[1], v[:, 0] - c[0]))]
        elif t[0] == 'interface':
            itf[int(t[1])] = np.array([float(x) for x in t[2:]]).reshape(-1, 2)
        elif t[0] == 'element':
            elems.append(dict(e=int(t[1]), side=t[2], med=t[3], ill=int(t[4]) != 0, partner=int(t[5]),
                              members=[int(x) for x in t[6:]]))
    return cells, itf, elems


def level_set_any_2d(i, X, Y):
    """2D level sets: -i 0 circle, 1/4/5/6 (level_set_2d), 9 tilted line"""
    if i == 0:
        return (X - 0.5)**2 + (Y - 0.5)**2 - (1 / 3)**2
    if i == 9:
        a = math.radians(20)
        return -math.sin(a) * (X - 0.5) + math.cos(a) * (Y - 0.48)
    return level_set_2d(i, X, Y)


def fig_meshes2d(res, out):
    """cut meshes of all the 2D interfaces (N = 20, polynomial extension):
    solid in orange, fluid in blue, ill-cut subcells darker, interface in black"""
    panels = (('ext', 0, 'circle (quadrangles)'), ('geo_i0_tri', 0, 'circle (triangles)'), ('geo_i1', 1, 'flower'),
              ('geo_i4', 4, 'ellipse'), ('geo_i5', 5, 'rounded square'), ('geo_i6', 6, 'annulus'),
              ('geo_i9', 9, 'tilted line'))
    fig, axes = plt.subplots(2, 4, figsize=(7.2, 3.9))
    n = 500
    X, Y = np.meshgrid(np.linspace(0, 1, n), np.linspace(0, 1, n))
    for ax, (d, i, title) in zip(axes.flat, panels):
        ax.grid(False)
        p = os.path.join(res, 'mesh', d, 'elements_l1.txt')
        if not os.path.exists(p):
            ax.axis('off')
            continue
        cells, itf, elems = read_elements(p)
        phi = level_set_any_2d(i, X, Y)
        solid = phi < 0
        shade = solid.astype(float)
        for E in elems:
            if not E['ill']:
                continue
            for m in E['members']:
                v = cells[m]
                lo, hi = v.min(axis=0), v.max(axis=0)
                inc = (X >= lo[0]) & (X <= hi[0]) & (Y >= lo[1]) & (Y <= hi[1]) & (solid == (E['med'] == 'solid'))
                if len(v) == 3:
                    # triangle: barycentric test
                    a, b, c = v
                    det = (b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1])
                    l1 = ((b[0] - X) * (c[1] - Y) - (c[0] - X) * (b[1] - Y)) / det
                    l2 = ((c[0] - X) * (a[1] - Y) - (a[0] - X) * (c[1] - Y)) / det
                    inc &= (l1 >= 0) & (l2 >= 0) & (l1 + l2 <= 1)
                shade[inc] = 2.0 + solid[inc]
        ax.contourf(X, Y, shade, levels=[-0.5, 0.5, 1.5, 2.5, 3.5], colors=['#dbe9f6', '#f3dfc6', '#7fb0dd', '#d99b5a'])
        for c, v in cells.items():
            vv = np.vstack([v, v[:1]])
            ax.plot(vv[:, 0], vv[:, 1], color='0.55', lw=0.3)
        for E in elems:
            if E['ill']:
                for m in E['members']:
                    vv = np.vstack([cells[m], cells[m][:1]])
                    ax.plot(vv[:, 0], vv[:, 1], color=RED, lw=0.7)
        ax.contour(X, Y, phi, levels=[0], colors='k', linewidths=1.0)
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_aspect('equal')
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(title, fontsize=7.5)
    for ax in axes.flat[len(panels):]:
        ax.axis('off')
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'meshes2d.pdf'))
    plt.close(fig)


def level_set_3d(name, X, Y, Z):
    x = np.stack([X - 0.5, Y - 0.5, Z - 0.5], axis=-1)
    if name == 'sphere':
        return (x**2).sum(axis=-1) - (1 / 3)**2
    if name == 'flower3d':
        # star_level_set(c, R = 0.25, a = 0.03, n = 4): r^2 - R^2 + a Re(((x + i y)/r)^4)
        r = np.sqrt((x**2).sum(axis=-1))
        z = (x[..., 0] + 1j * x[..., 1]) / np.maximum(r, 1e-30)
        return r**2 - 0.25**2 + 0.03 * np.real(z**4)
    a, b, c = 0.5, 0.3, 0.7
    Rz = np.array([[math.cos(a), -math.sin(a), 0], [math.sin(a), math.cos(a), 0], [0, 0, 1]])
    Ry = np.array([[math.cos(b), 0, math.sin(b)], [0, 1, 0], [-math.sin(b), 0, math.cos(b)]])
    Rx = np.array([[1, 0, 0], [0, math.cos(c), -math.sin(c)], [0, math.sin(c), math.cos(c)]])
    Q = Rz @ Ry @ Rx
    y = x @ Q          # y = Q^T x
    if name == 'ellipsoid':
        return (y[..., 0] / 0.36)**2 + (y[..., 1] / 0.26)**2 + (y[..., 2] / 0.18)**2 - 1
    if name == 'rounded cube':
        return ((y / 0.3)**4).sum(axis=-1) - 1
    if name == 'torus':
        rho = np.sqrt(y[..., 0]**2 + y[..., 1]**2)
        return (rho - 0.28)**2 + y[..., 2]**2 - 0.14**2
    raise ValueError(name)


KUHN = ((0, 1, 3, 7), (0, 1, 5, 7), (0, 2, 3, 7), (0, 2, 6, 7), (0, 4, 5, 7), (0, 4, 6, 7))


def iso_surface(name, n=44):
    """triangles of the zero level set by marching tetrahedra (Kuhn split)"""
    g = np.linspace(0, 1, n + 1)
    X, Y, Z = np.meshgrid(g, g, g, indexing='ij')
    phi = level_set_3d(name, X, Y, Z)
    P = np.stack([X, Y, Z], axis=-1)
    corner = [(i, j, k) for i in (0, 1) for j in (0, 1) for k in (0, 1)]
    tris = []
    for a in range(n):
        for b in range(n):
            sub = phi[a:a + 2, b:b + 2, :]
            if (sub.min(axis=(0, 1)) > 0).all() or (sub.max(axis=(0, 1)) < 0).all():
                continue
            for c in range(n):
                v = np.array([phi[a + i, b + j, c + k] for i, j, k in corner])
                if v.min() > 0 or v.max() < 0:
                    continue
                pts = np.array([P[a + i, b + j, c + k] for i, j, k in corner])
                for t in KUHN:
                    pv, pp = v[list(t)], pts[list(t)]
                    neg = [q for q in range(4) if pv[q] < 0]
                    pos = [q for q in range(4) if pv[q] >= 0]
                    if not neg or not pos:
                        continue

                    def cut(q, r):
                        s_ = pv[q] / (pv[q] - pv[r])
                        return pp[q] + s_ * (pp[r] - pp[q])
                    if len(neg) == 1 or len(pos) == 1:
                        o = neg[0] if len(neg) == 1 else pos[0]
                        others = pos if len(neg) == 1 else neg
                        tris.append([cut(o, others[0]), cut(o, others[1]), cut(o, others[2])])
                    else:
                        q0, q1 = neg
                        r0, r1 = pos
                        A, B, C, D = cut(q0, r0), cut(q0, r1), cut(q1, r1), cut(q1, r0)
                        tris += [[A, B, C], [A, C, D]]
    return np.array(tris)


def cut_cells_3d(name, N, tets=False):
    """edges of the background cells cut by the interface (sampled sign change)"""
    s = np.linspace(0, 1, 5)
    edges = []
    h = 1.0 / N
    for a in range(N):
        for b in range(N):
            for c in range(N):
                o = np.array([a, b, c]) * h
                X, Y, Z = np.meshgrid(o[0] + s * h, o[1] + s * h, o[2] + s * h, indexing='ij')
                ph = level_set_3d(name, X, Y, Z)
                if ph.min() > 0 or ph.max() < 0:
                    continue
                corners = [o + h * np.array(q) for q in ((0, 0, 0), (0, 0, 1), (0, 1, 0), (0, 1, 1),
                                                          (1, 0, 0), (1, 0, 1), (1, 1, 0), (1, 1, 1))]
                if not tets:
                    for p_ in range(8):
                        for q_ in range(p_ + 1, 8):
                            if bin(p_ ^ q_).count('1') == 1:
                                edges.append((corners[p_], corners[q_]))
                else:
                    for t in KUHN:
                        pts = [corners[q] for q in t]
                        # keep the tetrahedra cut by the interface
                        lam = np.linspace(0, 1, 4)
                        smp = [pts[0] + u * (pts[1] - pts[0]) + v * (pts[2] - pts[0]) + w * (pts[3] - pts[0])
                               for u in lam for v in lam for w in lam if u + v + w <= 1]
                        smp = np.array(smp)
                        ph2 = level_set_3d(name, smp[:, 0], smp[:, 1], smp[:, 2])
                        if ph2.min() > 0 or ph2.max() < 0:
                            continue
                        for p_ in range(4):
                            for q_ in range(p_ + 1, 4):
                                edges.append((pts[p_], pts[q_]))
    return edges


def fig_meshes3d(res, out):
    """3D interfaces with the cells of the background meshes they cut"""
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection, Line3DCollection
    panels = (('sphere', 7, False, 'sphere, hexahedra ($N=7$)'), ('sphere', 5, True, 'sphere, tetrahedra ($N=5$)'),
              ('ellipsoid', 7, False, 'ellipsoid, hexahedra ($N=7$)'),
              ('rounded cube', 7, False, 'rounded cube, hexahedra ($N=7$)'), ('torus', 7, False, 'torus, hexahedra ($N=7$)'))
    fig = plt.figure(figsize=(7.2, 4.6))
    light = np.array([0.4, -0.5, 0.75])
    light /= np.linalg.norm(light)
    pos = ((0, 0), (0, 2), (0, 4), (1, 1), (1, 3))
    gs = fig.add_gridspec(2, 6)
    for (name, N, tets, title), (r, c) in zip(panels, pos):
        ax = fig.add_subplot(gs[r, c:c + 2], projection='3d')
        tris = iso_surface(name)
        nrm = np.cross(tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0])
        nrm /= np.maximum(np.linalg.norm(nrm, axis=1)[:, None], 1e-30)
        shade = 0.35 + 0.65 * np.abs(nrm @ light)
        base = np.array([0.85, 0.55, 0.25])
        cols = np.clip(shade[:, None] * base[None, :], 0, 1)
        ax.add_collection3d(Poly3DCollection(tris, facecolors=cols, edgecolors='none', linewidths=0))
        ed = cut_cells_3d(name, N, tets)
        ax.add_collection3d(Line3DCollection(ed, colors=(0.25, 0.35, 0.55, 0.18 if tets else 0.35),
                                             linewidths=0.25 if tets else 0.35))
        ax.set_xlim(0.1, 0.9)
        ax.set_ylim(0.1, 0.9)
        ax.set_zlim(0.1, 0.9)
        ax.set_box_aspect((1, 1, 1))
        ax.view_init(elev=22, azim=-58)
        ax.set_axis_off()
        ax.set_title(title, fontsize=7.5, loc='center')
    fig.subplots_adjust(left=0, right=1, top=0.95, bottom=0, wspace=0, hspace=0.08)
    fig.savefig(os.path.join(out, 'meshes3d.pdf'), dpi=200)
    plt.close(fig)


def fig_mesh(res, out, box=(0.08, 0.52, 0.08, 0.52), R=1.0/3.0):
    """cut mesh with the agglomerated cells (left) and the pairing of the
    polynomial extension (right); the ill-cut subcells are darker"""
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.6))
    n = 700
    x = np.linspace(box[0], box[1], n)
    X, Y = np.meshgrid(x, np.linspace(box[2], box[3], n))
    solid = (X - 0.5)**2 + (Y - 0.5)**2 < R**2

    def centroid(v, side_solid):
        lo, hi = v.min(axis=0), v.max(axis=0)
        s = np.linspace(0, 1, 41)
        px, py = np.meshgrid(lo[0] + s * (hi[0] - lo[0]), lo[1] + s * (hi[1] - lo[1]))
        inside = ((px - 0.5)**2 + (py - 0.5)**2 < R**2) == side_solid
        return np.array([px[inside].mean(), py[inside].mean()])

    for ax, m in zip(axes, ('agglo', 'ext')):
        ax.grid(False)
        cells, itf, elems = read_elements(os.path.join(res, 'mesh', m, 'elements_l1.txt'))
        shade = solid.astype(float)
        for E in elems:
            if m == 'agglo' or not E['ill']:
                continue
            v = cells[E['members'][0]]
            lo, hi = v.min(axis=0), v.max(axis=0)
            inc = (X >= lo[0]) & (X <= hi[0]) & (Y >= lo[1]) & (Y <= hi[1]) & (solid == (E['med'] == 'solid'))
            shade[inc] += 2.0
        if m == 'agglo':
            for c, v in cells.items():
                if c not in itf:
                    continue
                lo, hi = v.min(axis=0), v.max(axis=0)
                inc = (X >= lo[0]) & (X <= hi[0]) & (Y >= lo[1]) & (Y <= hi[1])
                frac_s = (inc & solid).sum() / max(inc.sum(), 1)
                for side_solid, frac in ((True, frac_s), (False, 1.0 - frac_s)):
                    if frac < 0.3:
                        shade[inc & (solid == side_solid)] += 2.0
        ax.contourf(X, Y, shade, levels=[-0.5, 0.5, 1.5, 2.5, 3.5], colors=['#dbe9f6', '#f3dfc6', '#7fb0dd', '#d99b5a'])
        for c, v in cells.items():
            vv = np.vstack([v, v[:1]])
            ax.plot(vv[:, 0], vv[:, 1], color='0.55', lw=0.4)
        for c, p in itf.items():
            o = np.argsort(np.arctan2(p[:, 1] - 0.5, p[:, 0] - 0.5))
            ax.plot(p[o, 0], p[o, 1], 'k', lw=1.2)
        if m == 'agglo':
            done = set()
            for E in elems:
                key = tuple(sorted(E['members']))
                if len(key) < 2 or key in done:
                    continue
                done.add(key)
                edges = {}
                for c in key:
                    v = cells[c]
                    for i in range(len(v)):
                        a, b = tuple(np.round(v[i], 9)), tuple(np.round(v[(i + 1) % len(v)], 9))
                        e = tuple(sorted((a, b)))
                        edges[e] = edges.get(e, 0) + 1
                for (a, b), cnt in edges.items():
                    if cnt == 1:
                        ax.plot([a[0], b[0]], [a[1], b[1]], color='k', lw=1.6)
            ax.set_title('cell agglomeration')
        else:
            for E in elems:
                if not E['ill']:
                    continue
                is_s = E['med'] == 'solid'
                S = centroid(cells[E['members'][0]], is_s)
                T = centroid(cells[elems[E['partner']]['members'][0]], is_s)
                ax.annotate('', xy=T, xytext=S, arrowprops=dict(arrowstyle='-|>', color='k', lw=0.9,
                                                                 shrinkA=0, shrinkB=0, mutation_scale=7))
            ax.set_title('polynomial extension: pairing of the ill-cut subcells')
        ax.set_xlim(box[0], box[1])
        ax.set_ylim(box[2], box[3])
        ax.set_aspect('equal')
        ax.set_xticks([])
        ax.set_yticks([])
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'mesh.pdf'))
    plt.close(fig)


def fig_cfl_meshes(res, out):
    """worst case over the cuts of the stable time step relative to the uncut
    mesh on triangles, hexahedra and tetrahedra (group cflval), versus k,
    both formulations and stabilizations; triangles: extension with the thin
    subcells measured as single subcells (theta_M = 0.8, open gray)"""
    base = os.path.join(res, 'cflval')

    def worst(prefix, ref):
        vals = {}
        for d in glob.glob(os.path.join(base, prefix + '_R??')):
            o = os.path.join(d, 'out.txt')
            if os.path.exists(o) and 'does not cut once' in open(o, errors='replace').read():
                continue
            for r in read_cfl(os.path.join(d, 'cfl.txt')):
                if r['k'] in ref:
                    vals.setdefault(r['k'], []).append(r['a'] / ref[r['k']])
        ks = sorted(vals)
        return ks, [min(vals[k]) for k in ks]

    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.6), sharey=True)
    for ax, (mesh, title) in zip(axes, (('tri', 'triangles, $N = 40$'), ('hex', 'hexahedra, $N = 7$'),
                                        ('tet', 'tetrahedra, $N = 7$'))):
        for f, col in ((2, BLUE), (1, RED)):
            ref = {r['k']: r['a'] for r in read_cfl(os.path.join(base, f'{mesh}_f{f}_uncut', 'cfl.txt'))}
            for m, ls, _, op in METHODS:
                ks, w = worst(f'{mesh}_f{f}_{m}', ref)
                if ks:
                    ax.plot(ks, w, color=col, ls=ls, marker='o', mfc='white' if op else col)
            if mesh == 'tri' and f == 2:
                for tg, mk in (('tm08', 's'), ('tc0', '^')):
                    ks, w = worst(f'{mesh}_f2_ext_{tg}', ref)
                    if ks:
                        ax.plot(ks, w, color=GRAY, ls=':', marker=mk, mfc='white')
            if mesh != 'tri' and f == 2:
                ks, w = worst(f'{mesh}_f2_ext_th05', ref)
                if ks:
                    ax.plot(ks, w, color=GREEN, ls='--', marker='D', mfc='white')
        ax.axhline(1.0, color=GRAY, lw=0.8, ls=':')
        ax.set_xlabel('$k$')
        ax.set_xticks([1, 2, 3, 4] if mesh == 'tri' else [1, 2, 3])
        tag(ax, title, loc='lower left')
    hs = [Line2D([], [], color=BLUE, label='second order (leapfrog)'), Line2D([], [], color=RED, label='first order (ERK(4))'),
          Line2D([], [], color=GRAY, ls='-', marker='o', label='agglomeration'),
          Line2D([], [], color=GRAY, ls='--', marker='o', mfc='white', label='extension'),
          Line2D([], [], color=GRAY, ls=':', marker='s', mfc='white', label=r'ext., $\vartheta_M = 0.8$'),
          Line2D([], [], color=GRAY, ls=':', marker='^', mfc='white', label='ext., partner alone'),
          Line2D([], [], color=GREEN, ls='--', marker='D', mfc='white', label=r'ext., $\vartheta = 0.5$, second order')]
    fig.legend(handles=hs, loc='upper center', bbox_to_anchor=(0.5, 0.0), ncol=3, fontsize=6.5)
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'cfl_meshes.pdf'))
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('results')
    ap.add_argument('figures')
    ap.add_argument('--only', default='mesh,conv2d,total,conv3d,ricker,cfl,cflfinal,cflval,cut,contrast,geom,energy,'
                                      'fe,app')
    ap.add_argument('--cfl-final', default=None, help='results of the group cfl (default RESULTS_DIR/cfl)')
    ap.add_argument('--gar6more', default=os.path.expanduser('~/Github/Diskpp/wave_work/gar6more/ref_d2.0'))
    a = ap.parse_args()
    a.cfl_final = a.cfl_final or os.path.join(a.results, 'cfl')
    os.makedirs(a.figures, exist_ok=True)
    paper_style()
    only = a.only.split(',')
    if 'conv2d' in only:
        fig_conv2d(a.results, a.figures)
        fig_conv2d(a.results, a.figures, group='conv2dtri', ks=(1, 2, 3))
    if 'total' in only:
        fig_total(a.results, a.figures)
    if 'conv3d' in only:
        fig_conv3d(a.results, a.figures)
    if 'ricker' in only:
        fig_ricker(a.results, a.figures, a.gar6more)
    if 'cfl' in only:
        fig_cfl(a.results, a.figures)
    if 'cflfinal' in only:
        fig_cfl_final(a.cfl_final, a.figures)
    if 'cflval' in only:
        fig_cfl_meshes(a.results, a.figures)
    if 'cut' in only:
        fig_cut(a.results, a.figures)
    if 'contrast' in only:
        fig_contrast(a.results, a.figures, a.cfl_final)
    if 'geom' in only:
        fig_geom(a.results, a.figures)
    if 'energy' in only:
        fig_energy(a.results, a.figures)
    if 'fe' in only:
        fig_fe(a.results, a.figures)
    if 'mesh' in only:
        fig_mesh(a.results, a.figures)
        fig_meshes2d(a.results, a.figures)
        fig_meshes3d(a.results, a.figures)
    if 'app' in only:
        fig_app(a.results, a.figures, run='f2_agglo_k3', name='snapshots')
        fig_app(a.results, a.figures, run='f1_agglo_k3', name='snapshots_f1')
        fig_app3d(a.results, a.figures)


if __name__ == '__main__':
    main()
