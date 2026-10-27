#!/usr/bin/env python3
"""Numbers quoted in the numerical sections of the two papers, from the
results of run_paper1.py (paper 1) and run_wave_paper.py (paper 2): observed
orders, worst cases of the stable time step over the cuts, differences with
the semi-analytical solutions, iterations and timings.

usage: summary_papers.py 1 RESULTS_DIR   |   summary_papers.py 2 RESULTS_DIR
"""
import glob
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from wave_figures import read_errors, read_out, read_cfl  # noqa: E402


def orders(rows, which):
    e = [r['e'][which] for r in rows]
    h = [r['h'] for r in rows]
    return [math.log(e[i + 1] / e[i]) / math.log(h[i + 1] / h[i]) if e[i] > 0 and e[i + 1] > 0 else float('nan')
            for i in range(len(e) - 1)]


def fmt_conv(rows, fields):
    out = []
    for f in fields:
        o = orders(rows, f)
        out.append(f"e{f} {rows[-1]['e'][f]:.2e} orders " + ' '.join(f'{x:.2f}' for x in o))
    return ' | '.join(out)


def dt_crit(path):
    out = {}
    if os.path.exists(path):
        for l in open(path):
            t = l.split()
            rho, lam = float(t[10]), float(t[11])
            out[int(t[2])] = 2.8 / rho if t[0] == '1' else 2.0 / math.sqrt(lam)
    return out


def refined(d):
    p = os.path.join(d, 'out.txt')
    return os.path.exists(p) and 'does not cut once' in open(p, errors='replace').read()


def worst(res, pattern, ref):
    vals = {}
    for d in glob.glob(os.path.join(res, pattern)):
        if refined(d):
            continue
        for k, v in dt_crit(os.path.join(d, 'cfl.txt')).items():
            if k in ref:
                vals.setdefault(k, []).append(v / ref[k])
    return {k: (min(v), max(v), len(v)) for k, v in sorted(vals.items())}


def show_worst(label, w):
    print(f'  {label:42s}', ' '.join(f'k{k} {a:.3f}-{b:.3f}[{n}]' for k, (a, b, n) in w.items()))


def paper1(res):
    print('== convergence 2D (combined errors of both media: see figures; per medium e0..e3)')
    for d in sorted(glob.glob(os.path.join(res, 'conv2d', '*'))):
        rows = read_errors(os.path.join(d, 'wave_errors.txt'))
        if len(rows) >= 2:
            print(' ', os.path.basename(d), fmt_conv(rows, (0, 1, 2, 3)))
    print('== total')
    for d in sorted(glob.glob(os.path.join(res, 'total', '*'))):
        rows = read_errors(os.path.join(d, 'wave_errors.txt'))
        if len(rows) >= 2:
            print(' ', os.path.basename(d), fmt_conv(rows, (0, 2)))
    print('== conv3d')
    groups = {}
    for d in sorted(glob.glob(os.path.join(res, 'conv3d', '*_N*'))):
        groups.setdefault(os.path.basename(d).rsplit('_N', 1)[0], []).extend(
            read_errors(os.path.join(d, 'wave_errors.txt')))
    for g, rows in sorted(groups.items()):
        rows.sort(key=lambda r: -r['h'])
        if len(rows) >= 2:
            print(' ', g, fmt_conv(rows, (0, 2)))
    print('== cfl (quadrangles, worst over the cuts relative to the uncut mesh)')
    for pb in ('solid2', 'free'):
        for f in (2, 1):
            names = ('u1', 'u2') if pb == 'solid2' else ('u1',)
            refs = [dt_crit(os.path.join(res, 'cflref', f'quad_{pb}_f{f}_{n}', 'cfl.txt')) for n in names]
            if any(not r for r in refs):
                continue
            ref = {k: min(r[k] for r in refs) for k in refs[0]}
            for v in ('adapt', 'final', 'notm', 'notc', 'nogc', 'own', 'bem', 'th03', 'bem03', 'th05', 'up'):
                w = worst(res, os.path.join('cfl', f'{pb}_f{f}_{v}_R??'), ref)
                if w:
                    show_worst(f'{pb} f{f} {v}', w)
            for v in ('adapt', 'final'):
                w = worst(res, os.path.join('cfl', f'{pb}_f{f}_{v}_T0?'), ref)
                if w:
                    show_worst(f'{pb} f{f} {v}, near-tangential', w)
            for rec in ('cluster', 'own'):
                for em in (1, 10, 100, 1000):
                    w = worst(res, os.path.join('cfl', f'{pb}_em_f{f}_{rec}{em}_R*'), ref)
                    if w:
                        show_worst(f'{pb} f{f} etaM {rec} {em}', w)
    for mesh in ('tri', 'hex', 'tet'):
        for pb in ('solid2', 'free'):
            for f in (2, 1):
                names = ('u1', 'u2') if pb == 'solid2' else ('u1',)
                refs = [dt_crit(os.path.join(res, 'cflref', f'{mesh}_{pb}_f{f}_{n}', 'cfl.txt')) for n in names]
                if any(not r for r in refs):
                    continue
                ref = {k: min(r[k] for r in refs) for k in refs[0]}
                for v in ('', '_adapt'):
                    w = worst(res, os.path.join('cfl', f'{mesh}_{pb}_f{f}{v}_R??'), ref)
                    if w:
                        show_worst(f'{mesh} {pb} f{f}{v}', w)
    print('== cfl_contrast (worst over 6 cuts and k)')
    for f in (2, 1):
        u1 = dt_crit(os.path.join(res, 'cfl_contrast', f'f{f}_u1', 'cfl.txt'))
        for fam in ('rho', 'mod'):
            for v in ('adapt', 'final', 'th03', 'bem03', 'up'):
                line = []
                for r in (0.001, 0.01, 0.1, 1, 10, 100, 1000):
                    u2 = dt_crit(os.path.join(res, 'cfl_contrast', f'{fam}_r{r:g}_f{f}_u2', 'cfl.txt'))
                    ref = {k: min(u1[k], u2[k]) for k in u1 if k in u2}
                    w = worst(res, os.path.join('cfl_contrast', f'{fam}_r{r:g}_f{f}_{v}_R*'), ref)
                    if w:
                        line.append(f'{r:g}:' + '/'.join(f'{a:.2f}' for a, _, _ in w.values()))
                if line:
                    print(f'  f{f} {fam} {v:6s}', ' '.join(line))
    print('== adapted weights (second order, adapt.txt: runs, patches, adapted by the mass / by the stabilization, '
          'max s, min t, infeasible, too large, holding once merged, certificate; locally refined runs excluded)')
    stats = {}
    for f in glob.glob(os.path.join(res, '*', '*', 'adapt.txt')):
        g, name = f.split(os.sep)[-3:-1]
        if refined(os.path.dirname(f)):
            continue
        key = f"{g} {name.split('_R')[0].split('_T0')[0].split('_N')[0]}"
        for l in open(f):
            t = l.split()
            if len(t) < 14:
                continue
            a = stats.setdefault(key, [0, 0, 0, 0, 1.0, 1.0, 0, 0, 0, 0, 0])
            a[0] += 1
            a[1] += int(t[4])
            a[2] += int(t[6])
            a[3] += int(t[7])
            a[4] = max(a[4], float(t[9]))
            a[5] = min(a[5], float(t[10]))
            a[6] += int(t[8])
            a[7] += int(t[13])
            a[8] += int(t[12])   # patches failing the verification
            a[9] += int(t[14]) if len(t) > 14 else 0
            a[10] += int(t[6]) + int(t[7]) > 0
    for key, a in sorted(stats.items()):
        print(f'  {key:40s} runs {a[0]} (adapted {a[10]}) patches {a[1]} mass {a[2]} stab {a[3]} s<={a[4]:.3g} '
              f't>={a[5]:.3g} infeasible {a[6]} too large {a[7]} merged {a[9]} '
              f'{"holds" if a[8] == 0 else "FAILS on %d" % a[8]}{" (too large: untested)" if a[7] else ""}')
    print('== cut (errors along the sweep: max/min of the combined primal error; near-tangential radii)')
    for pb in ('solid2', 'free'):
        for f in (2, 1):
            for k in (2, 3):
                for v in ('', '_etaN20'):
                    e = []
                    for d in sorted(glob.glob(os.path.join(res, 'cut', f'{pb}_f{f}_k{k}{v}_R??'))):
                        rows = read_errors(os.path.join(d, 'wave_errors.txt'))
                        if rows:
                            e.append(math.hypot(rows[-1]['e'][0], rows[-1]['e'][2]))
                    t = []
                    for tg in ('T06', 'T09'):
                        rows = read_errors(os.path.join(res, 'cut', f'{pb}_f{f}_k{k}_{tg}', 'wave_errors.txt'))
                        if rows and not v:
                            t.append(f"{tg} {math.hypot(rows[-1]['e'][0], rows[-1]['e'][2]):.3e}")
                    if e:
                        print(f'  {pb} f{f} k{k}{v}: min {min(e):.3e} max {max(e):.3e} ratio {max(e)/min(e):.2f} '
                              f'[{len(e)}]', ' '.join(t))
    print('== contrast (errors at N = 80 versus the contrast, medium 1 / medium 2)')
    for fam in ('rho', 'mod'):
        for f in (2, 1):
            for k in (1, 2, 3):
                line = []
                for r in (0.001, 0.01, 0.1, 1, 10, 100, 1000):
                    rows = read_errors(os.path.join(res, 'contrast', f'{fam}_r{r:g}_f{f}_k{k}', 'wave_errors.txt'))
                    if rows:
                        line.append(f"{r:g}:{rows[-1]['e'][2]:.2e}/{rows[-1]['e'][0]:.2e}")
                if line:
                    print(f'  {fam} f{f} k{k}', ' '.join(line))
    print('== traces (Gar6more2D)')
    try:
        from figures_paper1 import trace_errors
        for k, v in trace_errors(res, os.path.expanduser('~/Github/Diskpp/wave_work/gar6more/elastic')).items():
            print(' ', k, ' '.join(f'{x:.1e}' for x in v))
    except Exception as ex:   # noqa
        print('  traces:', ex)
    print('== face iterations and timings (second order)')
    for d in sorted(glob.glob(os.path.join(res, 'conv2d', '*_f2_*')) + glob.glob(os.path.join(res, 'conv3d', '*_f2_*'))):
        info = read_out(os.path.join(d, 'out.txt'))
        if info:
            last = info[max(info)]
            print(' ', os.path.basename(d), f"its {last.get('its', float('nan')):.1f} max {last.get('itmax', 0)}, "
                  f"loop {last['loop']:.1f} s")


def paper2(res):
    print('== convergence 2D')
    for g in ('conv2d', 'conv2dtri', 'geom', 'gamma'):
        for d in sorted(glob.glob(os.path.join(res, g, '*'))):
            rows = read_errors(os.path.join(d, 'wave_errors.txt'))
            if len(rows) >= 2:
                print(' ', g, os.path.basename(d), fmt_conv(rows, (0, 1, 2, 3)))
    print('== total')
    for d in sorted(glob.glob(os.path.join(res, 'total', '*'))):
        rows = read_errors(os.path.join(d, 'wave_errors.txt'))
        if len(rows) >= 2:
            print(' ', os.path.basename(d), fmt_conv(rows, (0, 2)))
    print('== conv3d')
    groups = {}
    for d in sorted(glob.glob(os.path.join(res, 'conv3d', '*_N*'))):
        groups.setdefault(os.path.basename(d).rsplit('_N', 1)[0], []).extend(
            read_errors(os.path.join(d, 'wave_errors.txt')))
    for g, rows in sorted(groups.items()):
        rows.sort(key=lambda r: -r['h'])
        if len(rows) >= 2:
            print(' ', g, fmt_conv(rows, (0, 2)))
    print('== cfl (quadrangles)')
    for f, tg in ((2, 'f2'), (1, 'f1')):
        ref = dt_crit(os.path.join(res, 'cfl', f'{tg}_uncut', 'cfl.txt'))
        if not ref:
            continue
        for m in ('agglo', 'ext'):
            for v in ('final', 'prev', 'notm', 'nogc', 'g3'):
                w = worst(res, os.path.join('cfl', f'{tg}_{m}_{v}_R??'), ref)
                if w:
                    show_worst(f'{tg} {m} {v}', w)
            w = worst(res, os.path.join('cfl', f'{tg}_{m}_final_T0?'), ref)
            if w:
                show_worst(f'{tg} {m} final, near-tangential', w)
    for f, tg in ((2, 'f2'), (1, 'f1')):
        ref = dt_crit(os.path.join(res, 'cfl', f'{tg}_uncut', 'cfl.txt'))
        if not ref:
            continue
        for var in ('cl', 'own'):
            for em in (1, 10, 100, 1000):
                w = worst(res, os.path.join('cfl', f'em_{tg}_{var}{em}_R??'), ref)
                if w:
                    show_worst(f'{tg} etaM {var} {em}', w)
        for pre in (('rho_f2',) if f == 2 else ('rho_f1up', 'rho_f1c')):
            line = []
            for r in (0.01, 0.1, 1, 10, 100, 1000):
                vals = {}
                for m in ('agglo', 'ext'):
                    for k, (lo, _, _) in worst(res, os.path.join('cfl', f'{pre}_{m}_r{r:g}_R??'), ref).items():
                        vals[k] = min(vals.get(k, 9), lo)
                if vals:
                    line.append(f'{r:g}:' + '/'.join(f'{vals[k]:.2f}' for k in sorted(vals)))
            print(f'  {pre:9s}', ' '.join(line))
    ref3 = dt_crit(os.path.join(res, 'cfl', 'f2g3_uncut', 'cfl.txt'))
    ref1 = dt_crit(os.path.join(res, 'cfl', 'f2_uncut', 'cfl.txt'))
    if ref3 and ref1:
        print('  uncut leapfrog dt ratio gamma*/3gamma*:', ' '.join(f'k{k} {ref1[k]/ref3[k]:.2f}' for k in ref1 if k in ref3))
    print('== cflval (triangles, hexahedra, tetrahedra)')
    for mesh in ('tri', 'hex', 'tet'):
        for f in (2, 1):
            ref = dt_crit(os.path.join(res, 'cflval', f'{mesh}_f{f}_uncut', 'cfl.txt'))
            if not ref:
                continue
            for m in ('agglo', 'ext', 'ext_tm08', 'ext_tc0', 'ext_th05'):
                w = worst(res, os.path.join('cflval', f'{mesh}_f{f}_{m}_R??'), ref)
                if w:
                    show_worst(f'{mesh} f{f} {m}', w)
    print('== cut (max/min of the errors over the sweep, fluid and solid primal errors)')
    for f in (2, 1):
        for m in ('agglo', 'ext'):
            for k in (2, 3):
                e = []
                for d in sorted(glob.glob(os.path.join(res, 'cut', f'f{f}_{m}_k{k}_R??'))):
                    rows = read_errors(os.path.join(d, 'wave_errors.txt'))
                    if rows:
                        e.append((rows[-1]['e'][0], rows[-1]['e'][2]))
                if e:
                    a = np.array(e)
                    t = []
                    for tg in ('T06', 'T09'):
                        rows = read_errors(os.path.join(res, 'cut', f'f{f}_{m}_k{k}_{tg}', 'wave_errors.txt'))
                        if rows:
                            t.append(f"{tg} {rows[-1]['e'][0]:.2e}/{rows[-1]['e'][2]:.2e}")
                    print(f'  cut f{f} {m} k{k}: fluid {a[:,0].min():.2e}..{a[:,0].max():.2e} '
                          f'x{a[:,0].max()/a[:,0].min():.2f}, solid {a[:,1].min():.2e}..{a[:,1].max():.2e} '
                          f'x{a[:,1].max()/a[:,1].min():.2f} [{len(e)}]', ' '.join(t))
    print('== contrast (errors versus rho_s/rho_f relative to rho_s/rho_f = 1, fluid / solid primal)')
    for f in (2, 1):
        for m in ('agglo', 'ext'):
            for k in (1, 2, 3):
                rows1 = read_errors(os.path.join(res, 'contrast', f'f{f}_{m}_k{k}_r1', 'wave_errors.txt'))
                if not rows1:
                    continue
                line = []
                for r in (0.01, 0.1, 10, 100, 1000):
                    rows = read_errors(os.path.join(res, 'contrast', f'f{f}_{m}_k{k}_r{r:g}', 'wave_errors.txt'))
                    if rows:
                        line.append(f"{r:g}:{rows[0]['e'][0]/rows1[0]['e'][0]:.3f}/{rows[0]['e'][2]/rows1[0]['e'][2]:.3f}")
                print(f'  f{f} {m} k{k}', ' '.join(line))
    print('== energy (relative variation after t = 0.3; first order: relative decrease)')
    for d in sorted(glob.glob(os.path.join(res, 'energy', '*'))):
        p = os.path.join(d, 'energy.txt')
        if os.path.exists(p):
            E = np.loadtxt(p)
            t, e = E[:, 0], E[:, -1]
            m = t >= 0.3
            if m.any():
                print(f'  {os.path.basename(d)}: var {(e[m].max() - e[m].min()) / e[m].max():.2e}, '
                      f'E(end)/E(0.3) {e[m][-1] / e[m][0]:.4f}, t_end {t[-1]:.2f}')
    print('== gamma (errors 3 gamma* / gamma*, finest mesh; face iterations)')
    for m in ('agglo', 'ext'):
        for k in (2, 3):
            g1 = read_errors(os.path.join(res, 'gamma', f'{m}_k{k}_g1', 'wave_errors.txt'))
            g3 = read_errors(os.path.join(res, 'gamma', f'{m}_k{k}_g3', 'wave_errors.txt'))
            if g1 and g3:
                n = min(len(g1), len(g3))
                r = [g3[i]['e'][j] / g1[i]['e'][j] for i in range(n) for j in (0, 2)]
                o1 = read_out(os.path.join(res, 'gamma', f'{m}_k{k}_g1', 'out.txt'))
                o3 = read_out(os.path.join(res, 'gamma', f'{m}_k{k}_g3', 'out.txt'))
                its = (f"its {o1[max(o1)].get('its', float('nan')):.1f} / {o3[max(o3)].get('its', float('nan')):.1f}"
                       if o1 and o3 else '')
                print(f'  {m} k{k}: error ratio 3g*/g* {min(r):.2f}..{max(r):.2f}, {its}')
    print('== eff (time loop, s, finest mesh: first order / fully explicit second order / direct faces)')
    for m in ('agglo', 'ext'):
        for k in (1, 2, 3):
            line = []
            for v in ('f1', 'f2fe', 'f2direct'):
                o = read_out(os.path.join(res, 'eff', f'{v}_{m}_k{k}', 'out.txt'))
                if o:
                    last = o[max(o)]
                    line.append(f"{v} {last['loop']:.1f}s" + (f" its {last['its']:.1f}" if 'its' in last else ''))
            if line:
                print(f'  {m} k{k}:', ', '.join(line))


if __name__ == '__main__':
    (paper1 if sys.argv[1] == '1' else paper2)(sys.argv[2])
