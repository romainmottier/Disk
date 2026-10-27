#!/usr/bin/env python3
"""Validation of the local model (float) against the certificate of the C++
code on exported configurations (UWAVE_EXPORT, line -i 9 at the angle -R through
(0.5, line_y), N cells per direction).  usage: validate.py dir R line_y [N]"""
import sys, os, math
import numpy as np
from hho_local import Config, FloatBackend
from group import Element, float_group, schur_lambda, critical_weight, Assembler

d, R, y0 = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
N = int(sys.argv[4]) if len(sys.argv) > 4 else 40

rows = [l.split() for l in open(os.path.join(d, 'elements.txt')) if not l.startswith('#')]
cell_of = {}
info = {}
for r in rows:
    e = int(r[0])
    cx, cy = float(r[13]), float(r[14])
    cell = (round(cx * N - 0.5), round(cy * N - 0.5))
    cell_of[e] = cell
    info[e] = dict(ill=r[4] == '1', partner=int(r[5]), frac=float(r[8]), regular=r[12] == '1')

# line of the C++ code: direction (cos R, sin R) through (0.5, y0) (fluid above): n = (-sin R, cos R)
a = math.radians(R)
nx, ny = -math.sin(a), math.cos(a)
c = nx * 0.5 * N + ny * y0 * N

# groups
par = {e: e for e in info}
def find(x):
    while par[x] != x:
        par[x] = par[par[x]]
        x = par[x]
    return x
for e, v in info.items():
    if v['partner'] >= 0:
        par[find(e)] = find(v['partner'])
groups = {}
for e in info:
    groups.setdefault(find(e), []).append(e)
cut_groups = [g for g in groups.values() if any(info[e]['frac'] < 1 - 1e-12 for e in g) or len(g) > 1]

cells = set()
for g in cut_groups:
    for e in g:
        cells.add(cell_of[e])
reg = next(e for e in info if info[e]['regular'] and info[e]['frac'] == 1.0 and all(3 <= x <= N - 4 for x in cell_of[e]))
cells.add(cell_of[reg])
KDEG = int(os.environ.get('KDEG', '1'))
cfg = Config(FloatBackend, nx, ny, c, sorted(cells), k=KDEG)

def faces_any(edge):
    p = cfg.piece(edge)
    return p[3] - p[2] > 1e-13

def faces_ok(edge):
    i, j, o = edge
    if (o == 0 and (j == 0 or j == N)) or (o == 1 and (i == 0 or i == N)):
        return False   # boundary of the domain (Dirichlet)
    return faces_any(edge)

elems = {}
for e, v in info.items():
    if cell_of[e] not in cells:
        continue
    elems[e] = Element(cell_of[e], ill=v['ill'])
for e, v in info.items():
    if e in elems and v['partner'] >= 0:
        p = elems[v['partner']]
        (p.deps if v['ill'] else p.mdeps).append(cell_of[e])

asm = Assembler(cfg, faces_any)   # gamma*: the boundary faces count
by_cell = {el.cell: el for el in elems.values()}
greg = critical_weight(asm, elems[reg], by_cell)
gamma = {}
for e, el in elems.items():
    if info[e]['regular']:
        gamma[el.cell] = greg
    elif not el.ill:
        gamma[el.cell] = min(critical_weight(asm, el, by_cell), greg)
for e, el in elems.items():
    if el.ill:
        gamma[el.cell] = gamma[cell_of[info[e]['partner']]]

K, M, nc = float_group(cfg, list(elems.values()), [cell_of[reg]], faces_ok, gamma)
lD = schur_lambda(K[:nc, :nc], M, nc)
print(f'gamma_reg {greg:.6f}  lambda_D {lD:.6f} (x N^2 = {lD * N * N:.1f})')
res = []
for g in cut_groups:
    gc = [cell_of[e] for e in g]
    K, M, nc = float_group(cfg, list(elems.values()), gc, faces_ok, gamma)
    lam = schur_lambda(K, M, nc)
    res.append((lam / lD, g))
res.sort(key=lambda x: -x[0])
for r, g in res[:6]:
    print(f'  {r:.6f}  ' + ' '.join(f'{e}{"d" if info[e]["ill"] else ""}({info[e]["frac"]:.3g})' for e in g))
