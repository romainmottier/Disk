#!/usr/bin/env python3
"""Statistics of the computer-assisted proof (Appendix B of paper 1) and check that the certified boxes cover the
parameter domain: leaf boxes per chart and pass, smallest certified margin relative to lambda_D, CPU time.

Passes: full3/ (phi >= 5 deg) and small/ (phi < 5 deg: chart u, charts (x*, j0 = 0, 1)) on initial grids, the
column phi in [0, 0.2] deg of the chart u redone after the fix of the ball of sin(phi) at phi = 0 (u_phi0), the
cells alone (single), the second pass on the failed boxes (repair), the boxes left by it and the last column
phi -> pi/4 (whose float end is 3e-17 below pi/4) certified with the pruning by translation (special, special2),
and the blow-up of the corner (phi, u) = (0, -1) (corner_h), which covers, with the chart (x*, 0), the boxes of
the chart u at this corner (special3: a box of special at the corner (pi/4, -1), redone with the pruning by
central symmetry).  usage: cap_stats.py [dir]"""
import glob, json, math, os, sys
d = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
LAM_D = 280.6179516699
P4 = math.radians(45)                  # float end of the domain, 3e-17 below pi/4
COL0 = math.radians(0.2) + 1e-15       # first column of the chart u at small angles (redone)


def load(pattern):
    R = []
    for f in sorted(glob.glob(os.path.join(d, pattern))):
        R += [json.loads(l) for l in open(f)]
    return R


first_col = lambda b: b[1] <= COL0
last_col = lambda b: b[1] == P4

full3 = load('full3/*.jsonl')
small_u = [r for r in load('small/u.jsonl') if not first_col(r['box'])]
u_phi0 = load('small/u_phi0.jsonl')
x0, x1 = load('small/x0.jsonl'), load('small/x1.jsonl')
single = load('single.jsonl')
repair = [r for r in load('repair.jsonl') if not first_col(r['box'])]
special = load('special.jsonl')
special2 = load('special2.jsonl') + load('special3.jsonl')
corner = load('corner_h.jsonl')

tot = dict(leaves=0, t=0.0)
mins = []
for name, R in (('chart (phi, u), phi >= 5 deg', full3), ('chart (phi, u), phi < 5 deg', small_u + u_phi0),
                ('chart (phi, x*), j0 = 0', x0), ('chart (phi, x*), j0 = 1', x1), ('cells alone', single),
                ('repair', repair), ('special', special + special2), ('corner (r, h)', corner)):
    if not R:
        continue
    fail = [r for r in R if r.get('fail')]
    sl = [r['slack'] for r in R if not r.get('fail') and r.get('slack') is not None]
    t = sum(r.get('t', 0.0) for r in R)
    print(f'{name:32s} leaves {len(R):7d}  failures {len(fail):4d}  min margin/lambda_D '
          f'{min(sl) / LAM_D if sl else float("nan"):.2e}  cpu {t / 3600:.1f} h  '
          f'max depth {max(r.get("depth", 0) for r in R)}')
    tot['leaves'] += len(R)
    tot['t'] += t
    mins += sl
print(f'total leaves {tot["leaves"]}, cpu {tot["t"] / 3600:.1f} h, min margin/lambda_D {min(mins) / LAM_D:.2e}')

# coverage: every box to replace (failed, or certified on a float box short of pi/4) must be covered by the
# certified leaves of the later passes
area = lambda b: (b[1] - b[0]) * (b[3] - b[2])
inside = lambda a, b: a[0] >= b[0] - 1e-15 and a[1] <= b[1] + 1e-15 and a[2] >= b[2] - 1e-15 and a[3] <= b[3] + 1e-15
ok = lambda R: [r['box'] for r in R if not r.get('fail')]
# the corner: the boxes of the chart u with phi <= 5 deg are covered by the chart (x*, 0) (x* <= 6: no failure)
# and by corner_h (x* >= 6, r <= 1/6) when h = w (1 + tan(phi)) <= h1
corner_ok = bool(corner) and not any(r.get('fail') for r in corner) and not any(r.get('fail') for r in x0)
h1 = max(r['box'][3] for r in corner) if corner else 0.0
r1 = max(r['box'][1] for r in corner) if corner else 0.0
corner_cov = lambda b: (corner_ok and r1 >= 1 / 6 and b[2] >= -1 and b[1] <= math.radians(5)
                        and (1 + b[3]) / 2 * (1 + math.tan(b[1])) <= h1)
# the leaves of repair touching pi/4 were redone by special (not counted twice)
later = ok(u_phi0) + [b for b in ok(repair) if not last_col(b)] + ok(special) + ok(special2) + \
    [r['box'] for r in special + special2 if r.get('fail') and corner_cov(r['box'])]
todo = [r['box'] for r in full3 + small_u + single if r.get('fail') or last_col(r['box'])] + \
    [r['box'] for r in u_phi0 + x0 + x1 if r.get('fail')]
left = [b for b in todo if sum(area(c) for c in later if inside(c, b)) < area(b) * (1 - 1e-9)]
nfail = sum(1 for r in full3 + small_u + u_phi0 + x0 + x1 + single if r.get('fail'))
print(f'boxes failed on the initial grids {nfail}, boxes to replace {len(todo)}, not covered by certified leaves '
      f'of the later passes: {len(left)}')
for b in left[:10]:
    print('   ', [round(math.degrees(b[0]), 5), round(math.degrees(b[1]), 5), b[2], b[3]])
nc = sum(1 for r in special + special2 if r.get('fail') and corner_cov(r['box']))
print(f'boxes of the corner (phi, u) = (0, -1) covered by the charts (x*, 0) and (r, h): {nc}')
# the leaves of the initial grids fill the domain of each chart
for name, R, dom in (('chart u, phi >= 5', full3, (math.radians(5), P4, -1.0, 1.0)),
                     ('chart u, phi < 5', small_u + u_phi0, (0.0, math.radians(5), -1.0, 1.0)),
                     ('chart x*, j0 = 0', x0, (0.0, math.radians(5), -5.0, 6.0)),
                     ('chart x*, j0 = 1', x1, (0.0, math.radians(5), -5.0, 6.0))):
    a = sum(area(r['box']) for r in R)
    print(f'{name:20s} leaves cover {a / area(dom):.12f} of the domain')
