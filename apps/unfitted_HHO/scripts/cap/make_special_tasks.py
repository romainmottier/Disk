#!/usr/bin/env python3
"""Tasks of special.py: the boxes left by repair.py (outside the column phi < 0.2 deg of the chart u, redone as
small/u_phi0) and the boxes of the last column phi -> pi/4, whose float end math.radians(45) lies 3e-17 below
pi/4 (special.py extends them to the exact end tan(phi) = 1); second file: the failed boxes of small/u_phi0.
usage: make_special_tasks.py dir"""
import json, math, os, sys
d = sys.argv[1]
P4, COL0 = math.radians(45), math.radians(0.2) + 1e-15
load = lambda f: [json.loads(l) for l in open(os.path.join(d, f))]
rep = load('repair.jsonl')
last = [r for r in load('full3/phi_40_45.jsonl') if r['box'][1] == P4]
tasks = [r for r in rep if r.get('fail') and COL0 < r['box'][1] != P4]
tasks += [r for r in last if not r.get('fail')]
tasks += [r for r in rep if r['box'][1] == P4]
with open(os.path.join(d, 'special_tasks.jsonl'), 'w') as f:
    for r in tasks:
        f.write(json.dumps(dict(box=r['box'], depth=r['depth'], fail=True)) + '\n')
with open(os.path.join(d, 'special_tasks2.jsonl'), 'w') as f:
    for r in load('small/u_phi0.jsonl'):
        if r.get('fail'):
            f.write(json.dumps(dict(box=r['box'], depth=r['depth'], fail=True)) + '\n')
