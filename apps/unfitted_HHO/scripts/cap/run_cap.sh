#!/bin/bash
# Computer-assisted proof of Appendix B of paper 1 (straight free surfaces on Cartesian meshes, k = 1): every
# group of cut subcells satisfies lambda_G <= lambda_D.  Needs python3 with numpy, scipy and python-flint
# (pip install python-flint).  Outputs in OUT (default ./cap_results); about 100 CPU hours (8 hours on 12 cores).
#   corner.py      corner lemma (Proposition 6.4) for k = 1, 2
#   single.py      cells alone in their groups (own fraction >= 0.9), in the coordinates of their cut
#   run_proof.py   boxes of (phi, u) for 5 <= phi <= 45 degrees, then (phi, u) and (phi, x*) for phi < 5
#   repair.py      second pass on the boxes that failed at the maximal depth
#   special.py     boxes left by repair.py (lines through collinear vertices: pruning by translation, splitting at
#                  the slopes 0, 1/3, 1/2, 1) and the last column phi -> pi/4 (exact end tan(phi) = 1)
#   corner_h.py    blow-up (r, h) of the corner (phi, u) = (0, -1) (lines crossing y = 0 beyond x* = 6)
#   cap_stats.py   statistics and check that the certified boxes cover the domain
#   validate.py    comparison of the local model with the C++ certificate (needs UWAVE_EXPORT matrices)
cd "$(dirname "$0")"
OUT=${OUT:-cap_results}
NW=${NW:-12}
mkdir -p $OUT/full3 $OUT/small
python3 corner.py 0.0005 1 > $OUT/corner_k1.txt
python3 corner.py 0.0005 2 > $OUT/corner_k2.txt
python3 single.py $OUT/single.jsonl 0.0005 $NW > $OUT/single.log
for p0 in 5 10 15 20 25 30 35 40; do
  p1=$((p0 + 5))
  python3 run_proof.py $OUT/full3/phi_${p0}_${p1}.jsonl $p0 $p1 22 500 $NW 1e9 3 > $OUT/full3/phi_${p0}_${p1}.log
done
# chart u at small angles: the column phi < 0.2 deg apart (small/u_phi0), as in the published run
python3 run_proof.py $OUT/small/u.jsonl 0.2 5 24 400 $NW 1e9 3 u > $OUT/small/u.log
python3 run_proof.py $OUT/small/u_phi0.jsonl 0 0.2 1 400 $NW 1e9 3 u > $OUT/small/u_phi0.log
python3 run_proof.py $OUT/small/x0.jsonl 0 5 25 360 $NW 1e9 3 x0 > $OUT/small/x0.log
python3 run_proof.py $OUT/small/x1.jsonl 0 5 25 360 $NW 1e9 3 x1 > $OUT/small/x1.log
python3 repair.py $OUT/repair.jsonl 3 $NW $OUT/full3/*.jsonl $OUT/small/u.jsonl $OUT/small/x0.jsonl $OUT/small/x1.jsonl > $OUT/repair.log
python3 make_special_tasks.py $OUT
python3 special.py $OUT/special.jsonl 5 $NW $OUT/special_tasks.jsonl > $OUT/special.log
python3 special.py $OUT/special2.jsonl 6 $NW $OUT/special_tasks2.jsonl > $OUT/special2.log
python3 corner_h.py $OUT/corner_h.jsonl 16 16 1e-4 $NW 4 > $OUT/corner_h.log
python3 cap_stats.py $OUT > $OUT/stats.txt
