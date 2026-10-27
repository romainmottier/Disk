#!/usr/bin/env python3
"""Semi-analytical references of the elastic test cases of paper 1 (free
surface and interface between two elastic media, straight line tilted with
respect to the mesh, -i 9 of unfitted_wave), computed by Gar6more2D (J. Diaz,
A. Ezziani, INRIA, CeCILL licence, https://gitlab.inria.fr/jdiaz/gar6more2d).

Gar6more2D computes the displacement U = grad Phi of the P point source,
Phi_tt - c_P^2 Delta Phi = delta(x - x_s) f(t) / c_P^2 (up to the amplitude),
in an infinite medium (type 1), a half-space y' > 0 with a free surface at
y' = 0 (type 2) or two half-spaces y' > 0 (source) and y' < 0 (type 4), f
being the derivative of order `deriv` of exp(-pi^2 f0^2 (t - t_d)^2). An
initial velocity v(0) = grad psi, psi = exp(-pi^2 |x - x_s|^2 / lambda^2),
lambda = c_P / f0 (c_P of the medium of the source), with zero displacement
and stress (unfitted_wave --init-gauss 1 with --problem free|solid2), gives
for t >> 1/f0 the velocity v = S d/dt U(deriv = 1) = -S U(deriv = 2), S =
c_P lambda / sqrt(pi) (Gar6more2D multiplies the source of order deriv by
(-1)^(deriv+1)), and the delay t_d (checked in an infinite medium: relative
differences below 5e-4 at N = 80, k = 3, both formulations).

The frame of Gar6more2D is that of the line: x' along t = (cos a, sin a),
y' along n = (-sin a, cos a), origin x_G = (0.5, 0.48); the medium of the
source lies above the line (y' > 0, the positive side of the level set of
-i 9). Gar6more2D assumes x' >= 0 for the receivers. The velocities are
returned in the global frame.

usage: wave_gar6more_elastic.py EXE OUT_DIR [lamb|bilayer]
       (writes OUT_DIR/<case>/<sensor>.csv)
"""
import math
import subprocess
import sys
from pathlib import Path

ALPHA = 20.0                  # angle of the line (degrees)
ORIGIN = (0.5, 0.48)          # point of the line
F0 = 10.0                     # central frequency
HS = 0.20                     # distance of the source to the line (in the upper medium): the initial Gaussian
                              # is negligible on the line (exp(-pi^2 HS^2 / lambda^2) = 2e-6)
DELAY = 2.0                   # t_d = DELAY / f0
T_END, DT, NINT = 0.35, 1e-4, 4000
T_CMP = 0.32                  # comparisons up to T_CMP: the reflections on the boundary of the unit square
                              # reach S3 (lamb) and S2 (bilayer) at t = 0.33
# media (rho, c_P, c_S): upper medium (source) and lower medium (interface)
UPPER = (1.0, math.sqrt(3.0), 1.0)
LOWER = (2.0, 2.2, 1.2)
# sensors (name, x', y'): close to the line and in depth, x' >= 0; the
# reflections on the boundary of the unit square reach them after T_END
CASES = {
    'lamb':    [("S1", 0.10, 0.01), ("S2", 0.30, 0.01), ("S3", 0.15, 0.10)],
    'bilayer': [("S1", 0.10, 0.05), ("S2", 0.30, 0.10), ("S3", 0.15, -0.06)],
}


def frame():
    a = math.radians(ALPHA)
    return (math.cos(a), math.sin(a)), (-math.sin(a), math.cos(a))


def to_global(xp, yp):
    t, n = frame()
    return (ORIGIN[0] + xp * t[0] + yp * n[0], ORIGIN[1] + xp * t[1] + yp * n[1])


def source():
    return to_global(0.0, HS)


def sensor_points(case):
    return [(name, to_global(xp, yp)) for name, xp, yp in CASES[case]]


def lame(m):
    rho, cp, cs = m
    mu = rho * cs * cs
    return mu, rho * cp * cp - 2.0 * mu, rho


def scaling():
    lam = UPPER[1] / F0
    return UPPER[1] * lam / math.sqrt(math.pi)


def compute(exe, out, case):
    out = Path(out) / case
    out.mkdir(parents=True, exist_ok=True)
    td = DELAY / F0
    S = scaling()
    t, n = frame()
    m1 = lame(UPPER)
    for name, xp, yp in CASES[case]:
        d = out / name
        d.mkdir(exist_ok=True)
        typ = 2 if case == 'lamb' else 4
        lines = [str(typ), "1", "2", repr(F0), "1", "0", repr(td), repr(HS), repr(yp), repr(xp), repr(xp), "1",
                 repr(td), repr(td + T_END), repr(DT), str(NINT), "%r %r %r" % m1]
        if typ == 4:
            lines += ["1", "%r %r %r" % lame(LOWER)]
        (d / "Gar6more2D.dat").write_text("\n".join(lines) + "\n")
        with open(d / "log.txt", "w") as log:
            subprocess.run([exe], cwd=d, stdout=log, stderr=subprocess.STDOUT, check=True)

        def read(f):
            rows = [[float(v) for v in l.split()] for l in (d / f).read_text().splitlines() if l.strip()]
            return [r[0] - td for r in rows], [r[1] for r in rows]

        tt, Ux = read("Ux.dat")
        _, Uy = read("Uy.dat")
        with open(out / f"{name}.csv", "w") as f:
            f.write(f"# Gar6more2D {case}, sensor {name} (x' = {xp}, y' = {yp}), S = {S:.12g}, delay {DELAY}/f0\n")
            f.write("t,vx,vy\n")
            for i in range(len(tt)):
                vt, vn = -S * Ux[i], -S * Uy[i]
                f.write(f"{tt[i]:.12e},{vt * t[0] + vn * n[0]:.12e},{vt * t[1] + vn * n[1]:.12e}\n")
    (out / "reference.txt").write_text(
        f"case {case}, alpha {ALPHA}, origin {ORIGIN}, upper {UPPER}, lower {LOWER}, f0 {F0}, source {source()}, "
        f"sensors {sensor_points(case)}, S {S}, delay {DELAY}/f0, T {T_END}, dt {DT}, nint {NINT}\n")


def load(out, case, name):
    lines = [l for l in (Path(out) / case / f"{name}.csv").read_text().splitlines() if l and not l.startswith("#")]
    keys = lines[0].split(",")
    cols = {k: [] for k in keys}
    for l in lines[1:]:
        for k, v in zip(keys, l.split(",")):
            cols[k].append(float(v))
    return cols


if __name__ == "__main__":
    exe, out = str(Path(sys.argv[1]).resolve()), sys.argv[2]
    cases = sys.argv[3:] or list(CASES)
    for c in cases:
        compute(exe, out, c)
