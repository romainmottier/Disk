#!/usr/bin/env python3
"""Semi-analytical reference of the Ricker test case of the unfitted wave
preprint (tilted fluid-solid line, -i 9 of unfitted_wave), computed by
Gar6more2D (J. Diaz, A. Ezziani, INRIA, CeCILL licence,
https://gitlab.inria.fr/jdiaz/gar6more2d).

Gar6more2D solves, in two half-spaces (fluid y' > 0, solid y' < 0, interface
y' = 0), P_tt - c^2 Delta P = delta(x - x_s) f(t), point source x_s = (0, h_s),
f the derivative of order `deriv` of exp(-pi^2 f0^2 (t - t_d)^2). An initial
Gaussian pressure p(0) = A exp(-pi^2 |x - x_s|^2 / lambda^2), lambda = c_f / f0,
zero velocity (unfitted_wave --init-gauss 1), gives for t >> 1/f0 the same
solution as the point source with deriv = 1, up to the scaling
p = S P, v = -S V, S = c_f A lambda / sqrt(pi), and the delay t_d.

The frame of Gar6more2D is that of the interface: x' along the tangent
t = (cos a, sin a), y' along the normal n = (-sin a, cos a) (into the fluid),
origin x_G = (0.5, 0.48). The velocities are returned in the global frame.

usage: wave_gar6more.py EXE OUT_DIR   (writes OUT_DIR/<sensor>.csv)
"""
import math
import subprocess
import sys
from pathlib import Path

ALPHA = 20.0                          # angle of the interface (degrees)
ORIGIN = (0.5, 0.48)                  # point of the interface
FLUID = (1.0, 1.0)                    # rho_f, c_f
SOLID = (2.0, 2.2, 1.2)               # rho_s, c_P, c_S
F0 = 10.0                             # central frequency (lambda = c_f / f0)
HS = 0.12                             # distance of the source to the interface
# sensors in the frame of the interface: name, x', y' (fluid sensors out of
# the region of the head waves, x' < (h_s + y') tan(asin(c_f / c_P)), where
# the conical contribution of Gar6more2D is spoiled by a precursor); the
# reflections on the boundary of the unit square reach the sensors after
# T_END
SENSORS = [("Sf", 0.06, 0.03), ("Ss", 0.15, -0.05), ("Sf2", -0.12, 0.20)]
T_END, DT, NINT = 0.375, 1e-4, 4000


def frame():
    a = math.radians(ALPHA)
    return (math.cos(a), math.sin(a)), (-math.sin(a), math.cos(a))


def to_global(xp, yp):
    t, n = frame()
    return (ORIGIN[0] + xp * t[0] + yp * n[0], ORIGIN[1] + xp * t[1] + yp * n[1])


def source():
    return to_global(0.0, HS)


def sensor_points():
    return [(name, to_global(xp, yp), yp > 0) for name, xp, yp in SENSORS]


def compute(exe, out, delay=2.0):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    rho_f, c_f = FLUID
    rho_s, cp, cs = SOLID
    mu = rho_s * cs * cs
    lam_s = rho_s * cp * cp - 2.0 * mu
    lam = c_f / F0
    S = c_f * lam / math.sqrt(math.pi)
    td = delay / F0
    t, n = frame()
    for name, xp, yp in SENSORS:
        d = out / name
        d.mkdir(exist_ok=True)
        lines = ["4", "0", "1", repr(F0), "1", repr(td), repr(HS), repr(yp), repr(xp), repr(xp), "1",
                 repr(td), repr(td + T_END), repr(DT), str(NINT), f"{rho_f * c_f * c_f!r} {rho_f!r}", "1",
                 f"{mu!r} {lam_s!r} {rho_s!r}"]
        (d / "Gar6more2D.dat").write_text("\n".join(lines) + "\n")
        with open(d / "log.txt", "w") as log:
            subprocess.run([exe], cwd=d, stdout=log, stderr=subprocess.STDOUT, check=True)

        def read(f):
            rows = [[float(v) for v in l.split()] for l in (d / f).read_text().splitlines() if l.strip()]
            return [r[0] - td for r in rows], [r[1] for r in rows]

        tt, P = read("P.dat")
        _, Ux = read("Ux.dat")
        _, Uy = read("Uy.dat")
        with open(out / f"{name}.csv", "w") as f:
            f.write(f"# Gar6more2D, sensor {name} (x' = {xp}, y' = {yp}), S = {S:.12g}, delay {delay}/f0\n")
            f.write("t,p,vx,vy\n")
            for i in range(len(tt)):
                # velocities: -S V in the frame of the interface, rotated to the global frame
                vt, vn = -S * Ux[i], -S * Uy[i]
                f.write(f"{tt[i]:.12e},{S * P[i]:.12e},{vt * t[0] + vn * n[0]:.12e},{vt * t[1] + vn * n[1]:.12e}\n")
    (out / "reference.txt").write_text(
        f"alpha {ALPHA}, origin {ORIGIN}, fluid {FLUID}, solid {SOLID}, f0 {F0}, source {source()}, "
        f"sensors {sensor_points()}, S {S}, delay {delay}/f0, T {T_END}, dt {DT}, nint {NINT}\n")


def load(out, name):
    lines = [l for l in (Path(out) / f"{name}.csv").read_text().splitlines() if l and not l.startswith("#")]
    keys = lines[0].split(",")
    cols = {k: [] for k in keys}
    for l in lines[1:]:
        for k, v in zip(keys, l.split(",")):
            cols[k].append(float(v))
    return cols


if __name__ == "__main__":
    exe, out = str(Path(sys.argv[1]).resolve()), sys.argv[2]
    delay = float(sys.argv[3]) if len(sys.argv) > 3 else 2.0
    compute(exe, out, delay)
