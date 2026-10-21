#!/usr/bin/env python3
"""Plot the snapshots of unfitted_wave --test 1 (snapshot_<i>.bin): pressure
in the fluid and velocity magnitude in the solid, with the interface.

usage: wave_snapshots.py DIR [DIR ...] --out FILE.png [--clip 0.5]
"""
import argparse
import glob
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm


def read_snapshot(path):
    with open(path, "rb") as f:
        nx, ny = np.frombuffer(f.read(8), dtype=np.int32)
        t = np.frombuffer(f.read(8), dtype=np.float64)[0]
        data = np.frombuffer(f.read(), dtype=np.float32)
    n = nx * ny
    mask = data[:n].reshape(ny, nx)
    pres = data[n:2*n].reshape(ny, nx)
    vel = data[2*n:].reshape(-1, ny, nx)
    return t, mask, pres, vel


def plot_panel(ax, path, clip_p, clip_v):
    t, mask, pres, vel = read_snapshot(path)
    vmag = np.sqrt((vel**2).sum(axis=0))
    p = np.ma.masked_where(mask != 0, pres)
    v = np.ma.masked_where(mask != 1, vmag)
    ext = (0, 1, 0, 1)
    ax.imshow(p, origin="lower", extent=ext, cmap="RdBu_r", norm=TwoSlopeNorm(0.0, -clip_p, clip_p))
    ax.imshow(v, origin="lower", extent=ext, cmap="magma", vmin=0, vmax=clip_v)
    ax.contour(np.linspace(0, 1, mask.shape[1]), np.linspace(0, 1, mask.shape[0]), mask, levels=[0.5],
               colors="k", linewidths=0.6)
    ax.set_title(f"$t = {t:.2f}$")
    ax.set_xticks([]); ax.set_yticks([])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dirs", nargs="+")
    ap.add_argument("--out", required=True)
    ap.add_argument("--clip", type=float, default=0.3, help="fraction of the max used for the color scales")
    a = ap.parse_args()
    rows = []
    for d in a.dirs:
        rows.append(sorted(glob.glob(os.path.join(d, "snapshot_*.bin")),
                           key=lambda s: int(s.split("_")[-1].split(".")[0])))
    ncol = max(len(r) for r in rows)
    fig, axes = plt.subplots(len(rows), ncol, figsize=(3.2*ncol, 3.2*len(rows)), squeeze=False)
    for i, r in enumerate(rows):
        pm = max(np.abs(read_snapshot(p)[2]).max() for p in r)
        vm = max(np.sqrt((read_snapshot(p)[3]**2).sum(axis=0)).max() for p in r)
        for j, p in enumerate(r):
            plot_panel(axes[i, j], p, a.clip*pm, a.clip*vm)
    fig.tight_layout()
    fig.savefig(a.out, dpi=150)


if __name__ == "__main__":
    main()
