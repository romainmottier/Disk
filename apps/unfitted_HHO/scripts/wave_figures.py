#!/usr/bin/env python3
"""Figures of the preprint on unfitted HHO methods for elasto-acoustic waves,
from the results of run_wave_paper.py.

usage: wave_figures.py RESULTS_DIR FIGURES_DIR [--only conv2d,conv3d,cfl,energy,app]
"""
import argparse
import glob
import os
import re

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

KCOL = {1: "tab:blue", 2: "tab:orange", 3: "tab:green", 4: "tab:red"}
KMARK = {1: "o", 2: "s", 3: "^", 4: "D"}
METHODS = (("agglo", "-", "agglomeration"), ("ext", "--", "extension"))


def style():
    plt.rcParams.update({"font.size": 8, "axes.titlesize": 8, "legend.fontsize": 6.5, "lines.linewidth": 1.0,
                         "lines.markersize": 3.5, "axes.grid": True, "grid.alpha": 0.3, "figure.dpi": 150,
                         "savefig.bbox": "tight"})


def read_errors(path):
    """wave_errors.txt: k level h dt steps e1 e2 e3 e4"""
    rows = []
    if not os.path.exists(path):
        return rows
    for l in open(path):
        if l.startswith("#") or not l.strip():
            continue
        t = l.split()
        rows.append((int(t[0]), int(t[1]), float(t[2]), [float(x) for x in t[5:9]]))
    return rows


def slope_triangle(ax, h, e, p, text_left=True, scale=0.5):
    """triangle of slope p below the last segment of the curve (h, e)"""
    h0, h1 = h[-2], h[-1]
    e1 = e[-1] * scale
    e0 = e1 * (h0 / h1)**p
    ax.plot([h1, h0, h0, h1], [e1, e1, e0, e1], color="0.3", lw=0.6)
    ax.text(h0 * 1.05, np.sqrt(e0 * e1), f"{p}", fontsize=6, va="center", color="0.3")


def conv_panel(ax, data, field, ks, title, order_of_k):
    """data[(method, k)] = rows; field index 0..3"""
    for m, ls, mlab in METHODS:
        for k in ks:
            rows = data.get((m, k), [])
            if len(rows) < 2:
                continue
            h = np.array([r[2] for r in rows])
            e = np.array([r[3][field] for r in rows])
            ax.loglog(h, e, ls, color=KCOL[k], marker=KMARK[k], mfc=KCOL[k] if m == "agglo" else "white",
                      label=f"$k={k}$, {mlab}")
    for k in ks:
        rows = data.get(("agglo", k), [])
        if len(rows) >= 2:
            h = np.array([r[2] for r in rows])
            e = np.array([r[3][field] for r in rows])
            slope_triangle(ax, h, e, order_of_k(k))
    ax.set_title(title)
    ax.set_xlabel("$h$")
    ax.invert_xaxis()


def fig_conv2d(res, out, group="conv2d", forms=(1, 2), ks=(1, 2, 3, 4)):
    for f, fields in ((1, [("$\\|p-p_h\\|$ (fluid)", 0), ("$\\|\\mathbf{q}-\\mathbf{q}_h\\|$ (fluid)", 1),
                            ("$\\|\\mathbf{v}-\\mathbf{v}_h\\|$ (solid)", 2),
                            ("$\\|\\sigma-\\sigma_h\\|$ (solid)", 3)]),
                      (2, [("$\\|\\phi-\\phi_h\\|$ (fluid)", 0), ("$\\|\\partial_t\\phi-\\dot{\\phi}_h\\|$ (fluid)", 1),
                           ("$\\|\\mathbf{u}-\\mathbf{u}_h\\|$ (solid)", 2),
                           ("$\\|\\partial_t\\mathbf{u}-\\dot{\\mathbf{u}}_h\\|$ (solid)", 3)])):
        if f not in forms:
            continue
        data = {}
        for m, _, _ in METHODS:
            for k in ks:
                data[(m, k)] = read_errors(os.path.join(res, group, f"f{f}_{m}_k{k}", "wave_errors.txt"))
        fig, axes = plt.subplots(2, 2, figsize=(7.0, 6.2))
        order = (lambda k: k + 1) if f == 1 else (lambda k: k + 2)
        for ax, (title, i) in zip(axes.flat, fields):
            conv_panel(ax, data, i, ks, title, order)
        for ax in axes.flat:
            ax.legend(ncol=2, loc="lower left")
        fig.tight_layout()
        fig.savefig(os.path.join(out, f"{group}_f{f}.pdf"))
        plt.close(fig)


def fig_conv3d(res, out):
    for f in (1, 2):
        fig, axes = plt.subplots(2, 2, figsize=(7.0, 6.2))
        for row, (M, mname) in enumerate(((3, "hexahedra"), (4, "tetrahedra"))):
            data = {}
            for m, _, _ in METHODS:
                for k in (1, 2, 3):
                    rows = []
                    for d in sorted(glob.glob(os.path.join(res, "conv3d", f"M{M}_f{f}_{m}_k{k}_N*"))):
                        r = read_errors(os.path.join(d, "wave_errors.txt"))
                        rows += r
                    rows.sort(key=lambda r: -r[2])
                    data[(m, k)] = rows
            order = (lambda k: k + 1) if f == 1 else (lambda k: k + 2)
            names = ("$p$", "$\\mathbf{v}$") if f == 1 else ("$\\phi$", "$\\mathbf{u}$")
            for col, (i, nm, med) in enumerate(((0, names[0], "fluid"), (2, names[1], "solid"))):
                ax = axes[row, col]
                conv_panel(ax, data, i, (1, 2, 3), f"{mname}: $L^2$ error of {nm} ({med})", order)
                ax.legend(ncol=2, loc="lower left")
        fig.tight_layout()
        fig.savefig(os.path.join(out, f"conv3d_f{f}.pdf"))
        plt.close(fig)


def read_cfl(path):
    """cfl.txt: f method k l R theta etaM etaN fmin h rho lam cfl_a cfl_b"""
    rows = []
    if os.path.exists(path):
        for l in open(path):
            t = l.split()
            rows.append(dict(f=int(t[0]), m=int(t[1]), k=int(t[2]), R=float(t[4]), th=float(t[5]),
                             etaM=float(t[6]), fmin=float(t[8]), h=float(t[9]), a=float(t[12]), b=float(t[13])))
    return rows


def cfl_value(r, f):
    """first order: ERK4 (cfl_a); second order: leapfrog (cfl_a)"""
    return r["a"]


def fig_cfl(res, out):
    base = os.path.join(res, "cfl")
    ref = {}
    for tag in ("f1", "f2", "f2s"):
        rows = read_cfl(os.path.join(base, f"{tag}_uncut_solid", "cfl.txt"))
        for r in rows:
            ref[(tag, r["k"])] = cfl_value(r, r["f"])

    def sweep(prefix):
        out = {}
        for d in sorted(glob.glob(os.path.join(base, prefix + "_R??"))):
            for r in read_cfl(os.path.join(d, "cfl.txt")):
                out.setdefault(r["k"], []).append((r["R"], cfl_value(r, r["f"]), r["fmin"]))
        for k in out:
            out[k].sort()
        return out

    # (1) ratio to the uncut mesh along the sweep of the cuts
    tags = (("f1", "first order, ERK(4)"), ("f2", "second order, leapfrog, $\\gamma=1$"),
            ("f2s", "second order, leapfrog, $\\gamma_D=3\\gamma_D^\\star$"))
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.6), sharey=True)
    for ax, (tag, title) in zip(axes, tags):
        for m, ls, mlab in METHODS:
            sw = sweep(f"{tag}_{m}")
            for k in sorted(sw):
                if (tag, k) not in ref:
                    continue
                R = np.array([x[0] for x in sw[k]])
                c = np.array([x[1] for x in sw[k]]) / ref[(tag, k)]
                ax.plot(R, c, ls, color=KCOL[k], marker=KMARK[k], ms=2.5, mfc=KCOL[k] if m == "agglo" else "white",
                        label=f"$k={k}$, {mlab}")
        ax.set_title(title)
        ax.set_xlabel("radius $R$")
        ax.set_yscale("log")
        ax.legend(ncol=2, loc="lower left", fontsize=5.5)
    axes[0].set_ylabel("$\\Delta t_{\\rm crit}/\\Delta t_{\\rm crit}^{\\rm uncut}$")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "cfl_sweep.pdf"))
    plt.close(fig)

    # (2) worst case over the cuts versus the threshold, (3) versus eta_M
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.6))
    for ax, tag, title in ((axes[0], "f1", "first order"), (axes[1], "f2", "second order")):
        for m, ls, mlab in METHODS:
            ths, worst = [], {}
            for th in (0.1, 0.2, 0.3, 0.4, 0.5):
                prefix = f"{tag}_{m}" if th == 0.3 else f"{tag}_{m}_th{th}"
                sw = sweep(prefix)
                if not sw:
                    continue
                ths.append(th)
                for k in sw:
                    worst.setdefault(k, []).append((th, min(x[1] for x in sw[k]) / ref.get((tag, k), np.nan)))
            for k in sorted(worst):
                ax.plot([w[0] for w in worst[k]], [w[1] for w in worst[k]], ls, color=KCOL[k], marker=KMARK[k], mfc=KCOL[k] if m == "agglo" else "white",
                        label=f"$k={k}$, {mlab}")
        ax.set_title(f"{title}: worst case over the cuts")
        ax.set_xlabel("threshold $\\vartheta$")
        ax.legend(ncol=2, fontsize=5.5)
    ax = axes[2]
    for tag, ls, title in (("f1", "-", "first order"), ("f2", "--", "second order")):
        worst = {}
        ems = []
        for em in (1, 10, 100, 1000, 10000):
            prefix = f"{tag}_ext" if em == 1000 else f"{tag}_ext_eM{em}"
            sw = sweep(prefix)
            if not sw:
                continue
            ems.append(em)
            for k in sw:
                worst.setdefault(k, []).append((em, min(x[1] for x in sw[k]) / ref.get((tag, k), np.nan)))
        for k in sorted(worst):
            ax.semilogx([w[0] for w in worst[k]], [w[1] for w in worst[k]], ls, color=KCOL[k], marker=KMARK[k], label=f"$k={k}$, {title}")
    ax.set_title("extension: worst case versus $\\eta_M$")
    ax.set_xlabel("$\\eta_M$")
    ax.set_yscale("log")
    ax.legend(ncol=1, fontsize=5.5)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "cfl_parameters.pdf"))
    plt.close(fig)


def fig_energy(res, out, t_off=0.3):
    """discrete energy: Ricker source, then free evolution (t > t_off)"""
    fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.7))
    cols = {1: "tab:blue", 2: "tab:red"}
    for f in (1, 2):
        for m, ls, mlab in METHODS:
            p = os.path.join(res, "energy", f"f{f}_{m}", "energy.txt")
            if not os.path.exists(p):
                continue
            d = np.loadtxt(p)
            lab = ("first order, ERK(4)" if f == 1 else "second order, leapfrog") + f", {mlab}"
            ax[0].plot(d[:, 0], d[:, 1] / d[:, 1].max(), ls, color=cols[f], label=lab)
            sel = d[:, 0] >= t_off
            e0 = d[sel][0, 1]
            var = np.abs(d[sel, 1] - e0) / e0
            ax[1].semilogy(d[sel, 0], np.maximum(var, 1e-17), ls, color=cols[f], label=lab)
    ax[0].set_xlabel("$t$")
    ax[0].set_ylabel("$\\mathcal{E}_h(t)/\\max_t\\mathcal{E}_h$")
    ax[0].legend(fontsize=6)
    ax[1].set_xlabel("$t$")
    ax[1].set_ylabel(f"$|\\mathcal{{E}}_h(t)-\\mathcal{{E}}_h({t_off})|/\\mathcal{{E}}_h({t_off})$")
    ax[1].legend(fontsize=6)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "energy.pdf"))
    plt.close(fig)


def read_snapshot(path):
    with open(path, "rb") as f:
        nx, ny = np.frombuffer(f.read(8), dtype=np.int32)
        t = np.frombuffer(f.read(8), dtype=np.float64)[0]
        data = np.frombuffer(f.read(), dtype=np.float32)
    n = nx * ny
    return t, data[:n].reshape(ny, nx), data[n:2*n].reshape(ny, nx), data[2*n:].reshape(-1, ny, nx)


def fig_app(res, out, run="f1_agglo_k3", clip=0.35, name="snapshots"):
    """snapshots: pressure in the fluid, velocity magnitude in the solid"""
    from matplotlib.colors import TwoSlopeNorm
    files = sorted(glob.glob(os.path.join(res, "app", run, "snapshot_*.bin")),
                   key=lambda s: int(s.split("_")[-1].split(".")[0]))
    if not files:
        return
    snaps = [read_snapshot(f) for f in files]
    pm = max(np.abs(sn[2]).max() for sn in snaps)
    vm = max(np.sqrt((sn[3]**2).sum(axis=0)).max() for sn in snaps)
    ncol = 3
    nrow = (len(snaps) + ncol - 1) // ncol
    fig, axes = plt.subplots(nrow, ncol, figsize=(7.0, 2.45 * nrow), squeeze=False)
    for ax, (t, mask, pres, vel) in zip(axes.flat, snaps):
        vmag = np.sqrt((vel**2).sum(axis=0))
        ext = (0, 1, 0, 1)
        ip = ax.imshow(np.ma.masked_where(mask != 0, pres), origin="lower", extent=ext, cmap="RdBu_r",
                       norm=TwoSlopeNorm(0.0, -clip * pm, clip * pm), interpolation="bilinear")
        iv = ax.imshow(np.ma.masked_where(mask != 1, vmag), origin="lower", extent=ext, cmap="magma",
                       vmin=0, vmax=clip * vm, interpolation="bilinear")
        ax.contour(np.linspace(0, 1, mask.shape[1]), np.linspace(0, 1, mask.shape[0]), mask, levels=[0.5],
                   colors="k", linewidths=0.5)
        ax.set_title(f"$t = {t:.2f}$")
        ax.set_xticks([]); ax.set_yticks([])
        ax.grid(False)
    for ax in axes.flat[len(snaps):]:
        ax.axis("off")
    fig.subplots_adjust(left=0.02, right=0.86, top=0.95, bottom=0.03, wspace=0.05, hspace=0.15)
    cp = fig.add_axes([0.88, 0.55, 0.015, 0.38])
    cv = fig.add_axes([0.88, 0.07, 0.015, 0.38])
    fig.colorbar(ip, cax=cp).set_label("pressure (fluid)", fontsize=7)
    fig.colorbar(iv, cax=cv).set_label("velocity magnitude (solid)", fontsize=7)
    fig.savefig(os.path.join(out, f"{name}.pdf"), dpi=200)
    plt.close(fig)


def read_elements(path):
    cells, itf, elems = {}, {}, []
    for l in open(path):
        t = l.split()
        if t[0] == "cell":
            v = np.array([float(x) for x in t[2:]]).reshape(-1, 2)
            c = v.mean(axis=0)
            cells[int(t[1])] = v[np.argsort(np.arctan2(v[:, 1] - c[1], v[:, 0] - c[0]))]
        elif t[0] == "interface":
            itf[int(t[1])] = np.array([float(x) for x in t[2:]]).reshape(-1, 2)
        elif t[0] == "element":
            elems.append(dict(e=int(t[1]), side=t[2], med=t[3], ill=int(t[4]) != 0, partner=int(t[5]),
                              members=[int(x) for x in t[6:]]))
    return cells, itf, elems


def fig_mesh(res, out, box=(0.08, 0.52, 0.08, 0.52), R=1.0/3.0):
    """cut mesh with the agglomerated cells (left) and the pairing of the
    polynomial extension (right), circle of radius R centered at (0.5, 0.5);
    the ill-cut subcells are darker"""
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.6))
    n = 700
    x = np.linspace(box[0], box[1], n)
    X, Y = np.meshgrid(x, np.linspace(box[2], box[3], n))
    solid = (X - 0.5)**2 + (Y - 0.5)**2 < R**2

    def centroid(v, side_solid):
        """centroid of the part of the quadrangle v on one side (sampling)"""
        lo, hi = v.min(axis=0), v.max(axis=0)
        s = np.linspace(0, 1, 41)
        px, py = np.meshgrid(lo[0] + s * (hi[0] - lo[0]), lo[1] + s * (hi[1] - lo[1]))
        inside = ((px - 0.5)**2 + (py - 0.5)**2 < R**2) == side_solid
        return np.array([px[inside].mean(), py[inside].mean()])

    for ax, m in zip(axes, ("agglo", "ext")):
        cells, itf, elems = read_elements(os.path.join(res, "mesh", m, "elements_l1.txt"))
        shade = solid.astype(float)
        for E in elems:
            if m == "ext" and not E["ill"]:
                continue
            if m == "agglo":
                continue
            v = cells[E["members"][0]]
            lo, hi = v.min(axis=0), v.max(axis=0)
            inc = (X >= lo[0]) & (X <= hi[0]) & (Y >= lo[1]) & (Y <= hi[1]) & (solid == (E["med"] == "solid"))
            shade[inc] += 2.0
        if m == "agglo":
            # ill-cut subcells: the parts of the cut cells smaller than the threshold
            for c, v in cells.items():
                if c not in itf:
                    continue
                lo, hi = v.min(axis=0), v.max(axis=0)
                inc = (X >= lo[0]) & (X <= hi[0]) & (Y >= lo[1]) & (Y <= hi[1])
                frac_s = (inc & solid).sum() / max(inc.sum(), 1)
                for side_solid, frac in ((True, frac_s), (False, 1.0 - frac_s)):
                    if frac < 0.3:
                        shade[inc & (solid == side_solid)] += 2.0
        ax.contourf(X, Y, shade, levels=[-0.5, 0.5, 1.5, 2.5, 3.5], colors=["#dbe9f6", "#f3dfc6", "#7fb0dd", "#d99b5a"])
        for c, v in cells.items():
            vv = np.vstack([v, v[:1]])
            ax.plot(vv[:, 0], vv[:, 1], color="0.55", lw=0.4)
        for c, p in itf.items():
            o = np.argsort(np.arctan2(p[:, 1] - 0.5, p[:, 0] - 0.5))
            ax.plot(p[o, 0], p[o, 1], "k", lw=1.2)
        if m == "agglo":
            done = set()
            for E in elems:
                key = tuple(sorted(E["members"]))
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
                        ax.plot([a[0], b[0]], [a[1], b[1]], color="k", lw=1.6)
            ax.set_title("Cell agglomeration")
        else:
            for E in elems:
                if not E["ill"]:
                    continue
                is_s = E["med"] == "solid"
                S = centroid(cells[E["members"][0]], is_s)
                T = centroid(cells[elems[E["partner"]]["members"][0]], is_s)
                ax.annotate("", xy=T, xytext=S, arrowprops=dict(arrowstyle="-|>", color="k", lw=0.9,
                                                                 shrinkA=0, shrinkB=0, mutation_scale=7))
            ax.set_title("Polynomial extension: ill-cut subcells and partners")
        ax.set_xlim(box[0], box[1])
        ax.set_ylim(box[2], box[3])
        ax.set_aspect("equal")
        ax.set_xticks([]); ax.set_yticks([])
        ax.grid(False)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "mesh.pdf"))
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("results")
    ap.add_argument("figures")
    ap.add_argument("--only", default="mesh,conv2d,conv3d,cfl,energy,app")
    a = ap.parse_args()
    os.makedirs(a.figures, exist_ok=True)
    style()
    only = a.only.split(",")
    if "conv2d" in only:
        fig_conv2d(a.results, a.figures)
        fig_conv2d(a.results, a.figures, group="conv2dtri", ks=(1, 2, 3))
        fig_conv2d(a.results, a.figures, group="conv2dfe", forms=(2,))
    if "conv3d" in only:
        fig_conv3d(a.results, a.figures)
    if "cfl" in only:
        fig_cfl(a.results, a.figures)
    if "energy" in only:
        fig_energy(a.results, a.figures)
    if "mesh" in only:
        fig_mesh(a.results, a.figures)
    if "app" in only:
        fig_app(a.results, a.figures)
        fig_app(a.results, a.figures, run="f2_agglo_k3", name="snapshots_f2")


if __name__ == "__main__":
    main()
