"""P2 figures from completed runs.

Usage: python -I make_figures_p2.py RESULTS_DIR OUT_DIR [PREVIEW_DIR]
Reads final_metrics_k1000_s30_2026-11-03, sweeps_k1000_s30_2026-11-03,
snapshots_2026-11-04/snapshots_p2.mat, the cap_sensitivity.csv of
final_metrics_k10000_s100_2026-11-04 and portraits_export_2026-11-08/portraits_p2.csv under
RESULTS_DIR. Writes fig_masks, fig_sweep_masks, fig_converge, fig_measures, fig_density,
fig_topology and fig_portraits, and one lattice per snapshot under snap/, as PDF to OUT_DIR, and
as PNG to PREVIEW_DIR when given, with two snapshot contact sheets for preview only. A hollow
marker shows the Kmax 10,000 mean over 100 seeds where the paired Kmax shift over seeds 1 to 30
exceeds its confidence half-width, except for iterations to stop, which the cap bounds.
"""

import csv
import math
import statistics as st
import sys
from pathlib import Path

import matplotlib
import numpy as np
import scipy.io

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.collections import LineCollection
from matplotlib.colors import ListedColormap, LogNorm

SERIES = ["#002D72", "#CF4520", "#008767", "#A45C98"]  # JHU order, master 2.15
MARKERS = ["o", "s", "^", "D"]
RED, GREEN, GRAY = "#D62626", "#2B8C40", "#8C8C8C"
LATTICE = ListedColormap(["#FFFFFF", RED, GREEN, GRAY])
MASK = ListedColormap(["#FFFFFF", "#000000"])
WIDE = 7.16
TCMAP = plt.get_cmap("viridis")
TNORM = LogNorm(1, 1001)  # iteration + 1, Kmax 1000
CASES = ["donut", "baltimore", "cells", "shapes"]  # TCSS v7 series order
NAMES = {
    "donut": "Donut",
    "baltimore": "Baltimore",
    "cells": "Periodic cells",
    "shapes": "Random shapes",
}
DENS = [f"density_{v:02d}" for v in range(5, 55, 5)]
TOPO = ["random", "clustered", "lined", "fractal", "biased"]
T_SWEEP = [0.50, 0.70, 0.75, 0.76]
T_PORT = [0.30, 0.50, 0.70, 0.76]
T_CRIT = 2.045  # t quantile, df 29
S1 = "final_metrics_k1000_s30_2026-11-03"
SW = "sweeps_k1000_s30_2026-11-03"
SNAP = Path("snapshots_2026-11-04") / "snapshots_p2.mat"
CAP = Path("final_metrics_k10000_s100_2026-11-04") / "cap_sensitivity.csv"
PORT = Path("portraits_export_2026-11-08") / "portraits_p2.csv"
MEASURES = [
    ("interface", "Interface density"),
    ("assort", "Assortativity"),
    ("moran", "Moran index"),
    ("lcc", "Largest-cluster share"),
    ("clust", "Transitivity"),
    ("expo", "Exposure distance"),
]
SWEEP_MEASURES = [
    ("interface", "Interface density"),
    ("assort", "Assortativity"),
    ("unreach", "Unreachable share"),
    ("steps", "Iterations to stop"),
]

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 11,
        "axes.labelsize": 12,
        "axes.titlesize": 12,
        "axes.titleweight": "bold",
        "xtick.labelsize": 11,
        "ytick.labelsize": 11,
        "legend.fontsize": 10,
        "legend.frameon": True,
        "legend.framealpha": 1,
        "legend.edgecolor": "#262626",
        "legend.fancybox": False,
        "axes.edgecolor": "#262626",
        "axes.linewidth": 0.5,
        "axes.grid": True,
        "axes.grid.which": "both",
        "grid.color": "#262626",
        "grid.alpha": 0.15,
        "grid.linewidth": 0.5,
        "lines.linewidth": 1.5,
        "lines.markersize": 6,
        "pdf.fonttype": 42,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.02,
    }
)


def rows(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def mean_ci(v):
    return st.mean(v), T_CRIT * st.stdev(v) / math.sqrt(len(v))


def value(r, key):
    if key in ("lcc", "clust"):
        return (float(r[f"{key}_R"]) + float(r[f"{key}_G"])) / 2
    if key == "unreach":
        agents = round(float(r["kbar_A"]) / float(r["dens_A"])) + 1  # kbar/dens = n - 1
        return float(r["expo_unreach"]) / agents
    return float(r[key])


def by_t(data, key):
    out = {}
    for r in data:
        out.setdefault(round(float(r["T"]), 2), []).append(value(r, key))
    ts = sorted(out)
    return ts, [mean_ci(out[t]) for t in ts]


def at_t(data, key, t):
    return mean_ci([value(r, key) for r in data if abs(float(r["T"]) - t) < 1e-9])


def cap_hits(path):
    return {
        (r["mask"], round(float(r["T"]), 2), r["measure"]): float(r["mean_k10000_s100"])
        for r in rows(path)
        if abs(float(r["mean_diff_s30"])) > float(r["ci_diff_s30"])
    }


def portraits(path):
    out = {}
    for r in rows(path):
        if float(r["block"]) == 0:
            d = out.setdefault(
                (r["mask"], round(float(r["T"]), 2)),
                {"rho_max": float(r["rho_max"]), "rhoR": [], "rhoG": []},
            )
            d["rhoR"].append(float(r["rhoR"]))
            d["rhoG"].append(float(r["rhoG"]))
    return out


def band(ax, x, mc, i, label):
    m, h = (np.array(v) for v in zip(*mc))
    ax.fill_between(x, m - h, m + h, color=SERIES[i], alpha=0.15, lw=0)
    ax.plot(x, m, color=SERIES[i], marker=MARKERS[i], label=label)


def overlay(ax, hits, mask, key, i, t=None, x=None):
    for (m, tt, k), y in hits.items():
        if m == mask and k == key and t in (None, tt):
            ax.plot(
                tt if x is None else x,
                y,
                marker=MARKERS[i],
                ls="none",
                mfc="white",
                mec=SERIES[i],
                mew=1.2,
                ms=7,
                zorder=10,
            )


def tile(ax, img, title):
    ax.imshow(img, cmap=MASK, vmin=0, vmax=1, interpolation="nearest")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.grid(False)
    ax.set_title(title, fontsize=11)


def lattice(ax, G):
    L = np.select([G == 1, G == -1, G == -0.5], [1, 2, 3], 0)
    ax.imshow(L, cmap=LATTICE, vmin=-0.5, vmax=3.5, interpolation="nearest")
    ax.set_axis_off()


def fig_masks(snap):
    masks = dict(zip(snap["cases"], snap["case_masks"]))
    fig, axes = plt.subplots(1, 4, figsize=(WIDE, 2.0), layout="constrained")
    for ax, c in zip(axes, CASES):
        tile(ax, masks[c], f"{NAMES[c]} ({masks[c].sum()})")
    return fig


def fig_sweep_masks(snap):
    masks = dict(zip(snap["sweep_names"], snap["sweep_masks"]))
    fig, axes = plt.subplots(3, 5, figsize=(WIDE, 4.9), layout="constrained")
    for ax, name in zip(axes.flat, DENS + TOPO):
        m = masks[name]
        head = f"{int(name[-2:]) / 100:.2f}" if name in DENS else name.capitalize()
        tile(ax, m, f"{head} ({m.sum()})")
    return fig


def fig_converge(s1, hits):
    fig, axes = plt.subplots(1, 2, figsize=(WIDE, 2.9), layout="constrained")
    labels = ("Iterations to stop", "Final unhappy agents")
    for j, (ax, key) in enumerate(zip(axes, ("steps", "unhappy"))):
        for i, c in enumerate(CASES):
            band(ax, *by_t(s1[c], key), i, NAMES[c])
            if key == "unhappy":
                overlay(ax, hits, c, key, i)
        ax.set_xlabel("Tolerance, T")
        ax.set_ylabel(labels[j])
        ax.set_title(f"({'ab'[j]})")
    axes[0].legend(loc="upper left")
    return fig


def top_legend(fig, ax, ncol):
    fig.legend(*ax.get_legend_handles_labels(), loc="outside upper center", ncol=ncol)
    fig.get_layout_engine().set(h_pad=0.1)  # inches, clears panel titles


def fig_measures(s1, hits):
    fig, axes = plt.subplots(2, 3, figsize=(WIDE, 5.0), layout="constrained")
    for j, (ax, (key, ylab)) in enumerate(zip(axes.flat, MEASURES)):
        for i, c in enumerate(CASES):
            k = float(s1[c][0]["kbar_C"])
            band(ax, *by_t(s1[c], key), i, rf"{NAMES[c]}, $\bar{{k}}$ = {k:.2f}")
            overlay(ax, hits, c, key, i)
        ax.set_ylabel(ylab)
        ax.set_title(f"({'abcdef'[j]})")
        if j >= 3:
            ax.set_xlabel("Tolerance, T")
    top_legend(fig, axes[0, 0], 2)
    return fig


def sweep_panels(xs, data, xlabel, hits, base, tick_labels=None):
    fig, axes = plt.subplots(2, 2, figsize=(WIDE, 5.0), layout="constrained")
    for j, (ax, (key, ylab)) in enumerate(zip(axes.flat, SWEEP_MEASURES)):
        for i, t in enumerate(T_SWEEP):
            mc = [at_t(d, key, t) for d in data]
            off = 0.0
            if tick_labels is None:
                band(ax, xs, mc, i, f"T = {t:.2f}")
            else:
                off = (i - 1.5) * 0.15
                m, h = zip(*mc)
                ax.errorbar(
                    xs + off,
                    m,
                    yerr=h,
                    color=SERIES[i],
                    marker=MARKERS[i],
                    ls="none",
                    capsize=2,
                    label=f"T = {t:.2f}",
                )
            if key != "steps":
                overlay(ax, hits, base, key, i, t, xs[0] + off)
        ax.set_ylabel(ylab)
        ax.set_title(f"({'abcd'[j]})")
        if tick_labels is not None:
            ax.set_xticks(xs, tick_labels, rotation=30, ha="right")
        elif j >= 2:
            ax.set_xlabel(xlabel)
    top_legend(fig, axes[0, 0], 4)
    return fig


def fig_density(s1, sw, info, hits):
    xs = [0.0] + [float(info[n]["frac"]) for n in DENS]
    data = [s1["donut"]] + [sw[n] for n in DENS]
    return sweep_panels(xs, data, "Immovable fraction, f", hits, "donut")


def fig_topology(s1, sw, hits):
    labels = [NAMES["cells"]] + [n.capitalize() for n in TOPO]
    data = [s1["cells"]] + [sw[n] for n in TOPO]
    return sweep_panels(np.arange(len(data)), data, None, hits, "cells", labels)


def rates(x, y, a):  # bnm_rates.m, x, y > 0
    return np.maximum(0, 1 - y / (a * x)) - x, np.maximum(0, 1 - x / (a * y)) - y


def portrait(ax, run, t):
    k = (1 - t) / t
    a = 2 * k  # default spread, bnm_portrait.m:55-56
    rm = run["rho_max"]
    ax.fill(
        [rm, 1, 1, 0, 0],
        [0, 0, 1, 1, rm],
        color=GRAY,
        alpha=0.25,
        lw=0,
        label="Inaccessible region",
    )
    ax.plot(
        [rm, 0], [0, rm], "--", color="#262626", lw=1.0, label="Maximum mobile boundary"
    )
    gx, gy = np.meshgrid(np.linspace(0.04, 0.96, 13), np.linspace(0.04, 0.96, 13))
    keep = gx + gy < rm
    gx, gy = gx[keep], gy[keep]
    u, v = rates(gx, gy, a)
    L = np.hypot(u, v)
    L[L == 0] = 1
    ax.quiver(
        gx,
        gy,
        0.045 * u / L,
        0.045 * v / L,
        angles="xy",
        scale_units="xy",
        scale=1,
        color="#999999",
        width=0.004,
        zorder=1,
    )
    r = np.linspace(0, 1, 401)
    ax.plot(r, a * r * (1 - r), color=RED, label="Red nullcline")
    ax.plot(a * r * (1 - r), r, color=GREEN, label="Green nullcline")
    e = min(1, 1 / k)
    ax.plot([0, e], [0, k * e], ":", color=RED, lw=1.0, label="Red unhappy threshold")
    ax.plot(
        [0, k * e], [0, e], "-.", color=GREEN, lw=1.0, label="Green unhappy threshold"
    )
    x, y = np.asarray(run["rhoR"]), np.asarray(run["rhoG"])
    tt = np.arange(1, len(x) + 1)
    pts = np.column_stack([x, y])
    ax.add_collection(
        LineCollection(
            np.stack([pts[:-1], pts[1:]], axis=1),
            cmap=TCMAP,
            norm=TNORM,
            array=tt[1:],
            lw=1.2,
            zorder=3,
        )
    )
    ax.scatter(x, y, c=tt, cmap=TCMAP, norm=TNORM, s=5, lw=0, zorder=4)
    ax.plot([], [], color=TCMAP(0.5), lw=1.2, label="Focal block trajectory")
    ax.plot(x[0], y[0], "o", mfc="white", mec="#262626", zorder=5, label="Start")
    ax.plot(x[-1], y[-1], "s", mfc="white", mec="#262626", zorder=5, label="Stop")
    ax.set(xlim=(0, 1), ylim=(0, 1), aspect="equal")
    ax.set_xticks([0, 0.5, 1], ["0", "0.5", "1"])
    ax.set_yticks([0, 0.5, 1], ["0", "0.5", "1"])


def fig_portraits(port):
    fig, axes = plt.subplots(
        4, 4, figsize=(WIDE, 8.0), sharex=True, sharey=True, layout="constrained"
    )
    for r, t in enumerate(T_PORT):
        for j, c in enumerate(CASES):
            portrait(axes[r, j], port[c, t], t)
            axes[r, j].set_title(f"({'abcdefghijklmnop'[4 * r + j]})")
        axes[r, 0].set_ylabel(f"T = {t:.2f}\n" + r"$\rho_G$")
    for j, c in enumerate(CASES):
        axes[-1, j].set_xlabel(r"$\rho_R$" + f"\n{NAMES[c]}")
    top_legend(fig, axes[0, 0], 3)
    cb = fig.colorbar(
        ScalarMappable(norm=TNORM, cmap=TCMAP),
        ax=axes,
        location="bottom",
        shrink=0.6,
        aspect=40,
    )
    cb.set_label("Iteration + 1")
    return fig


def fig_lattice(G):
    fig = plt.figure(figsize=(2.2, 2.2))
    lattice(fig.add_axes((0, 0, 1, 1)), G)
    return fig


def sheet(grids, titles, shape):
    fig, axes = plt.subplots(*shape, figsize=(WIDE, WIDE * shape[0] / shape[1] + 0.6))
    for ax, G, title in zip(axes.flat, grids, titles):
        lattice(ax, G)
        ax.set_title(title, fontsize=10)
    return fig


def main(res, out, preview=None):
    s1 = {c: rows(res / S1 / f"final_{c}.csv") for c in CASES}
    sw = {n: rows(res / SW / f"final_{n}.csv") for n in DENS + TOPO}
    info = {r["mask"]: r for r in rows(res / SW / "masks.csv")}
    snap = scipy.io.loadmat(res / SNAP, squeeze_me=True)
    for key in ("snap", "sweep_snap"):
        snap[key] = np.vectorize(lambda G: G.astype(float), otypes=[object])(snap[key])
    hits = cap_hits(res / CAP)
    port = portraits(res / PORT)
    makers = {
        "fig_masks": lambda: fig_masks(snap),
        "fig_sweep_masks": lambda: fig_sweep_masks(snap),
        "fig_converge": lambda: fig_converge(s1, hits),
        "fig_measures": lambda: fig_measures(s1, hits),
        "fig_density": lambda: fig_density(s1, sw, info, hits),
        "fig_topology": lambda: fig_topology(s1, sw, hits),
        "fig_portraits": lambda: fig_portraits(port),
    }
    for c, grids in zip(snap["cases"], snap["snap"]):
        for t, G in zip(snap["T_snap"], grids):
            makers[f"snap/snap_{c}_T{round(100 * t):03d}"] = lambda G=G: fig_lattice(G)
    for name, G in zip(snap["sweep_names"], snap["sweep_snap"]):
        makers[f"snap/snap_{name}_T075"] = lambda G=G: fig_lattice(G)
    (out / "snap").mkdir(parents=True, exist_ok=True)
    if preview:
        (preview / "snap").mkdir(parents=True, exist_ok=True)
        order = [list(snap["cases"]).index(c) for c in CASES]
        makers["preview_snap"] = lambda: sheet(
            [G for i in order for G in snap["snap"][i]],
            [f"{NAMES[c]}, T = {t:.2f}" for c in CASES for t in snap["T_snap"]],
            (4, 4),
        )
        makers["preview_sweep_snap"] = lambda: sheet(
            snap["sweep_snap"], [f"{n}, T = 0.75" for n in snap["sweep_names"]], (3, 5)
        )
    for name, make in makers.items():
        fig = make()
        if not name.startswith("preview"):
            fig.savefig(out / f"{name}.pdf")
            print(out / f"{name}.pdf")
        if preview:
            fig.savefig(preview / f"{name}.png", dpi=150)
        plt.close(fig)


if __name__ == "__main__":
    main(*(Path(a) for a in sys.argv[1:]))
