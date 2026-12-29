"""Evolution panels for P2 draft v13, seed 1 lattices at T 0.70 at chosen iterations, one square PDF per panel.

Usage: python -I 20261202_fig_evolution_jhu_v01.py PORTRAIT_RUN_DIR OUT_DIR [PREVIEW_PNG]
Copy of make_fig_evolution_p2.py with agents in JHU Red and Homewood Green, King ruling of 2026-12-02.
"""

import sys
from pathlib import Path

import h5py
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap

LATTICE = ListedColormap(["#FFFFFF", "#CF4520", "#008767", "#8C8C8C"])
CASES = ["donut", "baltimore", "cells", "shapes"]
TIMES = [0, 5, 20, 80]


def frames(run_dir, case):
    with h5py.File(Path(run_dir) / case / f"{case}_T0.70_run.mat", "r") as f:
        snap = np.array(f["snap"])
    stop = snap.shape[0] - 1
    picks = TIMES + [stop]
    grids = [snap[t].reshape((50, 50), order="F") for t in picks]
    return picks, grids


def draw(ax, G):
    L = np.select([G == 1, G == -1, G == -0.5], [1, 2, 3], 0)
    ax.imshow(L, cmap=LATTICE, vmin=-0.5, vmax=3.5, interpolation="nearest")
    ax.set_axis_off()


def main(run_dir, out_dir, preview=None):
    out = Path(out_dir) / "evo"
    out.mkdir(parents=True, exist_ok=True)
    sheet = []
    for case in CASES:
        picks, grids = frames(run_dir, case)
        print(case, "iterations", picks)
        for t, G in zip(picks, grids):
            fig = plt.figure(figsize=(2.2, 2.2))
            draw(fig.add_axes((0, 0, 1, 1)), G)
            fig.savefig(out / f"evo_{case}_t{t:04d}.pdf")
            plt.close(fig)
            sheet.append((f"{case}, t = {t}", G))
    if preview:
        fig, axes = plt.subplots(4, 5, figsize=(7.16, 6.2))
        for ax, (title, G) in zip(axes.flat, sheet):
            draw(ax, G)
            ax.set_title(title, fontsize=8)
        fig.savefig(preview, dpi=120)
        plt.close(fig)


if __name__ == "__main__":
    main(*sys.argv[1:])
