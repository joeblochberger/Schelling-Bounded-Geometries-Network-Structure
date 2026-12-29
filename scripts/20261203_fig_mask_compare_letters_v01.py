"""Supplementary figure for P2 draft v14, BmoreCity1941 mask, outline traced from Map A, and cell overlay.

Usage: python -I 20261203_fig_mask_compare_letters_v01.py MASK_MAPA_MAT GRID_MAT OUT_PDF [PREVIEW_PNG]
Copy of make_fig_mask_compare_p2.py with panel letters in place of panel headings, King ruling of 2026-12-02.
"""

import sys

import h5py
import matplotlib
import numpy as np
import scipy.io

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "axes.titleweight": "bold",
        "axes.linewidth": 0.5,
        "axes.edgecolor": "#262626",
        "legend.fontsize": 10,
        "legend.frameon": True,
        "legend.edgecolor": "#262626",
        "legend.fancybox": False,
        "pdf.fonttype": 42,
    }
)
MASK = ListedColormap(["#FFFFFF", "#000000"])
MASK_ONLY, TRACED_ONLY = "#CF4520", "#0077D8"  # JHU Red, Medium Blue, master 2.15
OVERLAY = ListedColormap(["#FFFFFF", "#000000", MASK_ONLY, TRACED_ONLY])
WIDE = 7.16


def main(mapa_mat, grid_mat, out_pdf, preview=None):
    traced = scipy.io.loadmat(mapa_mat)["BmoreMapA1941"].astype(bool)
    with h5py.File(grid_mat, "r") as f:
        mask = np.array(f["BmoreCity1941"]).T.astype(bool)
    both, mask_only, traced_only = mask & traced, mask & ~traced, traced & ~mask
    overlay = both * 1 + mask_only * 2 + traced_only * 3
    fig, axes = plt.subplots(1, 3, figsize=(WIDE, 2.9), layout="constrained")
    panels = [
        (mask, MASK, 1, "(a)"),
        (traced, MASK, 1, "(b)"),
        (overlay, OVERLAY, 3, "(c)"),
    ]
    for ax, (img, cmap, vmax, title) in zip(axes, panels):
        ax.imshow(img, cmap=cmap, vmin=0, vmax=vmax, interpolation="nearest")
        ax.set_title(title, fontsize=11)
        ax.set_xticks([])
        ax.set_yticks([])
    handles = [
        Patch(color="#000000", label=f"Both ({both.sum()})"),
        Patch(color=MASK_ONLY, label=f"Mask only ({mask_only.sum()})"),
        Patch(color=TRACED_ONLY, label=f"Traced only ({traced_only.sum()})"),
    ]
    fig.legend(handles=handles, loc="outside lower center", ncol=3)
    fig.savefig(out_pdf, dpi=300)
    if preview:
        fig.savefig(preview, dpi=150)
    print(
        f"mask {mask.sum()}, traced {traced.sum()}, both {both.sum()}, mask only {mask_only.sum()}, traced only {traced_only.sum()}"
    )


if __name__ == "__main__":
    main(*sys.argv[1:])
