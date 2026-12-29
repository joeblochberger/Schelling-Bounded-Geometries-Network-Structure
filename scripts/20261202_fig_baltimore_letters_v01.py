"""Baltimore figure for P2 draft v13, Map A crop of the 1941 survey beside the BmoreCity1941 mask.

Usage: python -I 20261202_fig_baltimore_letters_v01.py SCAN_PNG MASK_MAPA_MAT GRID_MAT OUT_PDF [PREVIEW_PNG]
Copy of make_fig_baltimore_p2.py with panel letters in place of panel headings, King ruling of 2026-12-02.
"""

import sys

import h5py
import matplotlib
import numpy as np
import scipy.io

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "axes.titleweight": "bold",
        "axes.linewidth": 0.5,
        "axes.edgecolor": "#262626",
        "pdf.fonttype": 42,
    }
)
MASK = ListedColormap(["#FFFFFF", "#000000"])
WIDE = 7.16


def main(scan_png, mapa_mat, grid_mat, out_pdf, preview=None):
    x0, y0, x1, y1 = scipy.io.loadmat(mapa_mat)["ROI"].ravel().astype(int)
    scan = plt.imread(scan_png)[y0 - 1 : y1, x0 - 1 : x1][::2, ::2]
    with h5py.File(grid_mat, "r") as f:
        mask = np.array(f["BmoreCity1941"]).T.astype(bool)
    fig, axes = plt.subplots(1, 2, figsize=(WIDE, 3.4), layout="constrained")
    axes[0].imshow(scan, cmap="gray", vmin=0, vmax=1, interpolation="antialiased")
    axes[0].set_title("(a)", fontsize=11)
    axes[1].imshow(mask, cmap=MASK, vmin=0, vmax=1, interpolation="nearest")
    axes[1].set_title("(b)", fontsize=11)
    for ax in axes:
        ax.set_xticks([])
        ax.set_yticks([])
    fig.savefig(out_pdf, dpi=300)
    if preview:
        fig.savefig(preview, dpi=150)
    print(f"scan crop {scan.shape}, mask cells {mask.sum()}")


if __name__ == "__main__":
    main(*sys.argv[1:])
