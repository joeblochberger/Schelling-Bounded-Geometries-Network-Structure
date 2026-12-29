"""P2 mobile-cell graph counts and normalized largest-cluster share.

Usage: python -I mask_graph_p2.py RESULTS_DIR OUT_DIR
Reads the masks in snapshots_2026-11-04/snapshots_p2.mat and the final_<mask>.csv files of
the Kmax 1000 ensemble and the sweeps under RESULTS_DIR. Writes mask_graph.csv, one row per
mask with degree counts, component sizes and the cells outside the largest component, and
lcc_normalized.csv, the largest-cluster share of each run divided by its ceiling. A cluster
lies inside one mobile component, so the ceiling of the two-color mean is the best placement
of both largest clusters in components of the mask, filled to the agent counts of
schelling_master.m. Mean degree, component count and agent count are checked against the
ensemble rows.
"""

import csv
import math
import statistics as st
import sys
from pathlib import Path

import numpy as np
import scipy.io
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

S1 = "final_metrics_k1000_s30_2026-11-03"
SW = "sweeps_k1000_s30_2026-11-03"
SNAP = Path("snapshots_2026-11-04") / "snapshots_p2.mat"
T_CRIT = 2.045  # t quantile, df 29
OFFSETS = [(di, dj) for di in (-1, 0, 1) for dj in (-1, 0, 1) if di or dj]


def rows(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def cell_graph(mask):
    free = ~mask
    idx = np.full(mask.shape, -1)
    idx[free] = np.arange(free.sum())
    src, dst = [], []
    for di, dj in OFFSETS:
        nb = np.roll(idx, (-di, -dj), (0, 1))
        ok = free & (nb >= 0)
        src.append(idx[ok])
        dst.append(nb[ok])
    n = int(free.sum())
    A = coo_matrix(
        (np.ones(sum(map(len, src))), (np.concatenate(src), np.concatenate(dst))),
        (n, n),
    )
    deg = np.bincount(A.row, minlength=n)
    _, label = connected_components(A, directed=False)
    return deg, sorted(np.bincount(label).tolist(), reverse=True)


def agent_counts(mask):
    total = mask.size
    n = math.floor(
        0.95 * total * (1 - mask.sum() / total) + 0.5
    )  # MATLAB round, schelling_master.m:85
    return n, n // 2, n - n // 2


def ceiling(sizes, red, green):
    best = 0.0
    for i, a in enumerate(sizes):
        for j, b in enumerate(sizes):
            if i == j:
                r = min(a, red)
                v = r / red + min(a - r, green) / green
            else:
                v = min(a, red) / red + min(b, green) / green
            best = max(best, v)
    return best / 2


def mean_ci(v):
    return st.mean(v), T_CRIT * st.stdev(v) / math.sqrt(len(v))


def main(res, out):
    snap = scipy.io.loadmat(res / SNAP, squeeze_me=True)
    masks = dict(zip(snap["cases"], snap["case_masks"])) | dict(
        zip(snap["sweep_names"], snap["sweep_masks"])
    )
    data = {
        m: rows(res / (S1 if m in snap["cases"] else SW) / f"final_{m}.csv")
        for m in masks
    }
    graph, norm = [], []
    for m, mask in masks.items():
        mask = np.asarray(mask) != 0
        deg, sizes = cell_graph(mask)
        n, red, green = agent_counts(mask)
        r0 = data[m][0]
        assert abs(deg.mean() - float(r0["kbar_C"])) < 1e-9, m
        assert len(sizes) == int(r0["comp_C"]), m
        assert round(float(r0["kbar_A"]) / float(r0["dens_A"])) + 1 == n, m
        cap = ceiling(sizes, red, green)
        hist = np.bincount(deg, minlength=9)
        graph.append(
            [
                m,
                int(mask.sum()),
                int((~mask).sum()),
                n,
                red,
                green,
                len(sizes),
                f"{deg.mean():.6g}",
            ]
            + [sizes[0], sum(sizes[1:]), " ".join(map(str, sizes)), f"{cap:.6g}"]
            + hist.tolist()
        )
        by_t = {}
        for r in data[m]:
            by_t.setdefault(round(float(r["T"]), 2), []).append(
                (float(r["lcc_R"]) + float(r["lcc_G"])) / 2
            )
        for t, v in sorted(by_t.items()):
            vals = [*mean_ci(v), *mean_ci([x / cap for x in v])]
            norm.append([m, t, f"{cap:.6g}", *(f"{x:.6g}" for x in vals)])
    out.mkdir(parents=True, exist_ok=True)
    head = ["mask", "immovable", "free", "agents", "red", "green", "comp_C", "kbar_C"]
    head += ["largest", "outside_largest", "sizes", "lcc_ceiling"] + [
        f"deg_{d}" for d in range(9)
    ]
    tables = {
        "mask_graph.csv": (head, graph),
        "lcc_normalized.csv": (
            ["mask", "T", "lcc_ceiling", "lcc_mean", "lcc_ci", "norm_mean", "norm_ci"],
            norm,
        ),
    }
    for name, (h, body) in tables.items():
        with open(out / name, "w", newline="", encoding="utf-8") as f:
            csv.writer(f).writerows([h, *body])
        print(out / name, len(body), "rows")


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
