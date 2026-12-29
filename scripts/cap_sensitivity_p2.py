"""P2 cap sensitivity table.

Usage: python -I cap_sensitivity_p2.py RESULTS_DIR
Compares Kmax 1000 over seeds 1 to 30 with Kmax 10,000 over the same seeds, their paired
difference, and Kmax 10,000 over seeds 1 to 100, for the four boundary cases at the 8 distinct
tolerances. Each mean carries the 95 percent confidence half-width from the t quantile. Writes
cap_sensitivity.csv to the Kmax 10,000 folder under RESULTS_DIR.
"""

import csv
import math
import statistics as st
import sys
from pathlib import Path

from scipy.stats import t as student_t

CASES = ["donut", "baltimore", "cells", "shapes"]
S1 = "final_metrics_k1000_s30_2026-11-03"
S2 = "final_metrics_k10000_s100_2026-11-04"
MEASURES = [
    "capped",
    "steps",
    "unhappy",
    "interface",
    "assort",
    "moran",
    "lcc",
    "clust",
    "expo",
    "unreach",
]
HEADER = ["mask", "T", "measure"] + [
    f"{p}_{e}"
    for e in ("k1000_s30", "k10000_s30", "diff_s30", "k10000_s100")
    for p in ("mean", "ci")
]


def rows(path):
    with open(path, newline="", encoding="utf-8") as f:
        return {(round(float(r["T"]), 2), int(r["seed"])): r for r in csv.DictReader(f)}


def value(r, key, kmax):
    if key == "capped":
        return float(int(r["steps"]) == kmax)
    if key in ("lcc", "clust"):
        return (float(r[f"{key}_R"]) + float(r[f"{key}_G"])) / 2
    if key == "unreach":
        agents = round(float(r["kbar_A"]) / float(r["dens_A"])) + 1  # kbar/dens = n - 1
        return float(r["expo_unreach"]) / agents
    return float(r[key])


def mean_ci(v):
    h = student_t.ppf(0.975, len(v) - 1) * st.stdev(v) / math.sqrt(len(v))
    return st.mean(v), h


def main(res):
    out = []
    for c in CASES:
        a = rows(res / S1 / f"final_{c}.csv")
        b = rows(res / S2 / f"final_{c}.csv")
        for T in sorted({k[0] for k in b}):
            for m in MEASURES:
                x = [value(a[T, s], m, 1000) for s in range(1, 31)]
                y = [value(b[T, s], m, 10000) for s in range(1, 101)]
                d = [q - p for p, q in zip(x, y)]
                cols = [*mean_ci(x), *mean_ci(y[:30]), *mean_ci(d), *mean_ci(y)]
                out.append([c, T, m, *(f"{v:.6g}" for v in cols)])
    with open(res / S2 / "cap_sensitivity.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(HEADER)
        w.writerows(out)
    print(res / S2 / "cap_sensitivity.csv", len(out), "rows")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
