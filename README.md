# Residential Segregation on Bounded Geometries

[![Paper](https://img.shields.io/badge/IEEE%20TNSE-Submitted-00629B.svg)](#citation)
[![MATLAB](https://img.shields.io/badge/MATLAB-Simulation%20%26%20Measures-0076A8.svg)](#software-environment)
[![NetLogo](https://img.shields.io/badge/NetLogo-Agent--Based%20Model-2E8B57.svg)](#software-environment)
[![Python](https://img.shields.io/badge/Python-Figure%20Scripts-3776AB.svg)](#software-environment)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25767916.svg)](https://doi.org/10.5281/zenodo.25767916)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

Simulation code, network-measure routines, NetLogo experiment files, Python figure scripts, and ensemble result files for:

> **Residential Segregation on Bounded Geometries, with Network Structure of Final Configurations and Block Density Trajectories**  
> Joseph Blochberger and Takeru Igusa  
> Department of Civil and Systems Engineering, Johns Hopkins University, Baltimore, MD 21218 USA

---

## Overview

This repository provides the computational pipeline used to study how immovable boundary geometries shape agent contact networks and focal-block density trajectories in the Schelling lattice model with global random relocation on a $50 \times 50$ periodic Moore torus. Each final configuration is represented as two spatial networks:

- **Agent contact graph:** edges between occupied neighboring cells, evaluated via interface density, color assortativity, transitivity, largest-cluster share, exposure distance, and the Moran index.
- **Mobile-cell adjacency graph:** the underlying free-space topology defined by each immovable-cell mask.

### Geometries Evaluated

| Mask Family | Description | Scope |
|---|---|---|
| **Primary four masks** | Open torus (`Donut`), synthetic 1941 Baltimore housing-survey outline, 16 closed rings, scattered walls | Main tolerance sweeps & focal $13 \times 13$ block trajectories |
| **Density sweep** | 10 masks varying immovable-cell density | Wall-density scaling |
| **Arrangement sweep** | 5 masks rearranging a fixed count of immovable cells + 20 replicate masks per arrangement | Topology vs. seed variance |
| **Enclosure ensemble** | Enclosed squares of sizes $m = 3 \text{ to } 12$ ($9$ to $144$ cells) | Single-color lock-in at $\tau = 0.76$ |

---

## Key Findings

1. **Abrupt transition at $\tau = 3/4$:** Run outcomes across all four primary geometries changed sharply between tolerances $\tau = 0.75$ and $\tau = 0.76$, governed by local degree bounds of the mobile-cell graph.
2. **Initial placement vs. movement:** Mask differences accounted for **0.95** of the variance in largest-cluster share at random initial placement. For the change since placement, the between-mask variance fraction was **0.39** at $\tau = 0.50$ and **0.72** at $\tau = 0.70$ (**0.375** without closed rings), compared with **0.45** and **0.32** for final interface density.
3. **Enclosure lock-in:** At $\tau = 0.76$, single-color agents filled enclosed squares of up to 36 cells within 10,000 iterations in at least 27 of 30 runs per size, whereas tested squares of 64 or more cells reached full single-color occupancy in zero runs.
4. **Central-block divergence:** At $\tau = 0.70$, one color accounted for at least 95% of agents in the central $13 \times 13$ block in 10 of 100 Baltimore runs and 49 of 100 scattered-wall runs, despite similar mean degrees and interface densities.

---

## Repository Structure

```text
.
├── matlab/          # Schelling simulation engine and graph-measure routines
├── netlogo/         # NetLogo model and BehaviorSpace experiment files
├── python/          # Figure generation scripts (PDF outputs)
├── data/            # Boundary masks and ensemble result files
├── figures/         # Generated manuscript figures
└── README.md
```

*(Update folder names above to match your exact directory layout.)*

***

## Software Environment

- **MATLAB:** Simulation runs and spatial network measure computations.
- **NetLogo:** Interactive model verification and experiment runs.
- **Python 3:** Figure generation (`numpy`, `pandas`, `matplotlib`).

***

## Reproducing the Results

<details>
<summary><strong>Click to expand step-by-step execution order</strong></summary>

1. **Clone the repository:**
   ```bash
   git clone https://github.com/<YOUR-GITHUB-USER>/<REPO-NAME>.git
   cd <REPO-NAME>
   ```
2. **Run MATLAB simulations & network measures:**
   Open MATLAB in `matlab/` and execute the main sweep script to generate final configurations and network statistics across all boundary masks and tolerance values.
3. **Run NetLogo experiments (optional):**
   Open the `.nlogo` file in `netlogo/` to inspect individual trajectories or run BehaviorSpace experiments.
4. **Generate manuscript figures:**
   ```bash
   python python/make_figures.py
   ```
   All vector PDF figures are written to `figures/`.

</details>

***

## Archival & Data Availability

The MATLAB simulation and measure code, NetLogo experiment file, Python figure scripts, and ensemble result files are archived on Zenodo:

- **DOI:** [10.5281/zenodo.25767916](https://doi.org/10.5281/zenodo.25767916)
- **GitHub:** [joeblochberger/Schelling-Bounded-Geometries-Network-Structure](https://github.com/joeblochberger/Schelling-Bounded-Geometries-Network-Structure)

***

## Citation

If you use this code or data, please cite the accompanying manuscript:

```bibtex
@article{blochberger2026bounded,
  author  = {Blochberger, Joseph and Igusa, Takeru},
  title   = {Residential Segregation on Bounded Geometries, with Network Structure of Final Configurations and Block Density Trajectories},
  journal = {IEEE Transactions on Network Science and Engineering},
  year    = {2026},
  note    = {Submitted}
}
```

***

## Contact

**Joseph Blochberger** (Corresponding Author) — `jblochb2@jhu.edu`  
Department of Civil and Systems Engineering, Johns Hopkins University
