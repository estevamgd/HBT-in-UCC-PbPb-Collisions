# HBT Analysis in UCC PbPb Collisions

[![Issues](https://img.shields.io/github/issues/estevamgd/HBT-in-UCC-PbPb-Collisions)](https://github.com/estevamgd/HBT-in-UCC-PbPb-Collisions/issues)
[![Last Commit](https://img.shields.io/github/last-commit/estevamgd/HBT-in-UCC-PbPb-Collisions)](https://github.com/estevamgd/HBT-in-UCC-PbPb-Collisions/commits/main)

## Overview

This repository provides a comprehensive toolkit for analyzing Hanbury-Brown and Twiss (HBT) correlations in ultra-central PbPb collisions using CMS Open Data and the ROOT framework. The analysis aims to extract spatial and temporal information about the particle-emitting source, contributing to the study of the Quark-Gluon Plasma (QGP).

## Features

- **Centrality Selection**: Tools for selecting and categorizing events by centrality or multiplicity.
- **Signal and Mixed Event Generation**: Scripts for generating signal and mixed-event distributions, including parallelized and optimized versions.
- **HBT Correlation Analysis**: Calculation of correlation functions with support for various fit models (Exponential, Gaussian, Lévy, etc.).
- **Fitting and Ratio Extraction**: Automated fitting routines and extraction of single and double ratios.
- **Validation and Benchmarking**: Utilities for validating results, comparing methods, and benchmarking performance (including timing comparisons).
- **Data Visualization**: Generation of publication-quality plots for correlation functions, source radii, timing comparisons, and more.
- **ROOT Macro Utilities**: Helper functions for histogram management, file handling, and batch processing.

## Getting Started

### Prerequisites

- [ROOT](https://root.cern/) (with multithreading support)
- C++17 or newer
- CMS Open Data (or compatible ROOT files)

### Build and Run

Most analysis scripts are C++ files or ROOT macros. Example for compiling and running:

```bash
g++ -std=c++17 -pthread src/makeSignal.cpp -o makeSignal `root-config --cflags --libs`
./makeSignal
```

Or, for ROOT macros:

```bash
root -l src/hbt_analysis_perpheralPbPb.C
```

### Directory Structure

The current `build/NCH_RAW.cpp`, `build/efficiency_table.cpp`, and
`build/makeSignal.cpp` share HF edges in `include/hf_bins.h`: eight 50 GeV
windows from 3200 to 3600, followed by one 3600–3800 GeV window.
From `build/`, run `./NCH_RAW` then `./efficiency_table` to regenerate raw
multiplicity tables and correction weights. `./makeSignal --threads 30`
then saves same-sign signal and mix for both qinv and qLCMS in these nine bins.
Use `--charge os` for opposite-sign pairs with the same bins, cuts, and weights.
The qLCMS ROOT files also contain `hSigBetaTSS` / `hMixBetaTSS` (or
`hSigBetaTOS` / `hMixBetaTOS`): 1000 bins over betaT=[0,1], filled for all
accepted pairs with the usual product of track weights and `Sumw2` errors.
No q cut or representative-beta prescription is applied to these histograms.
`build/makeSignalOnePassParallel.cpp` processes SS and OS together in one
input pass, using the same events, pools, cuts, and track-weight products.
For each HF bin it writes two qLCMS files: the SS file contains `hSigSS`,
`hMixSS`, `hSigBetaTSS`, and `hMixBetaTSS`; the `qlcms_OS_` file contains
`hSigOS`, `hMixOS`, `hSigBetaTOS`, and `hMixBetaTOS`. Beta histograms use
1000 bins over [0,1] and `Sumw2` errors. It also writes SS and OS qinv
files containing signal/mix histograms. All four files per bin use the shared
nine HF windows in `include/hf_bins.h` (36 ROOT files per full run). Run `./makeSignalOnePassParallel --threads 30` from `build/`.
BetaT is the transverse pair velocity in LCMS:
`hypot(Px, Py) / sqrt((E-Pz)*(E+Pz))`, where P=p1+p2.
OS qinv files have a `qinv_OS_` prefix and OS qLCMS files a `qlcms_OS_` prefix;
each invocation writes a new `build/data/signal_mix/set_N/` directory.

Build and run SS followed by OS (OS starts only if SS succeeds):

```bash
cd /home/tevo/femtoscopy/HBT/build
g++ -O2 -std=c++17 -pthread makeSignal.cpp -o makeSignal $(/opt/apps/root/bin/root-config --cflags --libs) -lGenVector
./makeSignal --threads 30 --charge ss && ./makeSignal --threads 30 --charge os
```

- `src/` — Main analysis scripts and macros
- `include/` — Header files and utility functions
- `tests/` — Test scripts and validation tools
- `data/` — Input ROOT files
- `imgs/` — Output plots and images
- `benchmarks/` — Benchmarking results

## Example Analyses

- Fixed-parameter SS/OS Coulomb comparison in ROOT/C++: [instructions and formulas](build/COULOMB_README.md), [main program](build/compareCoulomb.cpp).

- **Signal and Mixing Distributions**: `makeSignal.cpp`, `makeSignalMixOLMParallel.cpp`
- **HBT Fitting**: `fitting_sr.C`, `fitSingleRatio.cpp`
- **Timing Comparisons**: `compareTiming.cpp`, `timing_comparison_plot_TGraph.cpp`
- **Validation**: `runValidation.cpp`, `validation_func.h`

## Contributing

Contributions are welcome! Please open issues or pull requests for bug fixes, new features, or documentation improvements.
