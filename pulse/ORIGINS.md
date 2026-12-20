# Authorship, provenance and license scope

Alan Zhang is the author of *A Radiative Null Test for Cubic Love Numbers of Kerr Black Holes*. He supplied the lower-order fields, calibration data and numerical calculations. The paper's acknowledgments describe computational assistance.

## Inherited software

The tensor routines in [stationary/ing/original](stationary/ing/original/) come from Alan Zhang's [earlier Kerr–Newman work](https://doi.org/10.5281/zenodo.25248655). The directory retains the original [MIT license](stationary/ing/original/LICENSE), copyright 2026 Alan Zhang. Its license applies to those inherited routines. This repository makes no additional license grant for other files.

The headers of `kerr_metric.py` and `shoom.py` describe the supplied routines without referring to external driver files. The computational expressions in those modules are unchanged.

## What the calculation uses

* The stationary calculation uses supplied lower-order Kerr metric data, exterior growth columns and differential operators. In the cubic octupole calculation, `N` represents the conjugate of `Z`. In separate lower-order examples it can represent the conjugate of `P`.
* The two comparison files in [inputs](inputs/) contain only the previously calculated odd coefficients. The [exact matching program](ORDINARY33.md) forms the ordinary remainder and checks cancellation of every even coefficient before reading those files.
* The propagation calculation uses the projected curvature source and a fixed radial profile. The receiver tests include an independent finite-sphere problem and two compact emitters. See the [pulse guide](README.md) for conventions and physical limitations.
* [convergence.csv](snapshots/convergence.csv) contains the original three-duration resolution comparison. [convergence_all.csv](snapshots/convergence_all.csv) adds $L/M=16384$ and $262144$ for each spin and profile. The full calculation produces the expanded table under the name `build/data/convergence.csv`.

## How to check the files

[origins.json](origins.json) records the original filenames and SHA-256 hashes of selected source files, input packets and reference tables. The `edited` flag distinguishes distributed copies whose bytes differ from that original record. [stationary/origins.json](stationary/origins.json) lists the exact bytes used to construct the stationary working tree. The [directory checksum file](SHA256SUMS.txt) covers all distributed files in this directory except the checksum file itself.

The launchers create their own output under `build/`. Run them as described in the [main guide](../README.md). Internal stationary modules contain additional research routines whose optional inputs are outside the scope of the supported runs.
