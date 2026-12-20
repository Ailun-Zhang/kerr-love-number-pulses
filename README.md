# A Radiative Null Test for Cubic Love Numbers of Kerr Black Holes

[Alan Zhang](https://orcid.org/0009-0000-1187-0755) · [Preprint](https://doi.org/10.5281/zenodo.25456386) · [Citation](CITATION.cff) · [Figures](figures/)

Can a gravitational-wave pulse reveal a stationary tidal response? This repository reproduces a controlled Kerr experiment. Two orientations of the applied tides select different real parts of a cubic mass octupole. At the critical spin $\chi_*=\sqrt{56/179}$, the aligned orientation loses the leading mixed $m=\pm3$ plus strain, while the rotated orientation retains a signal. The full complex moment is nonzero.

The calculation starts from supplied lower-order fields. It fixes the exterior controls before evaluating the response from the horizon. The numerical wave evolution uses a prescribed spherical source. The paper treats the full time-dependent stress analytically.

![Two orientations of the tidal pulse at and around the critical spin](figures/turn_pulse.png)

[Applied fields](figures/turn_pulse.pdf) · [Source calibration](figures/drive.pdf) · [Viewing directions](figures/latitudes.pdf) · [Quadrupole prediction](figures/cross.pdf) · [Short pulses](figures/finite_limit.pdf) · [Recovery error](figures/window.pdf) · [Transfer checks](figures/propagation.pdf)

## Start here

All commands below run from the repository root. Use Python 3.12 with assertions enabled. The calculation works offline once the [pinned packages](requirements.txt) are installed. The [exact polynomial check](pulse/ORDINARY33.md) needs only the Python standard library.

~~~sh
python -B pulse/scripts/ordinary33.py
~~~

Each channel should report an empty `even_difference` and five odd powers in `Q`. For the numerical calculations, activate a fresh Python 3.12 environment and install the dependencies.

~~~sh
python -m pip install -r requirements.txt
~~~

### Draw the seven figures from the supplied tables

~~~sh
python -B pulse/run.py preview
python -B plot_window.py
~~~

Open `pulse/build/snapshot_figures/` to view the PDFs. These commands draw the figures without solving the wave equations. For a short propagation test, run `python -B window/run.py pilot`. It computes the critical-spin record at $L/M=512$ and reports the recovered complex moments.

### Recompute the results

~~~sh
python -B pulse/run.py full
python -B window/run.py full
python -B plot_window.py --computed
~~~

Allow several minutes for each full calculation. The first command reproduces the stationary data, propagates the pulses and draws five figures. The second generates 59 finite-window records and performs the angular and noise checks. The third draws the viewing directions and the recovery error from the new records. All seven PDFs appear in `pulse/build/figures/`. Reruns replace their own products in `pulse/build/` and `window/build/`.

| Scientific question | Where to look |
|---|---|
| Does the aligned stationary moment vanish in phase? | [Exact finite terms](pulse/ORDINARY33.md) and [stationary checks](pulse/verification/README.md) |
| Can a short pulse give the wrong sign? | [Pulse propagation](pulse/README.md) and [matched readings](pulse/snapshots/pulse.csv) |
| What can be recovered before the pulse ends? | [Finite-window receiver](window/README.md) and [errors by duration](window/data/headline.csv) |
| Does the estimate depend on integrating curvature into strain? | [Curvature receiver](curvature.py) and [comparison table](curvature.csv) |

## Checks beyond the two full runs

~~~sh
python -B pulse/scripts/ordinary33.py --fields
python -B curvature.py --full
~~~

The first command reconstructs the force and trial fields from lower-order metrics. It recomputes the ordinary coefficients with exact rational arithmetic and retains every spin power at the required radial orders. See the [coefficient table](pulse/verification/ordinary33_exact.json).

The second compares curvature and strain estimates in 22 cases. Omit `--full` for one duration. The program constructs curvature records at infinity and uses templates with two fewer derivatives. It then builds the strain receiver for comparison. The columns `curvature_vs_strain_*` in `window/build/results/curvature.csv` compare estimators. The columns `curvature_*_error` compare each result with the stationary moment. The drift test adds independent complex offsets and slopes to the four recovered streams at the scale of the largest sample. Agreement of the estimators in these tests does not establish equal noise spectra.

The [Wolfram Language checks](wolfram/) are optional. The two Python workflows do not require Mathematica.

## Reference values and limits

* At $\chi_*$ the stationary readings are $C=0$ and $D\simeq14.01$. The independent quadrupole ratio has magnitude $|Q_{22}|_*\simeq6.2151$.
* At $\chi_*-0.01$ the broad-shell aligned reading changes from $-0.0100$ at $L/M=4096$ to $+0.1057$ at $L/M=262144$.
* At $\chi_*$ the six-column absolute complex error drops from $9.18\times10^{-9}$ at $L/M=4096$ to $1.41\times10^{-10}$ at $8192$.

The numerical errors depend on the specified drive, clock, projection and receiver. The calculation does not evolve the lower-order fields through switching or model a binary with independently tunable tidal multipoles. The [pulse](pulse/README.md) and [window](window/README.md) guides specify assumptions and numerical tolerances. Exact file comparisons can depend on the platform and library versions.

## Attribution and file integrity

The [provenance notes](pulse/ORIGINS.md) identify the inherited Kerr routines and the scope of their [MIT license](pulse/stationary/ing/original/LICENSE). The [SHA-256 manifest](CONTENTS.sha256) records the distributed files. On systems with GNU coreutils, run `sha256sum --check CONTENTS.sha256` from the repository root before changing any files.

## Related papers

| Study | Preprint | Code |
|---|---|---|
| Cubic Love Numbers of Kerr-Newman Black Holes | [Zenodo](https://doi.org/10.5281/zenodo.25248655) | [GitHub](https://github.com/Ailun-Zhang/kerr-newman-love-numbers) |
| Probing Cubic Love Numbers through Black Hole Absorption | [Zenodo](https://doi.org/10.5281/zenodo.25456419) | [GitHub](https://github.com/Ailun-Zhang/kerr-love-number-inspirals) |

## License

The author’s code and its documentation are available under the [MIT license](LICENSE). The article, original scientific figures and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Existing notices and terms for third-party material still apply. See [the origins of the computational routines](pulse/ORIGINS.md).
