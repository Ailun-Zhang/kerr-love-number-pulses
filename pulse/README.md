# Kerr tidal pulses

Numerical reproduction material for Alan Zhang's *A Radiative Null Test for Cubic Love Numbers of Kerr Black Holes*. See [authorship and provenance](ORIGINS.md) for the scope of the inherited software license.

Run the commands on this page from `pulse/`. The calculation starts from supplied lower-order Kerr fields. It computes the stationary curvature forcing and zero-moment trial series, freezes the two exterior controls, propagates the prescribed spherical source, compares independent measurements, and generates five figures. All paths are relative to this directory. Generated outputs go under `build/`.

## Running the calculation

Use a fresh Python 3.12 environment with the versions in [requirements.txt](requirements.txt). With the dependencies available the calculations require no network access.

~~~text
python -m pip install -r requirements.txt
python -B run.py full
~~~

Allow several minutes for a full run. The launcher requests one thread from the numerical libraries. Python assertions are part of the tests. Use a standard interpreter without optimization. Rerunning a stage replaces its own generated files. The supplied inputs, snapshots and scripts stay unchanged.

| Command | What it does | Inputs |
|---|---|---|
| `python -B run.py preview` | Draw the five figures into `build/snapshot_figures/` | Archived tables only |
| `python -B run.py full` | Rebuild the inputs, run the propagation and checks, draw the figures and verify the projections | Included fields, packets and validation data |
| `python -B run.py reproduce` | Recompute the two stationary integrals, waveform tables, cross-checks and figures | Included packets, with the symbolic packet reconstruction skipped |
| `python -B run.py packets` | Reconstruct all six physical input packets and compare the exact rational coefficients | Supplied metric data, calibration columns and operators |
| `python -B run.py pulse` | Freeze controls, measure the outgoing pulse, calculate the stencils, test conditioning, and extract a time record | Four octupole packets |
| `python -B run.py static` | Integrate the octupole and quadrupole horizon Wronskians and check closed formulas | Six packets plus post-computation comparison coefficients |
| `python -B run.py controls` | Solve the separate finite-sphere and two-emitter experiments | Prescribed geometry, profiles and filters |
| `python -B run.py check` | Run the high-precision radial check and independent readouts from the generated tables | Pulse, static and controls stages |
| `python -B run.py figures` | Draw all five figures into `build/figures/` | Pulse, static and controls stages |
| `python -B run.py projection` | Check fourth-order differential identities on arbitrary jets, both helicities and the octupole remainder table | Previously completed packets stage |

The launcher runs `experiment.py --freeze` and `experiment.py --measure` in separate processes. The first writes the controller matrix, input hashes and coefficients to `build/data/controllers.json`. The second verifies them before evaluating the radial integrals from the horizon. The analytic spin at which to test the reversal is supplied. The predicted moment never enters the exterior calibration. The separate horizon integral and comparison with the closed formulas follow the pulse stage. The independent [ordinary-coefficient replay](ORDINARY33.md) is available as a separate command.

## Results to inspect

The automated checks write `build/checks.json`. Exact comparisons of the input coefficients and the stationary remainder table appear in `build/stationary_rebuild.json` and `build/stationary_proof.json`. The numerical tables below are in `build/data/`.

| File | Contents |
|---|---|
| `measured.json`, `checked.json`, `finite22.json` | Finite-part integrals and 288-bit arithmetic checks of the complex moments. The quadrupole threshold row uses the decimal spin 0.5593292071858694. |
| `stationary.csv`, `hidden.json` | Raw and calibrated zero-frequency values, unit-reference checks, and two extra inner-source tests at fixed controls. |
| `pulse.csv`, `waveforms.csv`, `nullwave.csv` | Matched readouts, time series and the plotted residual at the reversal. |
| `branches.csv`, `stencils.csv`, `held_out.csv` | Positive- and negative-frequency samples at fixed positive azimuth, weighted extrapolations and an off-grid test. |
| `convergence.csv` | Paired resolution tests for all five durations at each of the three spins for both radial profiles. |
| `weak_form.csv`, `conditioning.csv`, `finite_gain.csv` | Integrated and directly differentiated shells, injection sensitivities, and finite-window gain variations. |
| `chart.csv`, `errors.csv`, `ratio.csv` | Auxiliary finite-sphere pulse and two-emitter tests. |
| `manifest.json`, `verification.json`, `ode_crosscheck.csv` | Grid choices, production hashes, direct angular integration, a second radial march, and noise costs. |

A successful run should give the following values within the documented numerical resolution.

* The stationary in-phase reading vanishes at $\chi_*=\sqrt{56/179}$. The orthogonal reading is $14.01153699584$, with a quadrupole threshold $|Q_{22}|=6.21513073189$.
* For the broad shell at $\chi_*-0.01$, the matched, reference-normalized reading is $-0.01002448$ at $L/M=4096$ and $+0.10572593$ at $262144$.
* At the critical spin and $L/M=65536$, the aligned residual peaks at $0.4720083$ on the sample grid. Its matched reading is $-0.0004209044$.
* At $L/M=512$, the absolute real errors are $4.2246\times10^{-2}$, $2.1062\times10^{-6}$ and $8.2864\times10^{-10}$ for one, two and three signed pairs.
* The broad-shell resolution comparison gave maximum differences $1.89\times10^{-6}$ in the scaled waveform and $5.77\times10^{-14}$ in the matched estimates. These are differences between numerical settings. They provide no interval bound for the complete dynamical waveform.

## Conventions and scope

All scripts set $G=c=M=1$. In the stationary octupole code HPZ denotes $HPZ$ and PPN denotes $P^2\bar Z$. Here the letter N means the conjugate of Z. The direction readouts are $C=\Re(-2R_++R_-)$ and $D=\Re(-2R_+-R_-)$. The rotated plus-strain coefficient measures $-D$ before the sign correction in the readout.

Each force file stores terms $[n,j,k,q]$ of the form $q\,r^{-n}y^j(i\chi)^k$ with a common denominator $(1+\chi^2 y^2/r^2)^{\mathrm{power}}$. For the octupole, multiply by $r^5$, integrate with weight $(1-y^2)(1+y)^2$, and normalize by $21/(64\times3)$ with a further $1/2!$ for PPN. Each trial entry $[n,k,b,q]$ multiplies $r^{5-n}(i\chi)^k\log^b r$ and already includes the repeated-leg correction. The quadrupole uses $r^4$ and normalized angular weight $5(1+y)^2/32$. The zero reading is imposed on the ordinary potential coefficient. The trial curvature retains the known lower-order terms.

The projected experiment uses $x=r-1$, $\Delta=x^2-1+\chi^2$, $I'=\Delta^{-1}$, $I(\infty)=0$ and $r_*=x+\ln\Delta+2I$. Both the drive $f((t+r_*)/L)$ and the receiver time $u=t-r_*$ use this same convention. The separate finite-sphere experiment has $r_*=r+\ln(\Delta/4)+2I$ and an imposed envelope in Boyer–Lindquist time. Changing the clock constant affects finite waveform samples.

The broad run tapers the known spherical $33$ forcing on $2.02<r<2.20$, fixes both control moments at $r_0=2.01$, and adds the projected static Hertz commutator on $2.02<r<2.90$. It keeps the incident spherical profile fixed while evolving the frequency-dependent radial and angular transfer. It omits the evolving lower-field corrections, the other initial spherical source degrees, and the dynamical completion of the Einstein stress. The extra weighted profile tests the static calibration against a different radial input. The quoted finite-duration biases and noise factors apply to the prescribed profiles and the stated receiver.

The fine and comparison runs use 132 and 84 horizon Frobenius coefficients, respectively. They use 180 and 112 nodes for the horizon-interval quadrature. These two discretizations have different roles. The full pulse calculation uses 384-bit arithmetic for the static source preparation and double precision for the frequency sweep. The separate finite-part moment integrals use 288-bit ball arithmetic and explicit truncation bounds. The high-precision signed-pair calculation retains the complete compact source integral and divides out the common outgoing factor.

## Additional checks

The optional Wolfram Language files under `scripts/` can be evaluated separately. The Python calculation does not invoke a Wolfram kernel. `hertz_check.wl` and `radial_check.wl` test the reconstruction, weak form, overlap exponents and radial transformations. `tensor_check.wl` computes the Kerr curvature from the metric at three exact rational points, including one on the interior side of the future horizon. It checks each Weyl projector identity with the auxiliary signature and orientation of the gauge construction. `check.wl` and `pulse_check.wl` cover the signed weights, quadrupole ratio, pulse derivatives, detector noise and selected Fourier samples. The compact-pulse integrals use $v=x/\sqrt{1+x^2}$ to remove the endpoint singularities in the displayed formula.

See the [reference checks](verification/README.md) for numerical values, validation methods and limitations.
