# Finite-window Kerr receiver

This directory reproduces the finite-window measurements in Alan Zhang's *A Radiative Null Test for Cubic Love Numbers of Kerr Black Holes*. The inputs are two exact stationary force files and two zero-ordinary-moment trial files. The calculation solves the Kerr radial and angular equations for both frequency signs. Its finite receiver uses two latitudes and both polarizations at six settings per relative orientation. The receiver reads only samples strictly inside the pulse window.

## Run

Run the commands on this page from `window/`. Use Python 3.12 with the packages in [requirements.txt](requirements.txt). The test used Python 3.12.13 with single-threaded numerical libraries. Once installed, the calculation is local.

~~~text
python -m pip install -r requirements.txt
python -B run.py pilot
python -B run.py full
~~~

The pilot prints the recovered moments for a single $L/M=512$ run at the critical spin. The full calculation takes several minutes and uses about 25 MB of working space for time records. It writes the calculated traces under **build/traces** and the new results under **build/results**. The supplied **data** tables are comparison material. Python optimization must be disabled because numerical assertions are part of the checks.

* The command `python -B run.py records` computes 59 spin, duration and resolution combinations and the separate angular tests.
* Use `python -B run.py read` after the records stage to reconstruct the measurements and repeat the checks. Use `python -B run.py check` to repeat only the checks. Both commands require the existing records.
* The full run includes record generation, reconstruction and validation. The optional [Wolfram Language file](wolfram/verify.wl) independently computes the Gram matrix, exact quadrature moments, noise factor and a finite-cutoff example.

## First results

The channel labels $C,D$ in the tables denote the complex combinations $-2R_++R_-$ and $-2R_+-R_-$. Their real parts are the two real readings. The critical-spin values are $d_C\simeq21.02828562i$ and $d_D\simeq14.01153700-7.28438845i$. The aligned real part vanishes in the stationary limit.

| $L/M$ | Two columns | Four columns | Six columns | Cut Fourier integral |
|---:|---:|---:|---:|---:|
| 512 | 4.317 | 0.06592 | 0.003373 | 11.11 |
| 1024 | 1.037 | 0.003667 | $4.355\times10^{-5}$ | 2.908 |
| 2048 | 0.2549 | 0.0002177 | $6.144\times10^{-7}$ | 0.7480 |
| 4096 | 0.06325 | $1.331\times10^{-5}$ | $9.177\times10^{-9}$ | 0.1903 |
| 8192 | 0.01576 | $8.243\times10^{-7}$ | $1.406\times10^{-10}$ | 0.04806 |

Each entry is the absolute complex error of the aligned reading. The last column first projects onto the exact spheroidal branch using the complete generated spectrum. It then integrates that ideal branch only on the pulse window and applies the three signed-frequency weights. Cutting the Fourier integral changes the quantity that the weights extrapolate. The first three columns fit derivatives of the reference weakly on the same time interval. A valid full-spectrum signed measurement includes the tail.

* [headline.csv](data/headline.csv) gives critical-spin readouts, complex errors, the normalized and whitened condition numbers and noise factors. The columns named err2, err4 and err6 correspond to the first two, four or six test functions and unknown coefficients. All three use the fifth-order angular rule.
* [readings.csv](data/readings.csv) contains every resolution, spin and receiver. The estimates labeled **sky** use only physical-coordinate polarization samples. **sphere** uses six spherical traces. **mode** uses the ideal continuously projected branch as a diagnostic. **sky0** drops the frequency-dependent angular projection terms. **extra** adds four templates and uses generalized least squares.
* [refinements.csv](data/refinements.csv) compares resolutions and angular projections. [window_checks.json](data/window_checks.json) records the observed orders, Gram calculation, noise trial, projection coefficients and numerical tolerances.
* [angular_stress.csv](data/angular_stress.csv) gives an added spherical $43$ test. [mirror.json](data/mirror.json) records a spin-reversal consistency test, nodes, weights and screen factors.
* Each **propagation** JSON contains the controller hash, physical-input hashes, radial settings, stationary comparison values and angular reconstruction checks. Each **control** JSON contains the independently frozen exterior controls.

## What reaches the receiver

The mass is one in the scripts. We take $r_*=r-1+\log\Delta+2I$, $I'=\Delta^{-1}$, and $I(\infty)=0$. The seed uses ingoing time on the source and a common Bondi frame with $h_+-ih_\times$ on the sky. The radial baseline tapers between 2.02 and 2.20. The projected static Hertz control lies between 2.02 and 2.90. Its two moments are determined at $r_0=2.01$ from the exterior data before evaluating any integral from the horizon. The stationary comparison value in each JSON is accessed only after the receiver has computed its answer.

The test inputs have spherical $33$ angular dependence. Propagation includes the frequency-dependent change of basis, the spin-weight $-2$ radial equation and the opposite-frequency partner. The counter-rotating coefficient in the generated directional traces is fixed by equatorial reflection. The azimuthal checks add smooth, independent nuisance harmonics to test the Fourier rejection. Those injections are separate from Kerr propagation. These tests leave the actual switched lower-order fields, their other incident angular components, and the full dynamical conservation correction outside the numerical experiment. The reported errors and finite-duration constants are specific to this projected forcing and this choice of clock.

The 59 primary records use the following settings. The integer after the slash denotes the dimension of the spherical basis. The third column gives the number of horizon series terms and the quadrature order in the horizon interval. The last three columns distinguish the positive-frequency grid, the cosine-transform quadrature and the samples supplied to the receiver.

| Setting | Branches / basis | Terms / nodes | Outgoing start frequency times radius | Frequency nodes / maximum scaled frequency | Envelope nodes | Window nodes |
|---|---:|---:|---:|---:|---:|---:|
| quick | 5 / 14 | 84 / 112 | 46 | 390 / 390 | 325 | 410 |
| main | 7 / 20 | 132 / 180 | 61 | 540 / 520 | 400 | 560 |
| fine | 9 / 24 | 174 / 180 | 71 | 720 / 700 | 535 | 700 |

All receiver nodes are Gauss–Legendre nodes on $(-1,1)$. The fine run changes the angular truncation, radial recurrence, integration contour, frequency sampling and time sampling while retaining the same high-precision stationary controls. The quick run additionally coarsens those controls. For the 17 pairs of main and fine calculations with $L/M\ge512$, across both channels, the largest change is $1.28\times10^{-12}$. The two-latitude and ideal-branch readings differ by at most $2.28\times10^{-12}$ over this set. These are observed differences between calculations.

## Angular implementation

For $y=\cos\theta$ let $W(y)=(1+y)^2\sqrt{1-y^2}$ and $C_3=\sqrt{21/(128\pi)}$. At azimuth zero the starting spherical harmonic is $-C_3 W$. The stored branch and spherical traces include the common factor $-2C_3$. The leading unit-reference limit is $A F$, where $A=4/15$ and $F=f'''$. The estimator removes $A$ in the moments.

Take $\alpha_j=j\pi/6$ for $j=0,\ldots,5$. An azimuthal coefficient with label $m$ has phase $e^{-im\alpha}$. A positive-$m$ coefficient is recovered by summing the data against $e^{+im\alpha_j}/6$. Differences of distinct labels in $\{-5,-3,-1,1,3,5\}$ are nonzero even integers smaller than 12 in absolute value. Thus all six labels separate. Reflection gives $H_3(-y)=\overline{H_{-3}(y)}$. At $\psi=\pi/2$ the $\alpha=0$ phasor is $-i d_D$, so the code multiplies its extraction by $+i$.

The positive latitudes are $y=0.327994268718,0.787205492207$. The viewing angles measured from the spin axis are $70.8529191^\circ,38.0748781^\circ$. The paired nodes are the roots of $165y^4-120y^2+11$. Their weights in the order $(-y_1,y_1,-y_2,y_2)$ are $0.0518284911,0.5073441425,-0.00226862812,0.4430959946$. The weight measure is $21W^2dy/64$. The exact quadrature error first appears at degree six, where the rule minus the integral is $-56/14157$.

The [angular recurrence](scripts/window_common.py) computes normalized eigenvectors of the real angular operator in $c=a\omega$. It uses a positive first component at zero. Its Taylor coefficient at order $s$ has support only through degree $3+s$. The unit-norm series is checked through degree five. The source uses known spin and clock parameters. The noise and bias comparisons assume these quantities and the angular calibration are fixed.

For each compact real template $g(v)$, let $B_i=2H_3(y_i)/W(y_i)$ in the common normalization. The receiver uses the moments
$$
 T(g)=\sum_{s=0}^5(-i\chi M/L)^s
        \sum_i w_i p_s(y_i)\int_{-1}^1 g^{(s)}(v)\,B_i(v)\,dv.
$$
The sign follows from the forward transform $e^{+i\omega u}$ and integration by parts. The coefficients $p_s$ are the polynomials of the normalized spheroidal column after stripping the screen. The highest derivative of the pulse in the six-column receiver is 18. All derivatives are evaluated from the known compact template. The auxiliary ten-test receiver also uses derivative 19.

## Conditioning and noise

Let $g_i=F^{(i)}$, $n_i=\|g_i\|_2$. The code forms
$$
 B_i=\frac{T_p(g_i)}{A n_i},\qquad
 M_{ij}=\frac{(-1)^j T_c(g_i^{(j)})}{A n_i n_j},\qquad
 \widehat d=\frac{(M^{-1}B)_0}{n_0}.
$$
The limiting normalized Gram matrix $R_{ij}=\langle g_i,g_j\rangle/(n_i n_j)$ has condition number $16.2250$. The first six derivative norms are listed in [window_checks.json](data/window_checks.json). The row covariance $V$ follows by contracting the actual angular and temporal test kernels. If $V=LL^*$, solve using $L^{-1} M R^{-1/2}$ and $L^{-1} B$, then undo the right preconditioning. This formulation approaches a scalar multiple of a unitary matrix in the six-test slow limit.

For an exactly known reference and independent equal white noise in the complex target records, the minimum-norm limiting functional in the six derivative directions has weights $R^{-1}e_0$. Its standard deviation relative to the ordinary same-geometry, leading matched amplitude is $\sqrt{(R^{-1})_{00}}=1.3209283$. Adding a functional orthogonal to all six derivatives can only increase this variance. With additional compact templates the finite fit uses the minimum-variance linear unbiased estimator in that template space,
$$
 \widehat x=(M^*V^{-1}M)^{-1}M^*V^{-1}B.
$$
It need not have smaller deterministic finite-duration bias. The numerical comparison includes $f,f',f''$ and $f^{(9)}$ as additional tests.

The angular variance multiplier for independent unit circular white noise at each viewing angle and rotation is $4\sum_i w_i^2/(6 W(y_i)^2)=515115/4691456$. At $L/M=512$ the physical six-test prediction for the complex root mean square error in the scaled strain normalization is 0.03656585. A 4096-trial simulation from the individual physical records yielded 0.03647420. A noisy reference or covariance between rotations requires a different analysis. These noise figures do not incorporate errors in estimating mixed amplitude derivatives from original strain data.

## Provenance

The four [source packets](inputs/) and the projected Kerr solver come from Alan Zhang's calculations. The [pulse workflow](../pulse/README.md) rebuilds those packets from the supplied lower-order fields. The window calculation uses its own copies so it can run independently. The [reference comparison](run_check.json) records the full run on the reference system. See the [authorship and license notes](../pulse/ORIGINS.md).
