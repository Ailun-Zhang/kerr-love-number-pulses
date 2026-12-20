# Exact check of the two ordinary octupole remainders

The program [scripts/ordinary33.py](scripts/ordinary33.py) reconstructs both ordinary remainders in the stationary appendix. Run either command from this directory. Both work offline and write the result as JSON to standard output. The second also reports intermediate labelled derivatives on standard error. The PPN derivatives there still carry the factor of two, which is removed in the JSON output.

~~~text
python -B scripts/ordinary33.py
python -B scripts/ordinary33.py --fields
~~~

The first command uses only the Python standard library. It reads the force and zero-moment trial packets in [inputs](inputs/). The second uses python-flint from [requirements.txt](requirements.txt) and checks the packets against the supplied lower-order metric data in [stationary](stationary/). Neither command requires a prior build. The optional argument `--pulse PATH` points to a different copy of this directory. Keep Python assertions enabled.

The [recorded exact output](verification/ordinary33_exact.json) includes the two extra columns from the metric calculation. No program reads that output as input. The odd coefficients in the two comparison packets are read only after the polynomial difference has been formed and all its even coefficients have vanished. A mismatch stops the program.

## Conventions

Set $M=1,\ x=r-1,\ z=1/r,\ y=\cos\theta,\ \sigma=i\chi$. Every polynomial column in the JSON is indexed by the power of $\sigma$. The assumed spin is real and subextremal. The formal polynomial identities do not require a sampling grid.

The two labels HPZ and PPN mean $HPZ$ and $P^2\bar Z$. Their labelled derivatives have multiplicities $m_b=1,2$. Both channels have azimuth $+3$. The regular curvature has a common suppressed factor $\sqrt{1-y^2}\,e^{3i\tilde\phi}$. The positive-helicity force packets use twice the article's unnormalized curvature. For a unit mass octupole their remaining angular factor is $3(1+y)^2$. The program therefore divides the force by $3m_b(1+y)^2$. The trial packets already contain the projection and both normalization factors. Applying them again would change the answer.

With $G=1-z^2\sigma^2y^2$ the normalized unprojected source has the form $r^5 P(z,y,\sigma)/G^{q+2}$. Its degree-three projection is an average against
$$
 d\nu(y)=\frac{21}{64}(1-y)(1+y)^5\,dy.
$$
For each monic angular polynomial of degree $\ell-3$, the doubled curvature multiplier before the division by three is $(-1)^{\ell-3}\ell(\ell-1)/2$ for the mass, current, mass sequence $\ell=3,4,5$.

## Reconstructing the proper part

Write $D=r\partial_r$. After removing the angular factor, the full operator acting on the normalized field is
$$
 {\cal L}=(1-2z-\sigma^2z^2)D(D-1)+6(1-z+\sigma z)D-6
 +(1-y^2)\partial_y^2+(4-8y)\partial_y .
$$
Let $P_{\rm pol}$ be the expansion of $P/G^{q+2}$ through $z^5$. The program finds $N$ satisfying the exact identity
$$
 G^{q+2}{\cal L}\left(\frac{r^5 N}{G^q}\right)
   =r^5\left(P-G^{q+2}P_{\rm pol}\right).
$$
The proper part $r^5N/G^q$ starts at $r^{-1}$ and is regular at the future horizon. The two input channels give the following supports for a numerator term $z^n y^j\sigma^k$.

| Channel | $q$ | Range of $n$ | Largest $k$ | Range of $n-k$ |
|---|---:|---:|---:|---:|
| $HPZ$ | 15 | 6–35 | 36 | −1 to 10 |
| $P^2\bar Z$ | 14 | 6–33 | 34 | −1 to 10 |

At $n=6,7$ the angular equations can be solved downwards in $j$ with pivot $(p-1)(p+6)-j(j+7)$, $p=5-n$. The term $-2zD(D+2)$ alone raises $n-k$. Descend in $n-k$, then ascend in $n$. At $n\ge8$ the pivot for the coefficient at $z^{n+1}\sigma^k y^j$ is $-2p(p+2)$. This also fixes the ordinarily free $n=11$ radial slot of the rational particular solution. The search bounds are checked by substituting the entire numerator into the cleared equation. A second implementation composes first derivatives to verify this identity, retaining every power of all three variables.

The remaining polynomial forcing has resonances in degrees 3, 4 and 5. The program uses monic eigenpolynomials of the angular operator and a descending radial recurrence in $x$ to find their separated logarithmic coefficients. The leading coefficient at $x^{\ell-2}$ of the residual source is divided by $2\ell+1$ and the angular multiplier. The polynomial particular has no coefficient at $x^{-6}$.

## Reading the ordinary moment

Let $v=[x^{-6}]\int r^5N/G^q\,d\nu$, and let $t_0=[x^{-6}(\ln x)^0]T_0$ for the normalized trial curvature whose ordinary potential moment vanishes. A term $r^{5-n}(\ln r)^l$ contributes the coefficient
$$
 \left.\partial_p^l {p\choose 11-n}\right|_{p=5-n},\qquad l=0,1.
$$
This retains the ordinary terms induced by $\ln r=\ln x+\ln(1+1/x)$. The trial must also reproduce the complete projected source under the radial equation through $r^{-6}$, including derivatives of logarithms.

Both $v$ and $t_0$ have degree twelve in $\sigma$. They agree in degrees $0,2,4,6,8,10,12$ and also in degree eleven. The difference $Q=v-t_0$ has support $1,3,5,7,9$. All its coefficients are rational. Thus $\operatorname{Re}Q(i\chi)=0$. The remaining real contribution to the response follows from the radial connection in the article.

The extended check also uses an arbitrary provisional ordinary potential moment $\xi_{\rm f}$. It computes the associated normalized trial coefficient $t_{\rm f}$ and verifies $t_0=t_{\rm f}-\xi_{\rm f}$. For example the constant coefficients are

| Channel | $\xi_{\rm f}$ | $v$ | $t_{\rm f}$ |
|---|---:|---:|---:|
| $HPZ$ | $-1024/22275$ | $-16686704/21049875$ | $-1604944/1913625$ |
| $P^2\bar Z$ | $2048/66825$ | $912512/2338875$ | $29824/70875$ |

Here $\xi_{\rm f}+v-t_{\rm f}=0$ in both rows. Neither the individual constant terms nor the full complex difference vanish.

## Scope of the check

The extended command uses the existing tensor contraction and geometric matching modules. It checks the positive-helicity source operator on 150 fourth-order test jets, the three mode multipliers and the two source packets. It reconstructs trial metrics to radial grade eleven, at which an initial weight $r^7$ reaches $r^{-4}$. For this step it turns off the inherited spin cutoff in memory, verifies the background inverses and recomputes the background derivative data. Only radial grade is truncated. It checks both trial helicities, the three logarithmic pivots and the shift to zero trial moment. No supplied file is edited.

The two paths share the prescribed lower-order fields and measurement convention. The exact rational inversion and the coefficient extraction here are independent of the existing inversion in [stationary/three/rad.py](stationary/three/rad.py). Other tests, including the negative-helicity source kernel, are available through the packets and projection stages of [run.py](run.py). This check does not reconstruct a global third-order metric, determine a horizon connection from scratch, or evolve a time-dependent apparatus.
