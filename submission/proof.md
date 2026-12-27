---
title: "What does a two-site spectrum add when every local dipole direction is available?"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-1236 · revised 27 December 2026"
---

# A bulk example with an all-polarization ambiguity

**Partial result.** We treat only the specified family and registered sampling protocol. Single-site spectra recover a subwavelength distance class. Even the two full local spectral tensors, at all positive frequencies, cannot distinguish opposite orientation biases. The projected cross spectrum detects which height class is occupied. It gives the direction only because we tie the two by definition. A horizontal reflection at fixed height preserves both local traces and this cross statistic. The local ambiguity relies on the equidistant sites: a single trace at $z=1.01$ resolves all four marks (Section 7). The proof combines a symmetry that acts as a scalar on every dipole with a finite-band estimate including multiple scattering and the rest of the specimen.

This replaces the previous mirror experiment. Its symmetry protected only Cartesian diagonal measurements. A rotated local measurement already recovers its sign; we quantify this in Section 6. The revised experiment uses a different family, unit cell and sampling law.

## A stationary medium with longitudinal registration

Use vacuum light speed and permeability one, and a lossless nondispersive relative permittivity $\varepsilon=1+\chi V$ with $\chi=1/5000$. Here $V$ indicates all the balls below. Draw a common translation uniformly on $[0,16)^2\times[0,4)$ independently of the marks. Before translation use columns $(16i,16j)$, $(i,j)\in\mathbb Z^2$. Independently in each column draw one mark with unknown law $\pi_{a,\sigma}$,
$$
         a\in\{1/96,1/22\},\qquad \sigma\in\{+1,-1\}.
$$
For each $k\in\mathbb Z$ use two balls with the following centers relative to $(16i,16j,4k)$ and radii, where $R=1/320$:
$$
\begin{array}{c|c}
   (\sigma a,0,1-\sigma) & R\\
   (-\sigma a,0,1-\sigma) & R/2 .
\end{array}
$$
There is no overlap. This is stationary under arbitrary translations by uniformity of the offset, periodicity in the third direction and independence with identical laws across columns. Disorder is transverse; we do not assume three-direction mixing, isotropy or finite correlation length.

The mark is structural: the pair displacement from smaller to larger ball is $(2\sigma a,0,0)$, and these are isolated nearest pairs. Even the larger outside diameter $2/22+3R/2$ is less than $2\pi/63$. The law specifies two peaks of the pair-distance distribution and their conditional directed biases. By design, the axial phase of each stack is tied to the sign. We use this correlation, not a claim that cross spectra detect arbitrary polar order.

Use **independent specimens**, one predetermined column in each. The translation (including the origin of the period, not the occupied height) is supplied independently of the marks, as a reference for the probes. It is not estimated from the optical readings. Translate coordinates back and put the chosen column at transverse origin. The two registered positions are $r_\pm=(0,0,\pm1)$. This is a specified sampling frame, not uniform point sampling or an experiment with freely relocatable probes.

## Why all local directions fail for the sign

Invert through $r_+$, i.e. $(X,Y,Z)\mapsto(-X,-Y,2-Z)$. This takes column $(i,j)$ to $(-i,-j)$ with opposite sign, the same distance and the correct new height modulo four. It fixes $r_+$ and takes $r_-$ to $r_-+4e_z$. For every realization the latter is equivalent to $r_-$ by exact periodicity. Orthogonal covariance of Maxwell's double curl conjugates each coincident spectral tensor by $-I$, so the tensor itself is unchanged. This holds jointly for the two **labeled** sites, including off-diagonal entries, before integration. It includes every real or complex dipole projection and the trace.

Accordingly the two local records have identical laws under $\pi_{a,\sigma}$ and $\pi_{a,-\sigma}$, even with the registration supplied. The equality persists across independent specimens and any common observation channel. In contrast the ordered pair of sites as a whole has been changed: periodicity is a symmetry under translating both arguments together, not one argument alone.

## Sampling and decision rule

Measurements are of the unperturbed medium; there is no probe scattering. For real dipoles $e,e'$ use the electric spectral measure
$$
 d\rho_{r e,r'e'}(k)=\frac{2k}{\pi}\operatorname{Im}
 \big[e^T G(r,r';k+i0)e'\big]\,dk,\qquad k>0, \tag{1}
$$
where $G$ inverts $\operatorname{curl}\operatorname{curl}-z^2\varepsilon$. This is a spectral limit, including atoms. For coincident points use the positive-frequency spectral measure constructed in Section 2. Use the trace LDOS at $r_+$ and the signed CDOS between two $y$ dipoles at $r_+,r_-$. For instance the latter follows from the difference in emitted powers of in-phase and opposite-phase pairs divided by four in single-source units.

For each component subtract its vacuum measure, integrate over $0<k\le63$ against
$$
 W(k)=m(k)^{24},\qquad m(k)=3(\sin u-u\cos u)/u^3,
 \qquad u=\ell k,\quad\ell=2/25 ,
$$
and divide by the known scale
$$
 B=\frac{\chi(9/8)(4\pi R^3/3)}{(4\pi)^2}.
$$
Write $L,C$ for the resulting trace and cross readings. Allow aggregate error $1/2000$ on each, including subtraction and integration. In unscaled units $B/2000$ is about $9.11\times10^{-17}$. This is a stringent theoretical assumption, not a claim of experimental sensitivity.

**Theorem.** For every surrounding configuration and all errors within these bounds:
$$
\begin{aligned}
 a=1/96&:\ \widehat L>5.988, &a=1/22&:\ \widehat L<5.988,\\
 \sigma=+1&:\ \widehat C>0.9, &\sigma=-1&:\ |\widehat C|<0.4 .
\end{aligned}
$$
Thus thresholds $5.988$ and $0.5$ decode distance and occupied height, and hence each mark only in this tied family. Sections 2–4 prove the margins. Section 5 gives a sharp two-hypothesis comparison.

# Why the finite frequency window suffices

We give the spectral reduction explicitly. It avoids a pointwise scattering approximation, and it works without a modal discreteness assumption.

On complex vector $L^2(\mathbb R^3)$ use the nonnegative self-adjoint operator
$$
 A=\varepsilon^{-1/2}\operatorname{curl}\operatorname{curl}\varepsilon^{-1/2}
$$
defined by the closed form $\|\operatorname{curl}(\varepsilon^{-1/2}u)\|_2^2$ with $\varepsilon^{-1/2}u\in H(\operatorname{curl})$. This is closed by bounded invertibility of the multiplier and closedness of curl. Write $E$ for the spectral measure of $\sqrt A$. The Green operator is $\varepsilon^{-1/2}(A-z^2)^{-1}\varepsilon^{-1/2}$. On sources supported in vacuum both outside multipliers drop out of matrix elements. The spectral theorem gives (1) for smeared sources. Indeed for each positive spectral value $s$ of $\sqrt A$, the imaginary part of $(s^2-(k+i0)^2)^{-1}$ on $k>0$ is $\pi\delta(k-s)/(2s)$, in the weak sense. The zero eigenspace is excluded.

Let $b_\ell$ be the probability density uniform on the ball of radius $\ell$. Let $f$ denote a source at one of the sites with one of the indicated unit vectors, radially smeared by the 12-fold convolution $b_\ell^{*12}$. Define $g$ in the same manner. Their supports lie in vacuum since $12\ell=0.96<1-R$. We claim
$$
 \int_{k>0} W(k)\, d\rho_{r e,r'e'}(k)
 =\langle f,(I-P_\varepsilon)g\rangle,\qquad P_\varepsilon=E(\{0\}). \tag{2}
$$

**Point spectra and radial averaging.** On a compact spectral interval $I\subset(0,\infty)$, every $v\in E(I)L^2$ is divergence free locally in vacuum. Indeed it is orthogonal to $\varepsilon^{1/2}\nabla\phi$ for every compactly supported smooth scalar test function $\phi$. Hence $-\Delta v=Av$ in the vacuum balls. The same holds for each $A^jv$, with $L^2$ bounds controlled by $I,j$ and $\|v\|_2$. Interior estimates for the Laplacian, iterated on slightly smaller balls, and Sobolev embedding bound point evaluation and all derivatives there. In particular a projected point evaluation has a Riesz representative on $E(I)L^2$. These representatives, projected onto smaller intervals, agree there. Their pairwise spectral matrix elements define (1) locally on $(0,\infty)$, equivalently by taking the limit of test sources shrinking to a point on compact positive spectral windows.

The spherical mean of a component around a vacuum point at radius $u$ is a bounded functional $M(u)$ on that subspace. The radial mean equation gives
$$
 M''(u)+2M'(u)/u=-M(u)A,\qquad M'(0)=0.
$$
Since $A$ is bounded on the subspace, the equation for $uM(u)$ gives $M(u)=M(0)\sin(u\sqrt A)/(u\sqrt A)$. Averaging in the ball gives the multiplier $m(\sqrt A)$ above. Applying this successively, with all intermediate balls in vacuum, gives the multiplier $m^{12}$ for each source. Thus the smeared spectral measure on $I$ is exactly $W$ times the point measure. Exhaustion of positive frequencies proves (2) by the spectral theorem, with cross terms obtained by polarization. This argument also gives the positive-frequency interpretation of (1) for a lossless infinite random medium.

**Truncation.** Relative to a single ball source on each side, 22 powers of $m$ remain. At $k>63$,
$$
 |m(k)|\le \frac{3\sqrt{1+u^2}}{u^3}\le\frac{3.06}{(63\ell)^2}=M.
$$
The tail of any one matrix element is bounded by $M^{22}\|b_\ell\|_2^2=3M^{22}/(4\pi\ell^3)$ by the spectral theorem. This is less than $0.000016 B$. After vacuum subtraction allow twice this, and for a trace allow six times the single bound.

# Controlling all orders of dielectric scattering

Let $T$ be the ordinary orthogonal projection onto curl-free fields in $L^2(\mathbb R^3)$. Its Fourier multiplier is $\xi\xi^T/|\xi|^2$ away from zero. The kernel of $A$ is the range of $\varepsilon^{1/2}T$. On $\operatorname{ran} T$ put $D=I+\chi TVT$. The orthogonal projection onto the transformed subspace is
$$
 P_\varepsilon=\varepsilon^{1/2}T D^{-1}T\varepsilon^{1/2}
$$
by the formula for projection onto an injective closed-range map (or directly by squaring and checking the range). Since the sources lie in vacuum, the difference between (2) and its vacuum value is
$$
 \langle f,(T-P_\varepsilon)g\rangle
 =\chi\langle Tf,V Tg\rangle+\mathcal R,\qquad
 |\mathcal R|\le\chi^2\|V Tf\|_2\|V Tg\|_2. \tag{3}
$$
In fact $I-D^{-1}=\chi TVT-\chi^2 TVT D^{-1} TVT$ and $0<D^{-1}\le I$. Thus the bound covers arbitrary repeated interactions in the infinite medium.

At any point $x$ of the dielectric, $Tf$ equals the value for an unsmeared point source. This follows by the mean property for harmonic functions applied to the second derivatives of $1/(4\pi |x-r|)$ outside the source balls. Specifically
$$
 Tf(x)=\frac{I-3nn^T}{4\pi |x-r|^3}e,\qquad n=\frac{x-r}{|x-r|}.
$$
The largest absolute eigenvalue of the numerator is two, and its squared Frobenius norm is six. After dividing the leading term of (3) by $B$, each period of a column contributes the volume-weighted average over its two balls of the products of these kernels without the $4\pi$ factors.

**Remote pairs.** In the selected column each probe sees one nearest pair at axial distance one. The remaining axial distances are $3,5,7,\ldots$, each once. Thus a bound on the sum over nonnearest pairs of inverse sixth powers of distance to ball points is
$$
        H=(3-R)^{-6}+(3-R)^{-5}/10
$$
by decreasing integral comparison. In other columns with $j=\max(|i_1|,|i_2|)\ge1$ the transverse distance is at least $15j$. Bound three periods ($k=-1,0,1$) by transverse distance alone. For $|k|\ge2$ axial distance is at least $4|k|-3-R\ge2|k|$. With $d=15j$, the column bound is
$$
 3d^{-6}+2\int_0^\infty(d^2+4t^2)^{-3}dt
  =3d^{-6}+3\pi d^{-5}/16\le 3d^{-6}+d^{-5}.
$$
There are $8j$ columns in the shell. Using $\sum j^{-4}\le4/3$ a bound for all other columns is
$$
 P=8(3/15^6+1/15^5)(4/3),\qquad H+P<0.00182 .
$$
These sums bound per-pair averages with weights $8/9$ and $1/9$. Set $D_0=1-2R$. For either source all normalized squared field integrals for one unit dipole are bounded by $4S$, where $S=D_0^{-3}+H+P$; for the sum over axes use $6S$. Hence after division by $B$ the remainders in (3) are at most $4\chi S$ for the cross term and $6\chi S$ for the trace.

# Separation margins

In the nearest pair to $r_+$ let $(X,Y,Z)$ be relative to its axial midpoint. Set $u=X^2+Y^2+Z^2$, $u_0=(a-R)^2$ and $u_1=(a+R)^2+2R^2$. Then $u_0\le u\le u_1$. For the squared distance use $1+u\pm2Z$.

**Local trace.** Each ball is symmetric under $Z\mapsto-Z$. By convexity, reflection averaging and monotonicity in $|Z|$ at fixed $u$, the nearest contribution is between
$$
 6/(1+u_1)^3,\qquad
 3[(1+u_0-2R)^{-3}+(1+u_0+2R)^{-3}].
$$
For $a=1/96$ the lower endpoint exceeds $5.996$; for $a=1/22$ the upper endpoint is below $5.970$. Remote contributions are nonnegative and at most $6(H+P)<0.011$. All remaining trace errors are bounded by
$$
                 6\chi S+6(0.000016)+1/2000<0.00183 .
$$
This gives the stated trace threshold.

**Cross term.** For $\sigma=+1$ the nearest pair is the same for both sites. In that pair put $d_\pm^2=1+u\mp2Z$. Multiplying the static tensors gives
$$
 \frac{1-3Y^2/d_+^2-3Y^2/d_-^2+
                  9Y^2(u-1)/(d_+^2d_-^2)}{d_+^3d_-^3}
 \ \ge\ \frac{1-6R^2/D_0-9R^2/D_0^2}{(1+u_1+2R)^3}>0.974 .
$$
For $\sigma=-1$ the two nearest pairs are distinct, at heights $2,-2$. From either pair the axial distances to the sites are one and three. Their combined absolute contribution is at most
$$
                        8/[(1-R)(3-R)]^3<0.301 .
$$
In either case all pairs left over exclude the nearest pair for each probe. Cauchy–Schwarz bounds them by $4(H+P)$. Adding $4\chi S+2(0.000016)+1/2000$ gives total allowance below $0.0087$, proving the cross inequalities.

# Statistical information gained

The joint law of *all* single-site spectra at the two registered positions is unchanged by reversing the mark law, by the inversion coupling in Section 1. The same statement holds for measurements with a common mark-independent noise channel acting on the local record. We compare to the **noiseless** local experiment, so this statement requires no statistical model for unknown bounded cross errors. Those errors cannot spoil the deterministic decoding.

For a concrete inference test, consider equiprobable hypotheses with the same arbitrary length distribution and sign independent of length, with $\Pr(\sigma=+1)=3/4$ or $1/4$. Even the entire noiseless local record at the two sites has optimal error $1/2$ for any sample size. With the cross statistic, decide by majority of the decoded signs, breaking ties at random. This tests the two hypotheses with one-specimen error $1/4$ and $n$-specimen error at most
$$
 \frac12\left(\frac{\sqrt3}{2}\right)^n.
$$
Indeed majority is the likelihood test on the decoded marks, and the minimum of the two likelihoods is bounded by their geometric mean. The mark laws factor, so this product bound is below $0.005$ already at $n=33$. In fact the majority error there is
$$
 \sum_{i=0}^{16}\binom{33}{i}\frac{3^i}{4^{33}}=
 \frac{35084231326971293}{36893488147419103232}<0.001.
$$

More generally, for $n$ independent specimens the decoded marks are independent because the underlying marks are independent and the decoding is exact for every surrounding configuration. Within one specimen the different spectral channels need not be independent. The empirical frequencies $\widehat\pi$ obey
$$
 \Pr\{\|\widehat\pi-\pi\|_\infty>\eta\}\le 8e^{-2n\eta^2}.
$$
For completeness the centered Bernoulli log moment generating function vanishes with its first derivative at zero and has second derivative at most $1/4$ (the variance of a tilted Bernoulli). Apply the exponential bound with parameter $\pm4\eta$ to the sample sum and take a union over the four categories. This quantifies both the recoverable pair statistics and what the cross measurement adds.

# Correction to the earlier comparison

The [review of the earlier version](https://github.com/OpenRSI-Foundation/physics-commons/issues/9096#issuecomment-8105452966) points out a rotated local decoder. We confirm it here. In the [old model](https://github.com/DelicateNorman/pc-1236/tree/82616d9b31b2d2e9bfa5552c2279182c69a47b4a) the two balls had equal radius $R$ at $\pm(a,\sigma a,0)$, $a=1/60$ or $1/32$, with spacing 16 in all directions. Its reflection fixes Cartesian diagonal local spectra but not all polarizations. We withdraw any broader interpretation of that example.

Use the former normalization $B_{\rm old}=\chi(2)(4\pi R^3/3)/(4\pi)^2$. At $r_+$ take half the difference of the filtered projections along $(e_x+e_y)/\sqrt2$ and $(e_x-e_y)/\sqrt2$. This is the local $xy$ entry. The static integrand is $3XY/d_+^8$ because $(I-3nn^T)^2=I+3nn^T$. Its sign is $\sigma$, and the ball mean of $\sigma XY$ is $a^2$. Thus the signed central contribution exceeds
$$
        \frac{3a^2}{[1+2(a+R)^2+R^2+2R]^4}>0.000810.
$$
For the local unit $x,y$ fields individually the normalized central squared norms are at most $(1+3(a+R)^2/D_0)/D_0^3$. With the old remote bound $T=4(26)(4/3)/14^6$ (at shell $j$ there are at most $26j^2$ cells at distance at least $14j$), the old single-tail bound $0.000009$ and aggregate error $1/2000$ on the combination, the total error is at most
$$
 T+\chi[(1+3(a+R)^2/D_0)/D_0^3+T]+2(0.000009)+1/2000<0.000742.
$$
Hence the earlier sign is locally available. The present result instead uses exact point inversion at the upper probe, scalar action on polarizations, and period four at the lower probe. Neither the earlier Cartesian restriction nor a noise-based loss of the rotated signal is used for the revised local impossibility.

# Two limits on the information gain

The [second review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9096#issuecomment-8108505149) identifies the following controls. Both are essential to the interpretation of this partial result.

**Height versus direction.** First allow the sign of the horizontal displacement and the occupied height $h=0,2\bmod 4$ to vary independently. Reflect the entire specimen in the plane $x=0$, holding the heights fixed. This permutes transverse columns and reverses the direction in the registered column. With $Q=\operatorname{diag}(-1,1,1)$ both probes are fixed and $Qe_y=e_y$. By covariance the local tensors change by orthogonal conjugation; their **traces** are unchanged, and the projected cross element $e_y^T G(r_+,r_-)e_y$ is unchanged as well. The same holds for the filtered data. This reflection need not preserve the full local tensors. It differs from the inversion in Section 1, which exchanges the heights. The cross statistic distinguishes the occupied height, and infers orientation only through the stipulated relation $h=1-\sigma$. It is not a direct test of horizontal orientation.

**Moving a probe.** In the original tied family take just the local trace at $(0,0,z)$ with $z=1.01$. The same smearing is allowed: $0.96+R<0.99$. In the notation of Section 3, the average of the inverse sixth power of the distance over a ball of radius $b$ with center distance $d>b$ equals $(d^2-b^2)^{-3}$. Indeed inversion in the unit sphere about the probe has absolute Jacobian $|x-r|^{-6}$ and maps that ball to a ball of radius $b/(d^2-b^2)$.

Put $D_k=a^2+(4k+h-z)^2$. The contribution of seven periods of the selected column to the leading normalized trace is therefore exactly
$$
 T_7=\frac69\sum_{k=-3}^{3}
       \left[\frac8{(D_k-R^2)^3}+\frac1{(D_k-R^2/4)^3}\right].
$$
For $|k|\ge4$ the axial distance is at least $D+4(|k|-4)$ with $D=16-1.01-R$. The transverse bound $P$ of Section 3 still applies since $|h-z|\le1.01$. By integral comparison the remaining leading trace lies in $[0,F]$ with
$$
 F=6[P+2(D^{-6}+D^{-5}/20)],\qquad
 e=\chi(T_7+F)+6(0.000016)+1/2000 .
$$
The three terms in $e$ cover (3), the spectral tail and measurement error. Thus the measured value is in $[T_7-e,T_7+F+e]$. Substitution and outward rounding give
$$
\begin{array}{cc|cc}
 h&a&\text{lower}&\text{upper}\\\hline
 0&1/22&5.625&5.629\\
 0&1/96&5.657&5.662\\
 2&1/22&6.339&6.344\\
 2&1/96&6.377&6.382
\end{array}
$$
One local trace now distinguishes all four marks. Thus the advantage proved at the two equidistant sites does not extend even to this small change of the sampling protocol.

# Scope and source

[Physics Commons PC-1236](https://openrsi.foundation/openrsi-physics/commons/p/PC-001236/) asks for a specified family and a quantitative test. [Vynck et al., *Light in correlated disordered media*, arXiv:2106.13892v2](https://arxiv.org/abs/2106.13892v2) discuss LDOS fluctuations in Section V D, the near-field inference question in their outlook, and the Green tensor normalization in (D1). This construction uses their electric trace convention in units $c=1$.

[Cazé, Pierrat and Carminati, arXiv:1207.3945](https://arxiv.org/abs/1207.3945) discuss CDOS as a two-point probe of spatial coherence. [Shim et al., arXiv:1805.02140v2](https://arxiv.org/abs/1805.02140v2), particularly Section II, discuss projected CDOS and its static sum-rule constant. We claim no new general sum rule. The static kernel in our proof arises from the weighted positive-frequency data alone. The specific results here are the finite-window separation estimates for the ordered-dimer law and an all-polarization local ambiguity at the two registered sites. We do not claim either ambiguity or recovery for general dimers, arbitrary axial phases, or additional sampling positions.
