---
title: "Which dimer statistics can two optical probes recover in a random dielectric?"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-1236"
---

# A bulk example with a strict gain from cross measurements

We solve the inference problem for a specified family of stationary disordered three-dimensional dielectrics. A single local-density statistic distinguishes two subwavelength pair distances. The entire set of axis-resolved local decay spectra at both sites fails to identify the sign of the orientational bias. Adding one signed cross-density statistic recovers the full joint law of pair distance and orientation. The separation inequalities include finite bandwidth, multiple scattering and the rest of the infinite specimen.

The model is idealized. It uses a weak, positive, nondispersive dielectric contrast, a known sampling frame in the material, and accurately calibrated broadband measurements. The absolute precision required in this example is high. We make no claim that the stated noise level is experimentally available.

## Medium and parameters

Use units with vacuum light speed one. The permeability is one. Let $V$ be the indicator of the union of balls specified below and put
$$
 \varepsilon(x)=1+\chi V(x),\qquad \chi=1/5000.
$$
The cell centers are a simple cubic lattice of spacing 16 with one common uniformly random translation modulo the lattice. Independently in each cell choose a pair $(a,\sigma)$ from a common unknown law $\pi_{a,\sigma}$ on
$$
 a\in\{1/60,1/32\},\qquad \sigma\in\{-1,1\}.
$$
Relative to its center, the cell contains two balls of radius $R=1/320$, centered at $\pm(a,\sigma a,0)$. This gives a stationary medium in all of $\mathbb R^3$. We sample relative to a known cell center and take it as the origin. Registration with the cell lattice is part of the sampling protocol. For a sample of size $n$ use $n$ predetermined distinct cell centers in the same lattice layer $y=0$ in these translated coordinates, with the two probes translated rigidly to each cell. Thus one reflection fixes all sampled positions individually. Measurements use the unperturbed medium, with no probe-induced scattering. Independent specimens with one registered cell each work as well.

The target descriptors are the probabilities of the two within-cell distances $2\sqrt2\,a$ and the conditional orientation biases. More explicitly, for the unordered pair displacement $d$,
$$
 \frac{2d_x d_y}{d_x^2+d_y^2}=\sigma.
$$
Thus $\pi$ consists of weights of subwavelength peaks of the oriented pair distribution. Intercell pairs are much farther apart. Even the longest dimer's outside diameter $2\sqrt2/32+2R$ is less than $2\pi/63$, the shortest vacuum wavelength in our data.

## Sampling and decision rule

The source positions are $r_\pm=(0,0,\pm1)$. For real dipoles $e,e'$ use the electric spectral measure
$$
 d\rho_{r e,r'e'}(k)=\frac{2k}{\pi}\operatorname{Im}
 \big[e^T G(r,r';k+i0)e'\big]\,dk,\qquad k>0, \tag{1}
$$
where $G$ inverts $\operatorname{curl}\operatorname{curl}-z^2\varepsilon$. The expression denotes the spectral limit on positive frequencies, including any atoms. At equal sites the definition uses only the positive-frequency spectral measure constructed in Section 2. The LDOS is the sum over three Cartesian directions at one site. Use a signed CDOS between the $x$ dipole at $r_+$ and the $y$ dipole at $r_-$. For example, use the difference in emitted power of in-phase and opposite-phase pairs divided by four, with the same single-dipole normalization. Absolute cross intensity alone would lose the sign.

For each component subtract the corresponding vacuum measure, then integrate over $0<k\le 63$ against
$$
 W(k)=m(k)^{24},\qquad m(k)=\frac{3(\sin u-u\cos u)}{u^3},
 \qquad u=\ell k,\qquad \ell=2/25.
$$
Divide each integral by the known scale
$$
 B=\frac{2\chi (4\pi R^3/3)}{(4\pi)^2}.
$$
Write $L$ for the average of the two resulting LDOS traces and $C$ for the normalized signed CDOS. Assume aggregate measurement errors on each of $L,C$ bounded by $1/2000$ in these units, including spectral integration and subtraction errors. No independent-error assumption is needed for the decoding guarantee. In physical unscaled units this tolerance is $B/2000$, about $1.62\times10^{-16}$ in our chosen length units. Precision relative to the large vacuum background is a limitation of this construction.

**Theorem.** Every configuration satisfies the following inequalities for the noisy observations $\widehat L,\widehat C$.

| Cell parameter | Local observation | Cross observation |
|:---|:---|:---|
| $a=1/60$ | $\widehat L>5.98$ | $0<-\sigma\widehat C<0.0085$ |
| $a=1/32$ | $\widehat L<5.98$ | $-\sigma\widehat C>0.0085$ |

Consequently a single cell yields its distance class from the local channel, and its orientation from $-\operatorname{sign}(\widehat C)$. Even the cross channel alone suffices under this noise assumption. All local Cartesian diagonal spectra at the two sites, jointly and without noise, have the same law under $\pi_{a,\sigma}$ and $\pi_{a,-\sigma}$. The latter statement persists under any common observation-noise channel.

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
The tail of any one matrix element is bounded by $M^{22}\|b_\ell\|_2^2=3M^{22}/(4\pi\ell^3)$ by the spectral theorem. This is less than $0.000009 B$. After vacuum subtraction allow twice this, and for an averaged trace allow six times the single bound.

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
The largest absolute eigenvalue of the numerator is two, and its squared Frobenius norm is six. After dividing the leading term of (3) by $B$, a cell contributes the uniform average over its two balls of the products of these kernels without the $4\pi$ factors.

**Other cells.** For lattice index with maximum coordinate magnitude $j\ge1$, the distance of either probe to any point in the cell's two balls is at least $14j$. There are $24j^2+2$ such cells. Thus the total absolute bound on the leading cross contribution from other cells, also valid for the squared norm integral of a single dipole in the same normalization, is
$$
 T_4=\frac{4\cdot26}{14^6}\left(1+\frac13\right)<0.000019.
$$
Here $\sum_{j\ge1}j^{-4}\le1+\int_1^\infty x^{-4}dx$. For the trace use $T_6=3T_4/2$. With central squared distances at least $D_0=1-2R$, equation (3) bounds the normalized remainders by $\chi(4/D_0^3+T_4)$ and $\chi(6/D_0^3+T_6)$, respectively.

# Separation margins

Work in a central ball at $x=(X,Y,Z)$. Set $u=|x|^2$, $d_\pm=|x-r_\pm|$, so $d_\pm^2=1+u\mp2Z$. Put
$$
 u_0=2(a-R)^2,\qquad u_1=2(a+R)^2+R^2.
$$
Then $u_0\le u\le u_1$ and $\operatorname{sign}(XY)=\sigma$ throughout either ball.

**Cross kernel.** Multiplying the two static matrices gives the cross component
$$
 \frac{3XY(u-5)}{d_+^5d_-^5}.
$$
Indeed the numerator after taking out $XY$ is $-3(d_+^2+d_-^2)+9(u-1)$. Its sign after restoring $XY$ is $-\sigma$. The absolute central contribution lies between
$$
 c_-=\frac{3(a-R)^2(5-u_1)}{(1+u_1+2R)^5},
 \qquad c_+=\frac{15(a+R)^2}{D_0^5}.
$$

**Local kernel.** For the averaged trace the central integrand is $3(d_+^{-6}+d_-^{-6})$. Convexity and monotonicity in $|Z|$ at fixed $u$ give the bounds
$$
 l_-=\frac6{(1+u_1)^3},\qquad
 l_+=3\left[(1+u_0-2R)^{-3}+(1+u_0+2R)^{-3}\right].
$$

The following are conservative outer intervals, before the correction terms.

| $a$ | $[c_-,c_+]$ enclosed in | $[l_-,l_+]$ enclosed in |
|:---|:---|:---|
| $1/60$ | $[0.00265,0.00607]$ | $[5.9857,5.9949]$ |
| $1/32$ | $[0.01136,0.01830]$ | $[5.9574,5.9731]$ |

For the cross observation enlarge each end by
$$
 T_4+\chi(4/D_0^3+T_4)+2(0.000009)+1/2000 <0.00136.
$$
For the local observation use
$$
 T_6+\chi(6/D_0^3+T_6)+6(0.000009)+1/2000 <0.00182.
$$
The resulting intervals give the theorem. The attached rational check verifies the inequalities with outward rounding.

# Statistical information gained

Reflection in the plane $y=0$ takes every mark $(a,\sigma)$ to $(a,-\sigma)$ up to relabeling the other cells. All probes in the specified sampling layer stay fixed. Maxwell's double curl is covariant under orthogonal transformations, and each Cartesian dipole transforms into itself up to sign. Thus every local Cartesian diagonal spectrum is invariant, realization by realization under the coupling. The signed cross term changes sign. This proves local indistinguishability of a law and its reflection. We do not claim that all possible local polarization or position choices are insensitive, or that the local data have no information about the magnitude of orientational order.

For a concrete inference test, consider equiprobable hypotheses with the same arbitrary length distribution and independent sign probabilities $\Pr(\sigma=+1)=3/4$ or $1/4$. Even the entire noiseless local record has optimal error $1/2$ for any sample size. With the cross statistic, decide by majority sign, breaking ties at random. This tests the two hypotheses with one-cell error $1/4$ and $n$-cell error at most
$$
 \frac12\left(\frac{\sqrt3}{2}\right)^n.
$$
Indeed majority is the likelihood test on the decoded marks, and the minimum of the two likelihoods is bounded by their geometric mean. The mark laws factor, so this product bound is below $0.005$ already at $n=33$. In fact the majority error there is
$$
 \sum_{i=0}^{16}\binom{33}{i}\frac{3^i}{4^{33}}=
 \frac{35084231326971293}{36893488147419103232}<0.001.
$$

More generally, for $n$ distinct registered cells the decoded marks are independent because the underlying marks are independent and the decoding is exact for every surrounding configuration. The raw spectra need not be independent. The empirical frequencies $\widehat\pi$ obey
$$
 \Pr\{\|\widehat\pi-\pi\|_\infty>\eta\}\le 8e^{-2n\eta^2}.
$$
For completeness the centered Bernoulli log moment generating function vanishes with its first derivative at zero and has second derivative at most $1/4$ (the variance of a tilted Bernoulli). Apply the exponential bound with parameter $\pm4\eta$ to the sample sum and take a union over the four categories. This quantifies both the recoverable pair statistics and what the cross measurement adds.

# Scope and source

[Physics Commons PC-1236](https://openrsi.foundation/openrsi-physics/commons/p/PC-001236/) asks for a specified family and a quantitative test. [Vynck et al., *Light in correlated disordered media*, arXiv:2106.13892v2](https://arxiv.org/abs/2106.13892v2) discuss LDOS fluctuations in Section V D, the near-field inference question in their outlook, and the Green tensor normalization in (D1). This construction uses their electric trace convention in units $c=1$.

[Cazé, Pierrat and Carminati, arXiv:1207.3945](https://arxiv.org/abs/1207.3945) discuss CDOS as a two-point probe of spatial coherence. [Shim et al., arXiv:1805.02140v2](https://arxiv.org/abs/1805.02140v2), particularly Section II, discuss projected CDOS and its static sum-rule constant. We claim no new general sum rule. The static kernel in our proof arises from the weighted positive-frequency data alone. The specific results here are the finite-window separation estimates for the dimer law and the local-data ambiguity in this sampling geometry.
