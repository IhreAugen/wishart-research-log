# Full first and scalar powers with one unit wide target

> **Third-block follow-up:** [arbitrary increasing first test](increasing_first_test.md) proves a stronger functional comparison at the same row threshold, using a shared-column/cofactor boundary transfer. The power-specific proof below is retained as a logically independent quantitative route, including strictness.
29 December 2026, second block. This resolves the last scalar coefficient left in arbitrary_scalar_power.md. The coefficient reduction there and the one-wide affine scalar theorem of block 1 are the two ingredients; no new special-function inequality is assumed.

## Theorem

Consider N iid centered real Gaussian rows with strictly positive definite row covariance, ordered widths (r,k,1), N>=max(r,k,2). Let D_A,D_B be the first and second Gram determinants, and R the squared scalar column length. **For all positive real alpha,h with the second wide exponent exactly one,**
```math
E[D_A^\alpha D_B R^h]\ge E[D_A^\alpha]E[D_B R^h].
```
It is strict unless the first block has zero cross covariance with the other blocks. The remaining pair is the usual two-block determinant inequality. Hence if at least one of two wide exponents is one, choosing that block *second* and the scalar last gives a covariance-independent successive-separation order at the exact minimal nondegenerate N>=max(r,k), provided max(r,k)>=2. In particular for (k,k,1), k>=2, one prescribed wide exponent one, other wide exponent and scalar exponent arbitrary positive reals, the exact Q6.3 threshold is k. This family genuinely differs from the previously proved scalar-first obstruction at the same N. It does not assert this for two nonunit wide exponents, Q6.2, or more than these three blocks.

## 1. A two-row rotation supplies the quantitative constant for an effective one-row residual

Let (a_i,b_i,x_i), i=1,2, be two iid real centered Gaussian rows with strictly positive definite covariance, a_i,x_i normalized to variance one. Let Y be any independent nonnegative random offset (finite relevant moments). Put R_total=x_1²+x_2²+Y. Then for any alpha,h>0,
```math
\frac{E[|a_1|^{2\alpha}b_1^2 R_{\rm total}^h]}{E|a_1|^{2\alpha}}
\ge\frac1{1+\alpha}E[b_1^2R_{\rm total}^h].\qquad (6)
```
The law of the two rows is invariant under common row rotations, fixing R_total. Write a=(a_1,a_2), b=(b_1,b_2), and unit direction e on the circle. Conditional on a,b,x,Y before angular averaging, denote by b_parallel and b_perp the scalar components of b relative to a. Let c_alpha=E_theta |cos theta|^(2alpha). The elementary circular Beta integrals give
```math
\int |a\cdot e|^{2\alpha}(b\cdot e)^2\,d\theta/(2\pi)
= c_\alpha\|a\|^{2\alpha}\left[\frac{2\alpha+1}{2\alpha+2}b_{\parallel}^2+
\frac1{2\alpha+2}b_{\perp}^2\right]
\ge \frac{c_\alpha}{2(1+\alpha)}\|a\|^{2\alpha}\|b\|^2.
```
The mixed sine-cosine term vanishes by reflection. Rotation invariance also gives E|a1|^(2alpha)=c_alpha E||a||^(2alpha) and E[b1² R_total^h]=(1/2)E[||b||² R_total^h]. Apply the block 1 affine scalar theorem to the two-row standard first column a, the targets ||b||² and ||x||²+Y (first target unit power, second arbitrary h), conditioning on Y and on independent Gaussian residuals. The covariance is nonnegative for that radial first tilt. Combining yields (6). No assumption of conditional Gaussianity after selecting an angle: the rotation identity is applied to the original iid Gaussian rows before integration.

For the one-row model with an independent scalar offset Gamma((N-1)/2, scale two), split that offset as x2²+Y where x2 is an independent standard normal and Y~Gamma((N-2)/2,2) independent (Y=0 if N=2). Enlarge by the second row (a2,b2,x2), which has the same covariance and is independent of row 1. Since a2,b2 are not used in the left side of (6), this does not alter the effective one-row problem. It proves exactly the quantitative loss factor 1/(1+alpha) at the needed scalar shape.

## 2. The scalar coefficient matrix proof closes

Recall the exact covariance decomposition of the previous note. There the wide target residual/marginal pair is C,B=C+K with scalar marginal normalized to one; rho=C_{**}, tau=1-rho. The scalar Laplace moment measures are F_alpha=u^(N/2)(rho+tau u)^alpha with u=(1+2s)^(-1). X_alpha,U_alpha,V_alpha,W_alpha are their h-moments with respectively zero, Exp(mean2), Exp(mean2rho), and both independent additions. For each j from 0 to k-1, let M=N-j, d=2alpha, lambda_j=d/M, p_j=a0/a_j, where
```math
a_j=(N-j)_{\underline{k-j}}(N+d)_{\underline j},\qquad a_0=N_{\underline k}.
```
The exact Schur rank-two decomposition reduced all undesignated terms to PSD of
```math
H_j=\begin{pmatrix}
X_\alpha-p_j X_0+\rho\lambda_j X_{\alpha-1}&-\sqrt{\rho\tau}\lambda_j V_\alpha\\
-\sqrt{\rho\tau}\lambda_j V_\alpha&U_\alpha-p_j U_0+\tau\lambda_j W_\alpha
\end{pmatrix}.
\qquad (7)
```
(The remaining determinant polynomial coefficients were nonnegative, with |E_j|²<=A_j C_j.) All notation and the derivation are in Sections 1–2 of arbitrary_scalar_power.md. The apparent X_{alpha-1} is the genuine h-moment with transform u^(N/2)(rho+tau u)^(alpha-1); even for alpha<1 it is a convolution of two gamma variables with positive shapes as previously explained.

For M>=2, paragraph 6 of that note already proved PSD of (7) even at p=1 using the one-wide scalar theorem on M rows with width-one first block, two scalar targets, and independent Gamma(j/2,2) additive offset. Here is the unified realization with arbitrary real eta,w and small positive epsilon:
```math
\xi=\sqrt\rho\,\eta+\sqrt\tau\,w,\quad
C=\begin{pmatrix}\epsilon+\xi^2&\sqrt\rho\,\xi\\\sqrt\rho\,\xi&\rho\end{pmatrix},\quad
B=\begin{pmatrix}\epsilon+w^2+\eta^2&\eta\\\eta&1\end{pmatrix}.
```
The difference B-C is rank-one PSD by its scalar Schur complement, so realize both scalar targets by regression on a first standard M-row column. For 0<rho<1, C is SPD. The scalar gamma offset produces total scalar shape N/2 in the Laplace transforms (u^(M/2) times u^(j/2)). The unit target scalar mixed-det weights are a0=M,a1=M+d, which gives exactly the lambda=d/M in (7). In (1) of arbitrary_scalar_power.md, P=epsilon,A=eta²,C_w=w²,E=eta w,W=0. Hence the desired effective scalar inequality, with a multiplicative factor p on the baseline, is M times the sum of the quadratic form of (7) in (w,eta) and epsilon(X_alpha-p X0). Let epsilon decrease to zero and vary w,eta without restriction. The effective theorem gives PSD for p=1 if M>=2.

For M=1 (necessarily k=N and j=N-1), (6) supplies exactly the same effective scalar inequality with p=1/(1+alpha), because the independent offset has j=N-1 rows. Crucially the mixed-det coefficient satisfies
```math
p_{N-1}=\prod_{q=2}^{N}\frac{q}{q+2\alpha}
\le \frac2{2+2\alpha}=\frac1{1+\alpha}.
```
So the actual p_j in (7) is no larger, and decreasing p only adds PSD diagonal terms. This closes the last coefficient. Notice this does NOT assert the false effective one-row comparison with p=1: the combinatorial falling factorial ratio is essential.

For strict separation when rho<1 and h>0, the P constant of the exact Schur decomposition is det S>0, and scalar shift F_alpha/F0 is a nontrivial independent nonnegative convolution (tau>0,alpha>0), so X_alpha>X0. When rho=1, K_{**}=0 and the cross column K_{0*}=0. As in the earlier note, C(s)=S+u eta eta^T and K(s)=K0, so all coefficients of the difference of their mixed-det MGF are nonnegative in u, with strictly positive constant if K0 nonzero by its first mixed determinant term. That establishes the same strictness criterion and avoids division by tau. If K=0 independence gives equality.

## 3. A reusable angular lemma for nonunit scalar targets (not a full determinant extension)

The angular averaging bound extends to an arbitrary p>0 on the single-row scalar b1:
```math
\frac{E[|a_1|^{2\alpha}|b_1|^{2p}R_{\rm total}^h]}{E|a_1|^{2\alpha}}
\ge\frac{\Gamma(1+\alpha)\Gamma(1+p)}{\Gamma(1+\alpha+p)} E[|b_1|^{2p}R_{\rm total}^h].
```
Indeed the minimum angular integral of |cos theta|^(2alpha)|cos(theta-phi)|^(2p) is at perpendicular directions. On the circle modulo pi the functions are symmetric decreasing about their centers; layer-cake reduces their convolution to intersection lengths of centered arcs, which are nonincreasing in distance of centers up to pi/2 (this follows also by differentiating the intersection length interval by interval). The angular lower bound also follows from Ouimet and Greaves, *A proof of the strong Gaussian product inequality conjecture*, arXiv:2609.20234v1 [Corollary 3](https://arxiv.org/html/2609.20234v1#S4) on sharp spherical product moments (the general spherical bound is known). The perpendicular integral is the ordinary Beta integral E|cos|^(2alpha)|sin|^(2p). Divide by c_alpha c_p to get the displayed gamma ratio. Then apply the earlier two-row scalar theorem with p,h and arbitrary independent offset. At p=1 it reproduces exactly 1/(1+alpha). This lemma concerns one-row Gaussian scalar targets, not the determinant raised to arbitrary nonunit power of a *wide* target. The latter lacks the positive mixed determinant expansion that was essential in (7).

## Research interpretation and prior work

This proof resolves the stronger unit-wide-target theorem that the first block left open. The preliminary parameter ranges, quadratic discriminant argument, gamma mixture coefficient failures and numerical checks in arbitrary_scalar_power.md are retained as derivation history (not competing necessary conditions). The rank-two Schur identity plus the effective-row reduction and angular quantitative loss explain why the saturated coefficient is positive without solving a special-function ODE.

Compare H. Wang arXiv:2611.40994v1, Questions 6.2 and 6.3, Lemmas 3.1, 5.2–5.6, G. Zhao arXiv:2612.13579v1 Corollaries 3.1–3.2 (both checked still v1 this block). Wang's original circular subharmonic mechanism is used in the two-row base; the mixed unit determinant coefficients and quantitative one-row factor extend the specific fixed order in the singular joint Gram range. Zhao's grouped covariance interpolation uses different thresholds; no proof priority is asserted from limited searches. The 14 Dec scalar-first arbitrary-power equal-width obstruction still applies: this is a change of order, not rescue of conditional Loewner monotonicity. The 24/25 Dec previous unequal-width existence-overlap remains acknowledged.

Remaining: both wide determinant powers nonunit (including noninteger positive powers), more than two wide blocks, and full Q6.2 at saturated rows. Numerical searches of the final coefficient are no longer the relevant work now that it has an analytic proof.


## Exact and numerical replay summary

[verify_full_unit_target.py](../../reproduce/2026-12-29-minimal-rows/block2/verify_full_unit_target.py): 960 exact rational full matrix certificates / normalized moment checks including fractional first exponent with integer h, arbitrary integral first exponent with fractional h, and saturated widths 2–6; 162 independently differentiated leading determinant MGF/Taylor-series moment identities. An exact check at N=2, alpha=1/100, h=30, rho=999/1000 gives relative determinant (normalized by positive A B+C²) -0.1342200813 with the false p=1 last coefficient, but +0.9245624117 at p=1/(1+alpha); rational values retained in JSON. This is not a covariance counterexample to the proved inequality.

[verify_full_fractional_qmc.py](../../reproduce/2026-12-29-minimal-rows/block2/verify_full_fractional_qmc.py): six fixed cases with both alpha and h noninteger and SPD full covariance, four 2^17-point Sobol scrambles; independently sample raw determinant importance-weight and Bartlett chi-square shape-shift. Analytic scalar moment evaluation via hypergeometric transform identities (60 digits), numerical simulations not certified. Initial maximum relative mean errors: raw 4.606%, Bartlett 1.012%, unweighted 0.710%; high importance-weight variance retained. Repeat the largest raw error at 2^19 points, six scrambles, same case and no parameter change: relative raw error 0.1293%, Bartlett 0.00161%, unweighted 0.00106%. A removed unused draft line in the numerical script had caused an initial NameError before running any experiment; no failed numerical result was discarded.

[explore_both_nonunit.py](../../reproduce/2026-12-29-minimal-rows/block2/explore_both_nonunit.py): targeted symmetric/opposing-loading (2,2,1) residual sI2 family with both wide integer powers >1, six power pairs, 5 correlations, 6 magnitudes, 4 load ratios = 720 exact conditional polynomials in scalar h. Every fixed covariance had both wide-first differences positive/nonnegative for h>=0 (228 cases required exact Sturm root analysis rather than coefficientwise positivity). This is a finite structured falsification experiment, not a theorem for two nonunit exponents, and it does not justify extrapolating the unit-target mixed determinant calculation.
