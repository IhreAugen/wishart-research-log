# A restricted strongly correlated Q6.2 derivative certificate
29 December 2026, block 2. This is a boundary derivative result, not the remaining saturated full noncentral mean-Gram problem.

Let the two scalar targets have two real Gaussian residual rows, unit marginal variances, residual correlation |rho|<1, and target powers p>0, 0<q<1. If the mean of the p-powered scalar target is zero and the q-powered target has any deterministic mean, then the derivative criterion matrix for all mean-Gram rank-one directions is positive definite at this boundary point. This includes arbitrarily strong residual correlation and does not require p rho²<=1. By continuity it also certifies an open neighborhood (at fixed p,q,rho and fixed noncentrality), but no covariance-uniform radius or full noncentral theorem is asserted.

## 1. Four-row tilted means and spherical kernel

Use the exact two-row derivative identity derived on 27 December: after adjoining two central residual rows, write X and Y in R4, X central and Y=rho X+sqrt(v)E+nu, v=1-rho²>0. Put R=||X||²,S=||Y||² and weight the four-row law by R^(p-1) S^(q-1); write E_* for the normalized expectation. The derivative condition is
```math
\begin{pmatrix} E_* S/q-2&2\rho\\2\rho&E_* R/p-2\end{pmatrix}\succeq0 .
```
We show that both tilted means are at least their values at nu=0. Sign flips allow rho>=0; rho=0 is immediate by independence.

Set beta=2(1-q) in (0,2). The R4 spherical kernel
```math
K(r,s)=E_{\theta\in S^3}\|r\theta+s e_1\|^{-\beta},\quad r,s>0,
```
is positive and TP2 in (r,s): for r2>=r1 the ratio K(r2,s)/K(r1,s) is nondecreasing in s. Here is a direct elementary verification. For r>=s, with x=s²/r² and a=beta/2 in (0,1),
```math
K(r,s)=r^{-\beta}H(x),\quad
H(x)=\sum_{n\ge0}\frac{(a)_n(a-1)_n}{(2)_n\,n!}x^n>0.
```
The first coordinate angular density on S3 induces the full-circle weight (1-cos(2theta))/(2pi). Expand the two factors (1-t exp(i theta))^-a and its conjugate for t=s/r<1. The coefficient at x^n for n>=1 is c_n²-c_(n+1)c_(n-1), where c_n=(a)_n/n!. This equals c_n²(a-1)/[(n+1)(a+n-1)], giving precisely the displayed series. H is strictly positive by the spherical integral, and every nonconstant coefficient is negative since a-1 in (-1,0). Thus H'<=0,H''<=0 and log H is decreasing and concave on (0,1). Mixed derivative in log r,log s is
```math
-4x[(\log H)'(x)+x(\log H)''(x)]\ge0.
```
Symmetry in r,s covers the other half-plane. First derivatives of the positive spherical integral are continuous at r=s: its angular singularity differentiated once is at most order beta+1<3 in a three-dimensional local angular chart, integrable with a uniform local bound (or use convergence of the derivative series at 1). Thus integrate monotone log-derivatives on both sides of the diagonal to obtain TP2 globally; no sign assumption on a second derivative exactly at the diagonal is needed. The r or s zero boundary is interpreted by continuity whenever finite.

## 2. R expectation increases with the noncentral negative-power shift

Given ||X||=r, its direction is uniform (X central). Put T_nu=||nu+sqrt(v)E||. The conditional negative-norm factor is f_nu(r)=E K(rho r,T_nu). The radial density ratio of T_nu to T_0 on s>0 is nondecreasing in s; explicitly it equals e^(-||nu||²/(2v)) times the sphere average of exp(s||nu|| theta_1/v), increasing by sign-pairing cosh. For r2>=r1, K(rho r2,s)/K(rho r1,s) is nondecreasing by TP2. Chebyshev's covariance identity under the density proportional to K(rho r1,s) dLaw(T_0)(s) implies f_nu(r2)/f_0(r2)>=f_nu(r1)/f_0(r1). Integrability follows from v>0 and beta<2. The tilted marginal radial density of X changes by the factor f_nu(r)/f_0(r) when nu is turned on, so the new normalized radial law stochastically dominates the old one by monotone likelihood ratio. In particular E_* R>=E_{*,nu=0} R. This argument did not require p>=1.

## 3. S expectation increases

Under the probability tilted only by R^(p-1), the centered Y0=rho X+sqrt(v)E remains isotropic. For each of its radii the sphere average of ||Y0+nu||^(2q) is nondecreasing in ||nu|| because the regularized positive norm power is subharmonic, whereas the sphere average of ||Y0+nu||^(2(q-1)) is nonincreasing because ||x||^(-beta) is superharmonic in R4. The latter distributional Laplacian away from zero is -beta(2-beta)||x||^(-beta-2), locally integrable (beta<2); its small-sphere flux tends to zero, so there is no point mass at zero. Equivalently regularize by (epsilon+||x||²)^(-beta/2), whose Laplacian is negative, then take monotone limits. The first statement follows by the usual subharmonic spherical mean. Thus the positive numerator increases and the denominator decreases in the ratio E_*S, proving E_*S>=E_{*,nu=0}S.

At nu=0, the derivative matrix is positive definite: for a rank-one perturbation ww^T of the zero Gram, write both deterministic shifts as a common vector t e times real w. The mean product is radial and subharmonic by Wang's logarithmic subharmonic mechanism in two real row dimensions, after averaging the two centered residual rows. Its Laplacian at zero is strictly positive for w!=0: outside a null set the sum of logarithmic gradients of the two factors is nonzero somewhere on an open Gaussian set (take the nonzero vectors aligned with each relevant w), and the squared gradient term of the product contributes positively; the local Laplacian singularities are integrable since both powers are positive. Convolution/dominated Gaussian differentiation proves the stated strictness. Consequently both diagonal increases preserve positive definiteness at the boundary mean Gram diag(0,||nu||²). This establishes derivatives there and by ordinary continuity in a neighborhood. It does not imply positivity along every long PSD increment leaving that neighborhood. Nor does it prove all-covariance mixed powers with both independent mean shifts nonzero.

Literature: the exact derivative identity is our Dec27 companion (public [wide_first_extension.md](https://github.com/IhreAugen/wishart-research-log/blob/3554f3f91308c1192f3b5ee71e4aff7715731f92/wishart/2026-12-27/wide_first_extension.md)), the two-real-row subharmonic comparison is Wang arXiv:2611.40994v1 Lemmas 4.9,5.3–5.4, Q6.2. Zhao arXiv:2606.29292v8 Theorem 14.1 uses a different full-admissible conditional covariance order. The angular series and TP2 ratio are the elementary additional ingredient here; do not claim priority from a targeted search.

## 4. Another derivative family: matched regression means, all powers

In the four-row representation, suppose nu=rho mu (or symmetrically mu=rho nu), with arbitrary positive p,q. Then Y conditional on X has the centered-regression form rho X+sqrt(v)E, without a separate translation. Given R, the conditional law of S is a scalar noncentral chi-square (scale v, noncentrality rho²R/v) depending only on R and not on the direction of X. Its likelihood ratio is nondecreasing when R increases: the radial density relative to the central gamma has positive series in noncentrality times squared radius, and the ratio for larger noncentrality is increasing by the nonnegative-coefficient power-series likelihood-ratio comparison (or by the Poisson count mixture and TP2 of the gamma shapes). Therefore its S^(q-1)-weighted mean is nondecreasing in R for any q>0. Meanwhile the radial R density for nonzero mu divided by its central density is a nondecreasing function of R, by the same noncentral chi-square likelihood ratio. Multiplication by the common factor R^(p-1) E[S^(q-1)|R] does not change that normalized likelihood-ratio order. It follows that E_* R and E_* S both dominate their zero-mean values; the same derivative criterion proves positive definiteness at these mean-Gram points. This gives a second boundary family with open local extensions for fixed parameters, not arbitrary noncentral means or arbitrary Loewner paths.

Replay: [verify_boundary_q62.py](../../reproduce/2026-12-29-minimal-rows/block2/verify_boundary_q62.py) uses 45-digit quadrature for 20 angular series values (max relative discrepancy 7.62e-44) and 20 TP2 check fixtures; four mean-zero-other-target and three matched-regression four-row QMC comparisons, 4 scrambles × 2^17 points. Both tilted means increased in all seven numerical checks (including p=5.5,q=.2,rho=.99), and minimum derivative eigenvalue increased. The numerics are only a smoke test, not the proof or a uniform local radius.
