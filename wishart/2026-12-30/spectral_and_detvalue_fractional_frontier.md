# Scalar-power frontier after eigenvector averaging, and a separate determinant-value certificate

2026-12-30 block 2. Analytic reductions and exact finite-*exponent* algebra certificates. Each certified exponent result is uniform in continuous covariance/load/eigenvalue parameters, not a finite grid of parameter points. The general real-power theorem in unit_wide_arbitrary_scalar_q62.md is stronger in scope for full Gram order where it applies. This note addresses its remaining small-row spectral cases. All results are internally checked and require independent review.

## 1. General scalar-power top-subset reduction

Keep the saturated top-subset notation of unit_targets_spectral_order.md, now with M(w)=E||G+z||^(2h), $`w=z^TSz`$ using scalar loading z in the first column space. The top averaged term, divided by its fixed Euclidean scale J, is the Haar average of

```math
d\left[R_n(M+2\eta M')+u_n^2M+4\rho u_nz_nM'+4\eta z_n^2M''\right]
```

with $`R_n=n^TS^{-1}n`$`. All lower subsets are already Loewner-increasing by the m≥2 theorem for every h>0. For a derivative in log eigenvalue i, put `$`w_i=\lambda_i z_i^2`$` in eigenvector coordinates and `$`R_n^-=R_n-n_i^2/\lambda_i`$. The normalized derivative is the Haar average of

```math
R_n^-(M+2\eta M')+w_iR_n(M'+2\eta M'')
+u_n^2(M+w_iM')+4\rho u_nz_n(M'+w_iM'')+4\eta z_n^2(M''+w_iM'''). \qquad (1)
```

The positive coefficients multiplying $`n_j^2`$` in the first two terms follow from M>0,M'>0,`$`M''/M'>-1/2`$` for all h>0. Given the direction of z in the eigenframe, conditional averaging of n_j² splits into the squared projection along z and the uniform perpendicular covariance, with cross terms zero by symmetry. Thus only the case `$`n\parallel z`$` needs to be checked after minimizing in u_n: the potentially negative square-completion contribution scales as `$`z_n^2`$, while the remaining perpendicular contribution is nonnegative. If z=0 the sign is immediate.

Write $`Z=\|z\|^2`$`, `$`x_j=Z\lambda_j>0`$`, and `$`t_j`$` for the squares of the normalized scalar loading direction in the Haar frame. They have Dirichlet(1/2,…,1/2). Set `$`w=\sum_j x_jt_j`$`, `$`v=x_i t_i`$`, `$`R_x=\sum_jt_j/x_j`$`, `$`R_x^-=R_x-t_i/x_i`$. Define the exact integrals

```math
A=E(M+vM'),\quad B=E(M'+vM''),\quad C=E(M''+vM'''),\quad
D_\eta=E[R_x^-(M+2\eta M')+vR_x(M'+2\eta M'')].
```

The determinant of the 2×2 quadratic form in (1) is nonnegative if and only if

```math
A(D_\eta+4\eta C)-4\eta B^2\ge0. \qquad (2)
```

Here A>0. This expression is affine in eta∈[0,1]. At zero it is strictly positive, so it suffices to prove (2) at eta=1; actual SPD residual correlations have eta<1. These conditions are sufficient for spectral monotonicity for any W (and exact for the unrestricted normal-aligned top subset), not a replacement for the original full-Gram condition.

There is a useful additional scalar reduction for a future real-exponent proof: conditional on t_i=t, let V be the normalized remaining weighted arithmetic mean of the x_j. Their weighted inverse mean is at least 1/V by Cauchy. Replacing it by 1/V only reduces D_eta. Then t∼Beta(1/2,(N−1)/2), $`w=V+(x_i-V)t`$`, v=x_i t. Put `$`G=M+2\eta M'`$. The reduced D has exact integration-by-parts identity

```math
D_\eta=\frac1{2V}E[(1+(N-2)t)G(w)]+E[t G'(w)].
```

Indeed multiply the original expression by V and write its derivative coefficient as $`Vt+(x_i-V)t(1-t)`$; beta integration by parts gives the identity. A PSD proof for every V>0 would persist after mixing over the remaining directions. This proof remains open for general h outside the already certified range.

## 2. Exact integer-power certificates

When h is a positive integer, M is the noncentral chi-square moment polynomial. Use

```math
E\prod_jt_j^{a_j}=\frac{\prod_j(1/2)_{a_j}}{(N/2)_{\sum_j a_j}}.
```

Multiplying (2) at eta=1 by $`\prod_{j\ne i}x_j`$ clears its denominators. The script [`verify_spectral_integer_powers.py`](../../reproduce/2026-12-30-critical-rows/block2/verify_spectral_integer_powers.py) computes the exact polynomial. The nonselected x_j are symmetric, so order them and use nonnegative gap coordinates. The following results were established for the entire continuous domain by exact algebra:

- N=2, h=1,2,3: polynomial coefficients in the selected x_i are univariate polynomials in the other x. The few with negative coefficients have zero positive roots by exact Sturm root counts and positive leading coefficients; all others are coefficientwise positive. Thus (2) holds. At h=4 the boundary coefficient has two positive roots and is negative at the other x=1, as the actual counterexample below confirms.
- N=3, h=1,...,10: the polynomial in the selected x and ordered nonselected gap coordinates has all nonzero coefficients positive (16 through 2002 nonzero coefficients). Thus (2) holds.
- N=4, h=4,5,6: the corresponding gap coefficient certificate passes (915,1705,2912 nonzero coefficients). This extends the spectrum result into the region where full-Gram order fails.

For h=1 the companion hand proof covers arbitrary N≥2. For N≥5 all real h>0 already follow from full-Gram monotonicity. At N=4, all 0<h≤3 already follow from it. These finite-exponent certificates do not claim an interval in real h or extensional induction in h. The exploratory floating quadrature probe_spectral_arbitrary_h.py/.json tested wider powers up to 64 in dimensions 2–4. It detected the N=2 high-power failure and found no negative score in its sampled N=3/4 cases; absence of failures is not a proof.

## 3. Actual N=2, h=4 spectrum failure, despite increasing determinant-conditioned value

Take N=r=k=2. A is standard; B and Z are regressed on it with mean loadings $`L e_1,u e_2,e_2`$, independent standardized B residuals, Z standardized residual correlated only with the last B column by rho. Use L=100,u=−5/2,rho=999/1000, strictly SPD. Write fixed Gram eigenvalues x,y, t the squared e2 component of the x eigenvector, so w=xt+y(1−t). The exact complete Haar-averaged product is

```math
E_t\big[(2+u^2w)M+(4\eta+4\rho uw)M'+4\eta wM''
+L^2\{[x(1-t)+yt](M+2\eta M')+xy(u^2M+4\rho uM'+4\eta M'')\}\big].
```

At y=1, increasing x from 1/1000 to 1/500 gives the exact negative difference

```math
-121280922263348183763/204800000000000000.
```

Both eigenvalue vectors are strictly positive. This directly refutes universal spectral monotonicity for h=4, not just a sufficient criterion. Even so, averaging the same polynomial under trace $`2g+E`$, g=sqrt(d), E exponential of mean 2 (block 1's exact N=2 conditional spectrum) yields the polynomial

```math
62500 g^6+\frac{8941625}4g^5+\frac{435472727}{20}g^4+\frac{3875339802629}{62500}g^3
+\frac{915808898274}{15625}g^2+\frac{3738936475689}{62500}g+\frac{3739176091881}{62500}.
```

It is strictly increasing. Both computations are exact in spectral_h4_counterexample.py/.json. This fixture separates full Gram, spectrum, and determinant-value statements. It does not demonstrate failure of the last statement.

## 4. A separate exact determinant-level reduction at N=r=k=2

For the whole N=2 saturated family we can prove determinant-value order beyond the spectral failure at h=4 (at the integer exponents certified below). Rotate the first loading space so z=√Z e_2, let $`s=\|A e_2\|^2>0`$`, condition on `$`\det(A^TA)=g^2`$`. Independent Bartlett coordinates give `$`s\sim\chi^2_2`$`, `$`g^2=sQ`$`, `$`Q\sim\chi^2_1`$ independently, before conditioning. Thus the conditional density of s is proportional to

```math
s^{-1/2}\exp[-(s+g^2/s)/2].
```

The parallel coefficient of the other standard column is an independent standard real normal X. Conditional on s and g, the other column's squared norm is $`g^2/s+X^2`$` and the offdiagonal Gram entry is symmetric under X→−X. In the top term, averaging over X yields a combination of the `$`n\parallel z`$` contribution with weight `$`\cos^2\theta`$` and its perpendicular contribution with weight `$`\sin^2\theta`$`. The potentially negative quadratic part after completing the square in u_n scales with `$`z_n^2=Z\cos^2\theta`$`. The perpendicular part is nondecreasing, because the conditional law of s increases in likelihood-ratio order as g increases, and `$`s(M(Zs)+2\eta M'(Zs))`$ is an increasing nonnegative function. Again it suffices to check the normal-aligned top term. For Z=0 the cross term vanishes.

For $`n\parallel z`$ the top conditional product divided by J is exactly

```math
E_g[(1+g^2/s)(M(Zs)+2\eta M'(Zs))]
+g^2 E_g[u_n^2M(Zs)+4\rho u_n\sqrt{Z}M'(Zs)+4\eta Z M''(Zs)].
```

Define A,B,C as the g derivatives of $`g^2 E_g M,g^2 E_g M',g^2 E_g M''`$, and D_eta as the derivative of the first expectation. A>0 by the likelihood-ratio order. Again the determinant condition is affine in eta:

```math
A(D_\eta+4\eta Z C)-4\eta Z B^2\ge0.
```

At eta=0 the first expectation is nondecreasing: $`E_g M`$` increases, and `$`g^2 E_g[M/s]=g E_g^- M`$`, where `$`E_g^-`$` has density proportional to `$`s^{-3/2}\exp[-(s+g^2/s)/2]`$` and is likewise likelihood-ratio increasing. The identity follows from the substitution s→g²/s, giving `$`E_g(1/s)=1/g`$. Thus only eta=1 need be checked.

For any integer j≥0 let $`\mu_j=E_g s^j`$`. We have `$`\mu_0=1,\mu_{-1}=1/g`$ and exact recurrence

```math
\mu_{j+1}=(2j+1)\mu_j+g^2\mu_{j-1}
```

by integrating the derivative of $`s^{j+1/2}\exp[-(s+g^2/s)/2]`$. Consequently A,B,C,D are explicit polynomials in g,Z after cancellation of the reciprocal factor by g². The script [`verify_detvalue_integer_powers.py`](../../reproduce/2026-12-30-critical-rows/block2/verify_detvalue_integer_powers.py) expands the determinant polynomial coefficientwise in these two positive variables. The exact coefficient certificates pass for every integer h=1,...,16 (6 to 561 nonzero coefficients, all strictly positive). Dec 29 [gap derivative finite certificate](../2026-12-29/gap_derivative_finite.md) already established h=0,...,6 by a different coefficient proof; the new range beyond that result is h=7,...,16. They are universal over all SPD covariances, g>0 and Z>0, for each checked integer exponent. The lower subsets are already Loewner-increasing and determinant-condition monotone by block 1's coupling. This does not depend on spectral monotonicity, and therefore it recovers a strictly broader conditional assertion at h=4.

The general real h determinant-value proof remains open; the exact reductions are a possible route. We have not proved a universal induction over integer h.

## 5. Prior work and terminology

Rechecked the primary versions Wang [arXiv:2611.40994v1](https://arxiv.org/html/2611.40994v1) Q6.2/Q6.3 and Section 2; Genest–Ouimet–Richards [arXiv:2311.00202v3](https://arxiv.org/html/2311.00202v3) on eigenvalue MTP2; Zhao [arXiv:2612.13579v1](https://arxiv.org/html/2612.13579v1) Corollaries 3.1/3.2 and induced radial orders. The present comparison fixes covariance and varies conditioning eigenvalues or a determinant; radial covariance scaling and eigenvalue association neither give nor contradict it. The GIG/Bessel-moment recurrence is classical; the use of it for the top-subset conditional derivative certificate is the specific observation here. Search did not identify a source establishing these exact exponent certificates; no claim of definitive novelty.

### 6. Attempted all-integer induction, not yet closed

At N=2, write $`M_h(w)=\sum_j a_j w^j`$` with `$`a_j=2^{h-j}h!\binom hj/j!`$`. The ratios are `$`(j+1)a_{j+1}/a_j=(h-j)/(2(j+1))=:b_j`$`. Let `$`Q_j=\partial_g(g^2\mu_j)`$`, `$`P_j=\partial_g(\mu_j+g^2\mu_{j-1})`$`. Then `$`P_j=\mu_j'+Q_{j-1}`$` for j≥1; `$`P_0=1`$`. An obvious coefficientwise lower bound `$`P_j\ge Q_{j-1}`$` is insufficient to dominate the negative `$`4Z B^2`$ by matching each identical-index coefficient separately: the coefficient gap of that weakened comparison at index j is proportional to

```math
b_j\left[\frac1{j+1}+\left(4+\frac2{j+1}\right)b_{j+1}-4b_j\right],
```

which can be negative (h=1,j=0). This does not refute the exact polynomial, whose full coefficient checks through h=16 pass. A stronger coefficient identity uses the explicit Bessel-polynomial coefficients: for the g^a coefficient a≥1 of $`Q_j`$,

```math
[g^a]P_{j+1}=[g^a]Q_j\left(1+\frac{2(j-a+1)}{a(a+1)}\right),\quad 1\le a\le j+1,
```

with an additional positive constant term in $`P_{j+1}`$. The full convolution may require symmetrizing different j values, not the pointwise ratio comparison. This is a concrete next direction rather than an all-integer proof.

Independent replay [`verify_detvalue_two_paths.py`](../../reproduce/2026-12-30-critical-rows/block2/verify_detvalue_two_paths.py) matches the complete conditional polynomial from the QR/GIG construction against the separate Haar/trace/exponential averaging method in 12 exact fixtures (h=1,...,6, two covariance/load tuples).

### 7. Real-exponent GIG reconnaissance (not a certificate)

The substitution $`X=\sqrt{s}-g/\sqrt{s}`$ maps the conditional GIG distribution to a standard-normal integral with positive weight:

```math
y=(X+\sqrt{X^2+4g})/2,\quad s=y^2,\quad W=1+X/\sqrt{X^2+4g}.
```

Then $`E_g f(s)=E_{X\sim N(0,1)} W f(y^2)`$`, whereas `$`E_g^- f(s)=E_X(2-W)f(y^2)`$`. Normalization follows from the odd part of W; the density factors are obtained via the Jacobian. We also have `$`\partial_g s=W`$` and `$`W_g=-2X/(X^2+4g)^{3/2}`$`. For the eta=1 scalar G=M+2M', the first derivative coefficient simplifies to `$`D=E_g G+g\partial_g E_g^-G`$` using the GIG likelihood-ratio derivative `$`\partial_g E_g G=E_g G-E_g^-G`$. This is exact and gives a stable quadrature formula and additional route for analysis.

The probe [`probe_detvalue_real_powers.py`](../../reproduce/2026-12-30-critical-rows/block2/probe_detvalue_real_powers.py) uses Gauss–Hermite quadrature at 160 nodes, 500 random (g,Z) points per h over a broad log-box, replaying each minimum with 320 and 640 nodes; h ranges from 0.05 to 64.5. All finite sampled determinants were positive, with the narrowest normalized ratio around 0.00184 at h=64.5. The high-order replay agrees at that point. No all-real theorem follows from these tests; the remaining challenge is a proof of the exact derivative matrix PSD, possibly using the displayed normal transform and GIG likelihood-ratio comparison.
