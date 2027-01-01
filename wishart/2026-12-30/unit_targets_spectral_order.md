# Spectrum-averaged and determinant-value monotonicity: no two- or three-row obstruction for unit targets

2026-12-30 block 2 extension of the full-Gram threshold. Internal mathematical proof, independent audit pending. This does not imply Loewner monotonicity of the original conditional moment at saturated N=2,3.

## Theorem

Suppose centered iid real Gaussian rows have strictly SPD joint covariance, ordered widths (r,k,1), N≥max(r,k,2). Let the first block be whitened to identity covariance. For unit target exponents, define

```math
\mathcal F(\lambda)=E_{O}\,E[\det(B^TB)\|Z\|^2\mid A^TA=O\mathrm{diag}(\lambda)O^T],
```

with independent Haar O(r). Then $`\mathcal F`$ is coordinatewise nondecreasing for all strictly positive eigenvalues, including the saturated two- and three-row cases where the unaveraged conditional moment can fail Loewner monotonicity. As a consequence,

```math
d\longmapsto E[\det(B^TB)\|Z\|^2\mid\det(A^TA)=d]
```

is nondecreasing for d>0 by block 1's conditional Wishart eigenvalue coupling. For N=1 the earlier first-Gram counterexample excludes a universal theorem of either kind. Thus the universal row threshold for both these weaker conditional assertions is exactly N≥max(r,k,2).

## Proof

Use the exact noncentral Schur subset formula in unit_wide_unit_scalar_q62.md and its termwise derivative proof. Every term is a Loewner-increasing function except possibly the top subset j=N−1 when r=k=N≤3. At positive eigenvalues, common-Haar congruence preserves Loewner order, so the averaged contribution of all such already-monotone terms is also coordinatewise increasing. It remains to address the top subset for N=2,3. If its loading rank is deficient, that term vanishes identically. Otherwise denote its deterministic loading matrix by V (N×(N−1)), its ordinary Euclidean Gram determinant by $`J=\det(V^TV)>0`$`, and a unit normal by n. Write u,z for the last wide and scalar *loading vectors in the first whitened column space*, and `$`u_n=n^Tu,z_n=n^Tz,z_\perp=z-z_nn`$`. Let `$`S=O\mathrm{diag}(\lambda)O^T`$`, `$`d=\det S`$`, `$`T=\mathrm{tr}S`$`, `$`R=\mathrm{tr}S^{-1}`$`, and `$`\eta=\rho^2`$ as before.

The exact determinant and Schur identities for the top subset are

```math
D_I=Jd\,n^TS^{-1}n,\quad D_I a=Jd\,u_n^2,\quad D_I z_*=Jd\,u_n z_n,\qquad w=z^TSz.
```

They follow by completing an orthonormal basis of the range of V with n and using the Schur complement, then absorbing the positive within-basis scale J. The top contribution divided by J is

```math
d[(N+2\eta)n^TS^{-1}n+(n^TS^{-1}n)(z^TSz)+(N+z^TSz)u_n^2+4\rho u_n z_n].
```

Haar averaging gives the exact expression

```math
d\left[\frac{(N+2\eta)R}{N} + A z_n^2+B\|z_\perp\|^2
+\left(N+\frac{\|z\|^2T}{N}\right)u_n^2+4\rho u_n z_n\right], \qquad (1)
```

where

```math
A=\frac{TR+2N}{N(N+2)},\qquad B=\frac{(N+1)TR-2N}{N(N-1)(N+2)}.
```

Indeed for z=n, uniform sphere fourth moments give A, using $`\mathrm{tr}(SS^{-1})=N`$`; for z orthogonal to n, the sum over its N−1 orthogonal basis directions equals `$`TR/N-A`$. Cross terms vanish by Haar reflection. This derivation requires no independent random eigenvectors of S and S^{-1}; they have the same frame.

Differentiate (1) with respect to $`\log\lambda_i`$`, divide by d, and put `$`R_-=R-1/\lambda_i`$. Then

```math
d^{-1}\partial_i(dR)=R_-,\quad d^{-1}\partial_i(dTR)=(T+\lambda_i)R_-+1\ge (N-1)^2+1.
```

The last inequality uses the Cauchy product of the remaining eigenvalues and their inverses. In particular the derivative of dB is nonnegative. The derivative of dA divided by d is bounded below by

```math
a_0=\frac{N^2+2}{N(N+2)}.
```

Drop the nonnegative terms proportional to $`\|z_\perp\|^2`$` and retain the square coefficient with `$`z_n^2`$ alone. The normalized derivative is at least

```math
\frac{(N+2\eta)R_-}{N} +a_0 z_n^2+
\left(N+\frac{z_n^2(T+\lambda_i)}{N}\right)u_n^2+4\rho u_n z_n. \qquad (2)
```

If z_n=0 this is nonnegative. Otherwise set $`q=R_-/z_n^2>0`$`. Complete the square in u_n, use `$`T+\lambda_i\ge (N-1)^2/R_-`$` again and divide by `$`z_n^2`$. It suffices that

```math
\frac{N+2\eta}{N}q+a_0-\frac{4\eta}{N+(N-1)^2/(Nq)}\ge0. \qquad (3)
```

Multiplication by the positive denominator after multiplying top and bottom by q gives the polynomial

```math
(N+2\eta)q^2+\left[\frac{(N+2\eta)(N-1)^2}{N^2}+Na_0-4\eta\right]q+a_0\frac{(N-1)^2}{N}.
```

It is affine in eta∈[0,1]; it suffices to check eta=0,1. At zero all coefficients are positive. At eta=1,N=2 it is $`4q^2-3q/2+3/8`$`, whose discriminant is negative and leading coefficient positive. At eta=1,N=3 it is `$`5q^2+19q/45+44/45`$, with all positive coefficients. These are the only two exceptional N. Thus (2) is nonnegative, proving spectral monotonicity termwise after Haar averaging even there.

The determinant-value conclusion uses the version of conditional laws specified in block 1, after whitening; the original first covariance only rescales the determinant by a positive constant. The target moment is continuous on its SPD Gram cone. This is a true stronger order than the previous arbitrary-increasing-first-test covariance inequality (which alone does not imply the conditional expectation is nondecreasing).

## Literature and limits

Wang's arXiv:2611.40994v1 Question 6.2 targets full Gram order. This new spectral and determinant-value conclusion avoids the small-row obstructions for **unit wide and unit scalar** tests, but the separate three-scalar spectral obstruction in block 1 shows why the route cannot be generalized merely by saying all target products are symmetric after Haar averaging. The earlier Dec 29 unit-target separation covers arbitrary positive scalar exponent and increasing first tests, and the present note does not claim the stronger eigenvalue order for arbitrary scalar exponent. No priority guarantee. The exact small-row spectral derivative algebra and finite rational checks are in [`verify_unit_spectral_order.py`](../../reproduce/2026-12-30-critical-rows/block2/verify_unit_spectral_order.py).
