# A second wide-first sufficient region for two arbitrary real powers

2026-12-28 independent companion exploration. Use the previous exact derivative criterion, not the integer polynomial representation.

## Statement

Consider two scalar Gaussian target columns of length two, with iid centered residual rows of unit marginal variances and residual correlation $`\rho\in(-1,1)`$ and arbitrary deterministic mean matrix $`M`$ with Gram $`U\succeq0`$. For **real** $`p,q\ge1`$, if $`pq\rho^2\le1`$, their product norm moment $`F_{p,q}(U)=\mathbb E R^p S^q`$ is Loewner-nondecreasing in $`U`$. Strict derivative positivity holds for the strict inequality $`pq\rho^2<1`$. This is a covariance-dependent sufficient region, not a full endpoint proof. Together with the previous mixed-power bound and fractional rectangle it gives a partial quantitative region; the positive-integer theorem is stronger for integer pairs.

## Proof

Use the derived differential criterion ([wide_first_extension.md, 2026-12-27](../2026-12-27/wide_first_extension.md)). Let $`(X,Y)`$ now be the **four-row** jointly Gaussian target vectors with the same two noncentral rows and two added independent centered rows. Put $`R=\|X\|^2`$, $`S=\|Y\|^2`$, and let $`E_*`$ denote the tilted probability proportional to $`R^{p-1}S^{q-1}`$. The criterion is
```math
D=\begin{pmatrix}E_*S/q-2 & 2\rho\\2\rho &E_*R/p-2\end{pmatrix}\succeq0.\qquad (1)
```

For completeness derive it from the two-target joint transform $`\Phi_n(s,t)=D_0^{-n/2}\exp[-(s(1+2t)U_{11}+t(1+2s)U_{22}-4\rho stU_{12})/D_0]`$ with $`D_0=1+2s+2t+4(1-\rho^2)st`$. Direction $`ww^\top`$, $`w=(a,b)`$, differentiates to $`-[a^2s+b^2t+(2a^2+2b^2-4\rho ab)st]\Phi_{n+2}`$. Integrating by parts against $`R^p S^q`$ yields the directional derivative $`pq E_{n+2}R^{p-1}S^{q-1}\,w^\top D w`$. The prior proof handles fractional integrability via regularized test functions and Gaussian tails; here both exponents are at least one so it is even simpler.

Show $`E_*R\ge 2(p+1)`$ (and exchange labels). Conditional on $`X=x\in\mathbb R^4`$, $`Y`$ is isotropic Gaussian with mean $`m+\rho x`$ and covariance $`(1-\rho^2)I_4`$. Therefore
```math
g(x)=E[\|m+\rho x+\sqrt{1-\rho^2}Z\|^{2(q-1)}]
```

is log-subharmonic. Indeed, regularized norm powers with exponent $`q-1\ge0`$ have subharmonic log since $`\Delta\log(\epsilon+\|u\|^2)\ge0`$ in dimension four. Composition with scalar affine maps preserves this, and a positive integral of log-subharmonic functions is log-subharmonic (the formula for the log Laplacian contains a variance of log gradients, or use Hölder and the sub-mean property). Remove the regularization by dominated convergence of the positive smooth conditional moments (the zero exponent is constant). In particular multiplying by $`e^{\mu_X\cdot x}`$, whose log is harmonic, leaves a subharmonic function. Its spherical average $`h(r)`$ is nonnegative and nondecreasing in the radius $`r`$. The tilted marginal radial density of $`R`$ is consequently, up to normalization,
```math
R^{p}e^{-R/2}h(\sqrt R),\qquad R>0,
```

because the dimension contributes $`R^{4/2-1}`$ and the first power contributes $`R^{p-1}`$. This is the $`\Gamma(p+1,2)`$ density tilted by a nonnegative nondecreasing scalar function. For a gamma random variable $`T`$, independent-copy covariance implies $`E[Th(\sqrt T)]\ge E[T] E[h(\sqrt T)]`$, giving $`E_*R\ge2(p+1)`$. Exchange roles for $`E_*S\ge2(q+1)`$. Thus (1) is bounded below in Loewner order by
```math
\begin{pmatrix}2/q & 2\rho\\2\rho &2/p\end{pmatrix}.
```

The latter is PSD exactly when $`pq\rho^2\le1`$. Its strict PD version implies strict derivative in every nonzero PSD direction. Integrate along Loewner segments in the interior and extend by continuity to the boundary. In a general residual covariance, rescale the marginals; $`\rho^2`$ is the squared normalized residual correlation, and the scaling changes the mean Gram by congruence and multiplies the moment by a positive constant.

## Comparison and caution

For both nonnegative tilt exponents the spherical average argument is closely related to Wang arXiv:2611.40994v1 log-subharmonicity machinery and our previous gamma-factor argument in the mixed-power region (2026-12-27). It cannot simply be applied when $`p-1`$ or $`q-1`$ is negative. Most importantly, the separate lower bounds on the tilted marginals do **not** prove the derivative criterion when $`pq\rho^2>1`$. This is a sufficient condition that uses only weak residual correlation, not a necessary threshold. The new integer-exponent proof removes this restriction entirely for integer pairs and is conceptually stronger there. Targeted searches did not identify an identical sufficient condition; do not claim priority.

## Numerical check (not a certificate)

The companion [verify_weak_region.py](../../reproduce/2026-12-28-wide-first/block1/verify_weak_region.py) checks 24 four-row tilted Gaussian examples at two Sobol resolutions (2^16 and 2^18). The refined minimum excesses over the separate Gamma mean bounds were 0.01766566 and 0.00404810; the minimum refined eigenvalue of the 2×2 derivative matrix was 0.27535021. Maximum eigenvalue difference between resolutions was 0.02354865. These are numerical sanity checks, not error-controlled bounds.
