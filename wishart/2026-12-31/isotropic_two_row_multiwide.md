# Two-row isotropic wide regressions: determinant-value order for nonunit powers and many targets

2026-12-31 first Wishart block. Analytic result and exact integer-power controls; internal review only. The class is structured, not arbitrary SPD covariance. Its purpose is to retain a stronger conditional order even when no full-Gram order is available.

## Theorem

Let A be a 2×2 standard real Gaussian matrix and g=|det A|. For finitely many wide targets let
```math
B_j=\lambda_j A O_j+\sigma_jG_j,
\qquad O_j\in O(2),\quad \sigma_j>0,
```
where all G_j are independent standard real 2×2 Gaussian arrays, independent of A. For additional scalar or trace targets let
```math
K(A)=\prod_k(c_k+\|A L_k+E_k\|_F^2)^{h_k},\qquad c_k\ge0,\ h_k>0.
```
Offsets and loadings may be arbitrary fixed real matrices; alternatively E_k may have any jointly distributed Gaussian residual arrays independent of A and **all** G_j, including correlated residuals between different scalar targets. Then, for positive arbitrary real p_j, the conditional expectation of
```math
K(A)\prod_j\det(B_j^TB_j)^{p_j}
```
given g is nondecreasing in g>0. In fact each determinant power can be replaced by any nonnegative nondecreasing test of polynomial growth. Under invertible within-block normalizations the same holds after rescaling determinant variables by positive constants.

This supplies a covariance-independent first separation for these structured covariances with arbitrarily many nonunit wide targets, without requiring the scalar loads to have an inactive common direction. If there is just one B_j and arbitrarily many scalar targets with centered iid Gaussian row residuals and SPD overall covariance, it also yields full successive separation with A first, B next and the scalar tail, using the prior one-wide and scalar-tail theorems. It does not establish the later separations for an arbitrary number of mutually A-coupled wide blocks after A is removed.

## Proof

Use complex physical-row coordinates z_1=A_11+iA_21, z_2=A_12+iA_22, α=(z_1+iz_2)/2, β=(z_1−iz_2)/2. The variables α,β are independent proper complex normal of variance E|α|²=1. Thus their squared radii are independent unit exponentials, and signed det A=|β|²−|α|². Conditional on g, the two squared radii are U+g,U or U,U+g with equal probability, U~Exp(rate 2) independent of g and of the independent uniform phases. This follows by the change of variables (min radius, absolute difference).

Since right orthogonal O_j leaves the target determinant unchanged and the residual distribution invariant, absorb O_j on the right, so B_j=λ_j A+σ_j G_j. In the complex α,β coordinates of this B_j, conditional on A the two independent modes have means λ_j α, λ_j β and equal complex normal noise variances σ_j². With the larger first radius U+g (the other sign changes nothing for the absolute target determinant), the two squared mode radii are distributed as
```math
X_g\sim\frac{\sigma_j^2}{2}\chi^2_2\left(\frac{2\lambda_j^2(U+g)}{\sigma_j^2}\right),\quad
Y\sim\frac{\sigma_j^2}{2}\chi^2_2\left(\frac{2\lambda_j^2U}{\sigma_j^2}\right),
```
independently. By Poisson splitting of noncentral chi-square degrees, one can realize X_g=X_0+J_g with X_0 an independent copy of Y, and J_g an independent nonnegative compound Poisson process of rate λ_j²/σ_j² per unit g and jumps Exp(mean σ_j²). In particular J_g is nondecreasing under a common coupling.

The difference X_0−Y has a symmetric log-concave density: the scaled noncentral chi-square degree 2 density is log-concave (Karlin 1968; summarized and proved in Yaming Yu, [arXiv:1106.5241](https://arxiv.org/pdf/1106.5241), Theorem 1(i)), and convolution preserves log-concavity. A symmetric unimodal density has probability of each centered interval nonincreasing under a deterministic shift t≥0 (integrating an interval and comparing endpoint densities proves this). Therefore the law of |X_0−Y+t| increases stochastically in t≥0. Apply this comparison and the coupling of J_g: the squared absolute determinant |X_g−Y|², conditional on U and g, is stochastically nondecreasing in g. This argument does not require convex powers, so arbitrarily small positive real p_j are included.

The target wide conditional moments depend only on U,g, not the phases or the sign of det A. Given A and the offsets, independence of G_j makes the expectation of their product the product of these nonnegative moments. For the additional scalar/trace product, fix the smaller complex mode and all offsets. Each shifted squared Frobenius norm as a function of the other complex mode is a nonnegative constant plus a squared affine norm, whose logarithm is subharmonic in the complex plane; regularize zeros if needed. The product of positive powers is subharmonic. Its circle mean is nondecreasing with the radius. Thus its conditional expectation over both phases and the fair choice of which mode is larger is nondecreasing in g at fixed U. This works with arbitrary correlated scalar residual offsets by averaging afterward. Multiply the nonnegative wide and scalar conditional factors, then integrate U, whose law is independent of g.

## Exact polynomial cross-check and limitations

For integer wide p and scalar h, the difference X_g−Y has symmetric baseline X_0−Y and independent compound Poisson increment. Its even-moment polynomial in U,g has nonnegative coefficients: the baseline cumulant-generating function has only even terms with nonnegative coefficients (difference of iid noncentral exponentials), and the compound Poisson increment has cumulants proportional to g and positive jump moments. Independently the scalar phase average is the squared modulus of a holomorphic polynomial times its conjugate and hence has nonnegative squared-radius coefficients. The checks in verify_isotropic_detvalue.py compare the compound/difference-moment polynomial with a direct Gaussian phase/Wick computation, including a target with nonzero scalar loading. This is a sanity check, not needed for the noninteger theorem.

A separate exploratory probe_nonunit_detvalue.py expanded direct phase/Wick conditional polynomials for 430 strictly SPD fixtures at (p,h)=(2,1),(2,2),(2,3),(3,1),(3,2), with unrestricted integer loads and spanning arbitrary random rational SPD residual covariance; every computed positive-g coefficient was nonnegative. This is finite reconnaissance, NOT a proof that arbitrary SPD covariances admit the conditional-value order. Conditional scalar residuals correlated with the wide residual are not included in the theorem. Unequal canonical correlations mix the two complex modes and invalidate the factorization. Further sweeping random examples without an analytic mechanism is not a priority.

Compare Haoming Wang [arXiv:2611.40994v1](https://arxiv.org/html/2611.40994v1), Questions 6.2/6.3 and Lemma 5.4, and the prior Dec 30 paired-column peeling. This two-row condition is stronger than a first integrated separation; for scalar loads spanning both columns, the paired-column isolation rule need not apply. Yaming Yu's source above explicitly establishes the log-concavity input, and the Poisson split and convolution facts are classical. Zhao [arXiv:2612.13579v1](https://arxiv.org/html/2612.13579v1), Corollary 3.1 compares covariance paths, not conditioning determinant levels. No absolute novelty claim.
