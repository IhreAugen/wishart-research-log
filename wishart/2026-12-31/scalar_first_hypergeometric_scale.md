# Strict scale order for a determinant and a scalar, and a new minimum-row scalar-first theorem

2026-12-31 first research block. Internal analytic work, pending independent review. This section gives actual Q6.2/Q6.3 progress rather than only a projected test. The explicit two-minor hypergeometric moment is known in the nonsingular joint Wishart range; our proof below for discrete rows also covers the jointly singular endpoint, and the new use is its covariance Loewner derivative and a nonnegative rank-one polynomial decomposition.

## 1. Formula and strict full-scale Loewner monotonicity

Let B (width k) and scalar Z be N iid centered real Gaussian rows with SPD joint row covariance
```math
C=\begin{pmatrix}V&c\\ c^T&z\end{pmatrix},\quad N\ge\max(k,2).
```
For positive real powers q,h write H(C)=E_C[det(B^TB)^q||Z||^{2h}]. Put a=N/2 and λ=c^TV^{-1}c/z∈[0,1). Then
```math
H(C)=K\det(V)^q z^h\phi(\lambda),\qquad
\phi(\lambda)={}_2F_1(-q,-h;a;\lambda),
```
where K is the product of the two standalone standardized marginal moments.

**Independent discrete-row derivation, including N=k:** tilt the marginal law of B by its determinant power; B whitened Gram becomes Wishart of degrees N+2q, even if the full joint B,Z sample Gram is singular. Conditionally on B the scalar rows have mean B V^{-1}c, residual variance z(1−λ). The squared mean divided by z under the tilt is λχ²_{N+2q}, by orthogonal invariance of the marginal Gram. Consequently the Laplace transform of ||Z||²/z under this tilt is
```math
(1+2t)^{-a-q}(1+2(1-\lambda)t)^q.
```
A nonnegative normalized density with this transform is
```math
\frac{(1-\lambda)^q x^{a-1}e^{-x/[2(1-\lambda)]}}{2^a\Gamma(a)}
{}_1F_1(a+q;a;\lambda x/[2(1-\lambda)]),\quad x>0.
```
Termwise integration is valid by the positive Kummer series for 0≤λ<1. Taking its positive real h-th moment and applying Euler's hypergeometric transformation gives the displayed φ. This is the rank-one specialization of Genest, Ouimet and Richards [arXiv:2409.14512v1](https://arxiv.org/html/2409.14512v1), Theorem 3.1, whose full-density hypothesis is N>k. The tilt derivation here verifies the formula at N=k too.

**Claim:** for every N≥max(k,2) and all real q,h>0, H is strictly increasing under every nonzero PSD addition to its complete row covariance C, with no restriction on how the within-target and cross covariances change.

To prove it, standardize V=I_k and z=1 at the base point; the applied congruence only changes H by a deterministic positive factor. For a rank-one covariance direction (v,b)(v,b)^T, align c=√λ e_1 and write v=αe_1+v_⊥. With r=φ'/φ, the derivative divided by H is
```math
q\|v_\perp\|^2 + (q-\lambda r)\alpha^2
 +2r\sqrt\lambda\,\alpha b + (h-\lambda r)b^2.
```
At λ=0 this is strictly positive on all nonzero directions. At λ∈(0,1), r>0: the derivative formula φ'=(qh/a) {}_2F_1(1-q,1-h;a+1;λ) and Euler transformation give strictly positive series after extracting the positive factor (1−λ)^{a+q+h−1}. Thus the remaining 2×2 quadratic is strictly positive if
```math
qh-\lambda(q+h)r-\lambda(1-\lambda)r^2>0.
\qquad (1)
```
The two diagonal entries are then positive, since the left side becomes negative at r=q/λ or r=h/λ.

Here is an exact comparison proof valid for noninteger powers. Let r_*(λ) be the unique positive root of the quadratic in (1). It diverges at zero, whereas r(0)=qh/a. The hypergeometric ODE (DLMF 15.10.1) gives
```math
\lambda(1-\lambda)r'+\lambda(1-\lambda)r^2+[a+(q+h-1)\lambda]r-qh=0.
```
At any possible crossing r=r_* the actual derivative is −(a−λ)r/[λ(1−λ)]. Implicit differentiation of the root gives
```math
r_*'=-\frac{r[(q+h)+(1-2\lambda)r]}{\lambda[(q+h)+2(1-\lambda)r]}.
```
The ratio (a−λ)/(1−λ)≥1 for a≥1, while the ratio [(q+h)+(1−2λ)r]/[(q+h)+2(1−λ)r] is strictly less than 1 (the denominator exceeds the numerator by r). Hence r'<r_*' at every crossing. Starting strictly below, r cannot reach/cross the barrier. This proves (1) throughout 0<λ<1. A finite PSD increment is a sum of rank-one increments; integrate each strictly positive derivative along its segment in the SPD cone.

The row threshold N≥2 is sharp for a universal determinant-scalar scale theorem: at N=k=1 and q=h=1, V=z=1, c=9/10, the covariance addition direction (1,−1)(1,−1)^T gives derivative 2−4(9/10)=−8/5. The theorem is a scale comparison, not an order in a conditioned sample Gram.

## 2. Consequence for Q6.3: global scalar-first exponents 0<p≤1, and local arbitrary first exponent

For an additional scalar first block X with variance v>0 and cross covariance b with (B,Z), Gaussian exponential tilting by exp(−s||X||²) changes the target marginal covariance to C−[2s/(1+2sv)] b b^T. Thus
```math
E[e^{-s\|X\|^2}\det(B^TB)^q\|Z\|^{2h}]
=E[e^{-s\|X\|^2}]\,H(C-\frac{2s}{1+2sv}bb^T).
```
Scale monotonicity says every 1−exp(−s||X||²) is positively correlated with the target product. Integrate the Bernstein representation of x^p when 0<p<1; at p=1 differentiate at zero. This yields universal first scalar separation for every 0<p≤1, arbitrary real q,h>0 and N≥max(k,2), strict if b≠0. Remaining two-block separation is already known. This also supplies first separation for a first wide block of any admissible width with cross covariance rank one, determinant exponent p≤1, by the independent inactive-column factorization from Dec 30. The negative result at saturated N=1 is consistent. Attribution: covariance-scale calibration and initial response formulas are given by Guangqian Zhao [arXiv:2612.13579v1](https://arxiv.org/html/2612.13579v1), Eq. (2.5), (2.7)–(2.9); our strict positivity for the determinant and scalar target product is the additional ingredient.

For a general first block A of width r≤N and exponent p>0, whiten it and fix the target marginal C. Let actual cross covariance tR, R any nonzero r×(k+1) matrix, sufficiently small t. Under the probability tilted by D_A^p, the row-array covariance is (1+2p/N)I (invariance and the tilted Gram Wishart). The conditional target residual covariance is C−t²R^TR and its mean t A R. Expanding the centered Gaussian density in t and averaging the mean shows
```math
\frac{E[D_A^p\det(B^TB)^q\|Z\|^{2h}]}{E[D_A^p]}
-H(C)=\frac{2p}{N} t^2\,D H(C)[R^TR]+O(t^4).
```
Indeed at order t² a mixture of mean shifts contributes the same score as the row-covariance increment (1+2p/N)t²R^TR, while the independent residual subtracts t²R^TR. Gaussian density differentiation is justified on a sufficiently small SPD neighborhood because the target product has only polynomial growth. The expectation is even (change sign of A). This is precisely the determinant-specialized initial-response formula of Zhao Eq. (2.5) above, rather than a new general response identity. Because the derivative is strictly positive, first separation holds in a full-dimensional neighborhood of zero cross covariance at fixed target and first marginal for **all** real p,q,h>0 (uniform over R of unit Frobenius norm by compactness and analytic remainder). This excludes near-independence searches as a route to a first-separation counterexample for two wide nonunit blocks. It does not establish global separation at arbitrary cross covariance.

## 3. Integer target powers: exact rank-one covariance polynomial decomposition, then full-Gram Q6.2

Assume now q,h are nonnegative integers. At fixed SPD C as in Section 1, consider the entire polynomial H(C+s vv^T) in s≥0. We show all its coefficients are nonnegative at N≥max(k,2), for every real rank-one direction v=(u,b), and not only the first derivative.

Standardize V=I,z=1, set A_0=||u||², B_0=b², α=u·c and λ=||c||². By determinant lemma and rank-one inverse,
```math
\det V_s=1+sA_0,\quad z_s=1+sB_0,\quad
\lambda_s=\frac{Q(s)}{(1+sA_0)(1+sB_0)},
```
where Q(s)=λ+s(A_0λ−α²+2bα)+s²A_0B_0.
If A_0>0 define c_0=α/√A_0 and λ_⊥=λ−c_0²≥0. Then
```math
Q(s)=(c_0+s\sqrt{A_0}b)^2+\lambda_\perp(1+sA_0).
```
A_0=0 has the same identity with c_0=0, λ_⊥=λ. Let P(s)=(c_0+s√A_0 b)². The terminating series for φ gives
```math
\frac{H(C+s vv^T)}{K}
=\sum_{j=0}^{\min(q,h)}
\frac{q^{\underline j}h^{\underline j}}{(a)_j j!}
(1+sA_0)^{q-j}(1+sB_0)^{h-j}Q(s)^j .
```
Expand Q(s)^j by the positive λ_⊥ term and regroup with ℓ the number of those factors. The result is the exact decomposition
```math
\sum_{\ell=0}^{\min(q,h)}
\frac{q^{\underline\ell}h^{\underline\ell}\lambda_\perp^\ell}{(a)_\ell\ell!}
(1+sA_0)^\ell\,T_{N+2\ell;q-\ell,h-\ell}(s),\qquad (2)
```
where T_{m;u,v}(s) is the normalized moment of the product of powers u,v of two scalar-column squared norms at m rows, with base scalar covariance [[1,c_0],[c_0,1]] plus rank-one covariance s(√A_0,b)(√A_0,b)^T. The identity follows directly by replacing j by j+ℓ in the finite hypergeometric sum. The base covariance is SPD since |c_0|<1.

For two scalar-column targets at any integer m≥2, and nonnegative integer powers u,v, all coefficients of this rank-one scale polynomial T are nonnegative. A short independent proof: realize the covariance addition by an independent m-dimensional normal vector times (√A_0,b)√s. Conditional on its length, the product expectation (over residuals) is independent of its direction by physical-row rotations. Therefore one may average over a circle in the first two rows. At fixed residuals each shifted squared norm is a nonnegative constant plus the squared modulus of an affine holomorphic complex polynomial in the circle variable; its nonnegative integer power expands into a nonnegative sum of squared holomorphic polynomials. Their product is such a sum, and circle averaging eliminates unequal powers, leaving polynomial coefficients in radius² equal to nonnegative squared moduli. Average residuals and then the independent radius of the normal vector. This proves the claim for any correlation between the two residual scalar columns.

Every coefficient in (2) is nonnegative, and so is every coefficient of the polynomial (1+sA_0)^ℓ. Thus H(C+s vv^T) has nonnegative coefficients for arbitrary q,h integers, regardless of the signs of the original scalar correlation and covariance update direction. The raw polynomial need not have this property in the hypergeometric summands individually, since Q(s) can have negative linear coefficient; the decomposition into inflated scalar row counts is the key.

Now let the first block be **scalar X**, condition on ||X||²=x. Regress targets on it with arbitrary real loading vector v and SPD centered residual covariance C. At fixed x the conditional target expectation ψ(x) is a polynomial in x for integer q,h: evaluate at mean √x e_1 v^T by row isotropy, odd powers vanish by row reflection. Averaging over a standard X with added variance s yields H(C+s vv^T)=E[ψ(sχ²_N)]. Hence its coefficient of s^j equals the coefficient of x^j in ψ times the positive moment E[(χ²_N)^j]. By (2) all coefficients of ψ are nonnegative. This proves full **scalar-first Q6.2 for every pair of nonnegative integer target powers q,h, with N≥max(k,2)**, which is minimum admissible N if k≥2. Strictness for q,h>0 and v≠0 follows from the strictly positive first scale derivative (coefficient of x). With any positive real first exponent p this proves scalar-first successive separation at those target integer powers. For a first wide block of arbitrary admissible width but concatenated regression loading rank at most one, its target conditional mean depends only on a single compressed quadratic form in its conditioned Gram; hence the same full Loewner order follows by the rank-one argument, not just integrated separation.

If q or h is zero, the usual single target result applies; if both positive and N=k=1, appropriate scalar counterexamples exist. Formula (2) uses **integer** q,h to obtain nonnegative series coefficients and terminating scalar polynomials. It does not establish full scalar-first Q6.2 for arbitrary noninteger q,h; the global limited first-power separation in Section 2 does cover all real target powers.

## Literature and verification

Genest–Ouimet–Richards, [arXiv:2409.14512v1](https://arxiv.org/html/2409.14512v1), Theorem 3.1 and Corollary 3.4 give the explicit two-minor moment and quantitative product inequality at nonsingular full-admissible shapes; the former is precisely the hypergeometric factor used here. Zhao, [arXiv:2612.13579v1](https://arxiv.org/html/2612.13579v1), Eq. (2.5), (2.7)–(2.9) provide the scale and initial-response correspondences for polynomial-growth tests; the strict target scale derivative and (2) are the additional results here. Wang [arXiv:2611.40994v1](https://arxiv.org/html/2611.40994v1) Questions 6.2/6.3 and Lemma 5.4 gives general sufficient thresholds and two-block order. DLMF [15.8.1](https://dlmf.nist.gov/15.8.E1) and [15.10.1](https://dlmf.nist.gov/15.10.E1) provide the standard Euler transformation and ODE. No claim of priority; other research may contain variants.

The companion verify_scale_local_separation.py tests 24 exact second-order cross responses and scale derivatives using raw Gaussian row Wick polynomials, independently of the hypergeometric derivative. verify_integer_rankone_scale.py checks the entire scalar-first conditional polynomial against raw noncentral Gaussian moments and the decomposition (2). The finite searches of actual two-wide integrated first separation are separate diagnostics and do not replace a proof.
