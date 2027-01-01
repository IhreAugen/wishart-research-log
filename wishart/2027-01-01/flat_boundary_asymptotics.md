# Positive next-order response on the exactly shared flat boundary

> **同日后续：** [统一半幂下方邻域](half_boundary_global_neighborhood.md) 不需要此高阶渐近即可证明完整邻域；本页作为严格的边界响应与对照独立保留。


January 1, 2027, block 3. This computes the leading derivative on the unique zero-initial-response manifold identified in `half_boundary_singular_localization.md`. It is not a uniform perturbation estimate away from this manifold; it indicates the correct possible fractional/log scaling for the remaining small-p problem.

Let N=k>=2, ell=N-1, all smaller residual columns exactly equal to the first N-1 wider residual columns, residual marginals identity, and final wider column independent standard. Let its loading be zero, and in aligned shared coordinates impose p u_a+q v=0 with nonzero concatenated loading. Orthogonally rotate the shared columns so the nonzero active loads lie on the first one, with scalar amplitudes alpha and beta, p alpha+q beta=0. In particular alpha,beta are nonzero, opposite, and alpha!=beta. All other N-2 shared columns H are unloaded. Integrate the independent unloaded final wider column, then condition on H and project the loaded common column onto H^perp, a two-dimensional row space. This reduces the conditional moment exactly to a positive constant (moment of det(H^TH)^(p+q), orientation-independent) times

```math
 E_T[f(xT)],\qquad f(x)=E_{G\sim N(0,I_2)}[\|G+\alpha\sqrt{x} e\|^{2p}\|G+\beta\sqrt{x} e\|^{2q}].
```

For N>2, T=||P_{H^perp}e||^2 has Beta(1,(N-2)/2) law by rotational invariance, independent of H's Gram. N=2 use T=1. The equality includes the jointly singular residual covariance, no density of the full sample Gram is used. This exact manifold is already known nondecreasing by unloaded-null-column projection; the new part is the response order when the derivative vanishes at zero.

## 1. Complex-plane Laplacian identity, including nonsmooth zeros

Identify G and y with complex coordinates z and y. For fixed z, away from the two zeros, the logarithms of |z+alpha y| and |z+beta y| are harmonic. The ordinary Laplacian of their positive-power product equals the product times the squared log-gradient. Using p alpha+q beta=0 gives the precise identity

```math
 \Delta_y(|z+\alpha y|^{2p}|z+\beta y|^{2q})
 =4[p\alpha(\beta-\alpha)]^2 |y|^2
   |z+\alpha y|^{2p-2}|z+\beta y|^{2q-2}.
```

For y!=0, the two singular centers in z are distinct and each displayed power is locally integrable in two dimensions because p,q>0. For fixed nonzero z, the y-zero sets are also distinct; extension by distributional Laplacian has no extra delta atoms (positive power vanishes, integration flux O(rho^(2p)) or O(rho^(2q)) tends to zero). The exceptional z=0 is Gaussian-null; using nonnegative locally integrable Laplacians and Fubini against smooth compactly supported nonnegative test functions gives the averaged Laplacian formula on y!=0. Local integrability in y including origin also follows from the estimates below. Gaussian tails dominate at infinity. No division by a zero determinant or limiting differentiability at x=0 beyond first derivative is assumed.

Define s=p+q, A=p alpha(beta-alpha) and

```math
 I(x)=\int_{\mathbb R^2}\frac{e^{-\|z\|^2/2}}{2\pi}
 \|z+\alpha\sqrt{x}e\|^{2p-2}\|z+\beta\sqrt{x}e\|^{2q-2}\,dz.
```

The radial Laplacian identity in 2D for F(y)=f(|y|^2) is Delta F=4(x f'(x))'. Thus

```math
 (x f'(x))'=A^2 x I(x),\quad f'(x)=\frac{A^2}{x}\int_0^x u I(u)\,du>0\quad(x>0).
```

The integration constant is zero: f is continuous at x=0 by Gaussian domination, RHS locally integrable after multiplication by x, and a nonzero constant in x f'(x) would imply logarithmic divergence of f at zero. This also proves strict positivity for every finite positive x in this limiting model.

## 2. Three sharp orders as x down to zero

- **s>1**: I(x)->I(0)=E||G||^{2s-4}=2^{s-2} Gamma(s-1)>0. To prove convergence despite moving centers, split into a disk of radius L sqrt(x) containing both centers and its complement; inside, rescaling gives O(x^{s-1}) times a finite local shifted-center integral; outside, for L large the two norms are comparable to ||z||, and ||z||^{2s-4} is locally integrable. Dominated convergence outside and then near zero. Hence

```math
 f'(x)\sim \frac{A^2}{2}\,2^{s-2}\Gamma(s-1)x.
```

- **s=1**: I(x)=(1/2)log(1/x)+O(1). In the annulus L sqrt(x)<=||z||<=1 the product of powers is ||z||^{-2}(1+O(sqrt(x)/||z||)); Gaussian density equals (2pi)^{-1}(1+O(||z||²)). Radial integration gives log(1/sqrt(x))+O(1). The inner region contributes O(1) by rescaling about the distinct centers; outside radius 1 contributes O(1). Thus

```math
 f'(x)\sim \frac{A^2}{4} x\log(1/x).
```

- **0<s<1**: set z=sqrt(x) w to obtain

```math
 I(x)\sim x^{s-1} C_{p,q,\alpha,\beta},\quad
 C_{p,q,\alpha,\beta}=\frac1{2\pi}\int_{\mathbb R^2}\|w+\alpha e\|^{2p-2}\|w+\beta e\|^{2q-2}\,dw>0.
```

The rescaled kernel is integrable near distinct centers because individual powers exceed -2, and at infinity the combined exponent is 2s-4<-2. Dominated convergence is immediate with Gaussian factor exp(-x||w||²/2)<=1. The integral can be evaluated exactly: for s<1 both p,q<1, and introducing two Gamma-integral representations of the negative powers and completing the square in w gives

```math
 C_{p,q,\alpha,\beta}=\frac{\Gamma(p)\Gamma(q)\Gamma(1-p-q)}{2\Gamma(1-p)\Gamma(1-q)\Gamma(p+q)} |\alpha-\beta|^{2(p+q-1)}.
```

To verify, write |w-a|^{-2(1-p)}=Gamma(1-p)^(-1) times integral_0^infty t^{-p} exp(-t|w-a|²)dt, similarly u. The Gaussian w-integral is pi/(t+u) times exp[-t u |a-b|²/(t+u)]. Set t+u=r and t/(t+u)=lambda; the radial integral gives Gamma(1-s) [lambda(1-lambda)|a-b|²]^{s-1}; the remaining lambda powers are q-1 and p-1. This yields the formula. No analytic continuation of a divergent integral is used. Therefore

```math
 f'(x)\sim \frac{A^2 C_{p,q,\alpha,\beta}}{s+1}x^s.
```

## 3. Return to N rows and the original flat manifold

The derivative of E_T[f(xT)] is E[T f'(xT)] (positive derivative and local bounds permit differentiation at each x>0). For s>1 the coefficient is multiplied by E T²; for s=1 by E T² at leading logarithmic order; for s<1 by E T^(s+1). These are positive beta moments, with T=1 at N=2. In the logarithmic case the integrated term T² log(1/T) is finite. The asymptotic equivalences pass through the angular average by the local bounds just proved (or uniformity of f'(u)/(u^s) for 0<u<=x as x down to zero, and the brief log correction). The constant from the shared unloaded H and independent wider last column is positive. Thus the derivative is positive and zero at x=0, with exactly the fractional/log/quadratic onset orders specified above.

This resolves the exact flat-manifold response as a useful comparison baseline. It does NOT prove that neighboring covariance/loads with p slightly below 1/2 preserve this derivative. In particular control of the next-order response must allow scales of covariance deficits, loading mismatch and conditioning radius comparable to one another. An ordinary uniform Taylor expansion using four Gaussian derivatives at nearly singular joint residual is not justified. The 2D singular-center integral suggests the right rescaling for such perturbations; finite-radius compact stability and the strict initial response off the flat manifold have already excluded all other counterexample escapes.

## Literature and source attribution

The exact shared-column/unloaded-null reduction and two-dimensional projection subharmonic argument are consistent with project December 14 width-threshold and December 31 strict central-scale work. Wang (arXiv:2611.40994v1) Q6.2/Q6.3 and projection log-subharmonicity are the background. The new calculation is the precise zero-first-derivative flat boundary asymptotic and its constant, not the already-known monotonicity on that exact subclass. The Gamma/Beta evaluation is derived above from standard Gaussian and Gamma integrals (often called the Riesz convolution integral). External priority is not asserted; independent review pending.
