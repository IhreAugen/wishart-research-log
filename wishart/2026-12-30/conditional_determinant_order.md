# Conditional determinant-value order for Wishart Gram matrices

2026-12-30, block 1. Dot autonomous exploration; internally checked proof, not human-reviewed. This is a separate structural lemma relevant to the difference between conditioning on the full first Gram and conditioning on its determinant. It does not settle the remaining saturated full-Gram Q6.2 problem.

## 1. Statement and general comparison principle

Let $`G\sim W_r(n,\Sigma)`$` be a nonsingular real Wishart matrix with `$`\Sigma\succ0`$`, real degree `$`n>r-1`$`, with density exponential factor `$`\exp[-\mathrm{tr}(\Sigma^{-1}G)/2]`$`. For every `$`0<d<d'`$ there is a coupling of the conditional laws

```math
G_d\sim\mathcal L(G\mid\det G=d),\qquad G_{d'}\sim\mathcal L(G\mid\det G=d')
```

such that $`G_d\preceq G_{d'}`$` almost surely. Use the conditional laws obtained from the continuous log-eigenvalue level-set densities below. Thus any nonnegative measurable Loewner-increasing function `$`F`$` has a nondecreasing conditional expectation in `$`d`$, with extended nonnegative integrals permitted. The coupled difference need not be positive definite. The same eigenvalue conclusion holds for the positive beta-Laguerre density with any beta>0 at admissible shape. A real Wishart of integer sample size n≥r is included at the minimal row count. We make no statement about a determinant-zero conditioning event or singular below-threshold matrices.

**Comparison principle.** Work on parallel hyperplanes $`H_s=\{x\in\mathbb R^r:\sum_i x_i=s\}`$`, with density proportional to `$`e^{-V(x)}`$` relative to induced Euclidean measure. Suppose `$`V`$` is twice continuously differentiable, uniformly strongly convex and has globally bounded Hessian. Write `$`P=I-\mathbf1\mathbf1^T/r`$`. If the drift `$`b=-P\nabla V`$` has `$`\partial_j b_i\ge0`$` for all `$`i\ne j`$`, then the laws on `$`H_s,H_{s'}`$` for `$`s<s'`$ are stochastically ordered in the coordinatewise order. In particular this applies to

```math
V(x)=\sum_i v_i(x_i)+\sum_{i<j}w_{ij}(x_j-x_i)
```

when the one-body functions $`v_i`$` and the pair functions `$`w_{ij}`$` are convex, and the total satisfies the stated regularity and strong convexity. Indeed if `$`a_j=v_j''\ge0`$`, `$`c_{ij}=w_{ij}''\ge0`$`, the Hessian is `$`\mathrm{diag}(a)`$` plus a weighted graph Laplacian. The Laplacian has zero column sums. Hence `$`\partial_j b_i=a_j/r+c_{ij}\ge0`$` for every `$`i\ne j`$. This is a special multivariate conditional-sum monotonicity condition, not a claim that all MTP2/log-concave distributions have Efron's property.

**Proof of principle.** Start processes $`X,Y`$` in `$`H_s,H_{s'}`$` at `$`x_0,y_0=x_0+(s'-s)\mathbf1/r`$. Use one standard r-dimensional Brownian motion and the same projected noise in both:

```math
dX=b(X)dt+\sqrt2 P\,dB,\qquad dY=b(Y)dt+\sqrt2 P\,dB.
```

They stay in the respective hyperplanes exactly. The difference is absolutely continuous and obeys

```math
\dot Z(t)=M(t)Z(t),\qquad
M(t)=\int_0^1 Db(X(t)+uZ(t))du,\qquad Z=Y-X.
```

Every off-diagonal of $`M(t)`$` is nonnegative. A continuous bounded Metzler matrix evolution preserves the nonnegative orthant: add a scalar multiple of the identity large enough to make all entries nonnegative on a compact time interval, then use the convergent Picard series for the transformed linear ODE. Therefore `$`Z(t)\ge0`$` pathwise for every t, despite the singular ambient diffusion matrix. On each hyperplane the same SDE in an orthonormal tangent basis is ordinary full-dimensional overdamped Langevin, with smooth strongly convex restriction of V. Its invariant law is the normalized `$`e^{-V}`$ (integration by parts; zero boundary at infinity from strong convexity). Standard synchronous contraction against a stationary copy on the same hyperplane gives convergence: the derivative of squared distance is at most minus twice the strong convexity constant times the distance squared. Thus both marginals converge to their prescribed Gibbs laws. Their joint laws are tight because their marginals are tight; any weak subsequential limit is a coupling, supported on the closed coordinatewise-order relation. This proves the principle. It does not assume the two different-sum hyperplanes intersect. We use the classical Langevin invariant-law and same-hyperplane contraction argument (see Eberle below), with the new ingredient being the projected drift sign across different sums.

## 2. Log-eigenvalues on a fixed determinant level

Whiten by congruence, $`S=\Sigma^{-1/2}G\Sigma^{-1/2}`$`. First take `$`\Sigma=I`$`, and order its eigenvalues `$`0<\lambda_1<\cdots<\lambda_r`$. Their density is proportional to

```math
e^{-\sum_i\lambda_i/2}\prod_i\lambda_i^{(n-r-1)/2}\prod_{i<j}(\lambda_j-\lambda_i).
```

Set $`y_i=\log\lambda_i`$` and `$`s=\sum_i y_i=\log\det S`$`. Including the Jacobian and using `$`e^{y_j}-e^{y_i}=e^{(y_i+y_j)/2}2\sinh((y_j-y_i)/2)`$`, the linear factor is exactly `$`e^{ns/2}`$. It cancels under conditioning on s. The induced conditional density relative to hyperplane measure is

```math
q_s(y)\propto \mathbf1_{y_1<\cdots<y_r}\exp\left[-\frac12\sum_i e^{y_i}\right]\prod_{i<j}2\sinh((y_j-y_i)/2).
```

The coarea factor of the linear statistic s in y is constant. This gives a positive, finite normalization for every finite s, and determines a version of the conditional eigenvalue law, independent of n. More generally for the ordered beta-Laguerre law $`\prod_i\lambda_i^{a-1}e^{-c\lambda_i}\prod_{i<j}(\lambda_j-\lambda_i)^\beta`$`, `$`a,c,\beta>0`$`, the factor is `$`e^{(a+\beta(r-1)/2)s}`$. The same conditional density has one-body c exp and pair power beta; no row count enters.

The pair log $`h(t)=\log(2\sinh(t/2))`$`, t>0, has `$`h''(t)=-1/[4\sinh^2(t/2)]<0`$`. Thus minus beta times h is convex on the ordered cone. To avoid invoking a singular noncollision diffusion or boundary condition, regularize as follows. For epsilon in (0,1], keep h at `$`t\ge\epsilon`$` and use its second-order Taylor polynomial at epsilon for `$`t\le\epsilon`$`, denoting this `$`h_\epsilon`$`. This is globally concave, twice continuously differentiable, has bounded second derivative for fixed epsilon, and obeys `$`h_\epsilon(t)\le h(\epsilon)`$` for `$`t\le\epsilon`$`. It tends to h at each t>0 and to minus infinity at t≤0. For `$`M\ge1`$` use `$`v_M(t)=ce^t`$` for t≤M and its second-order Taylor polynomial at M for t>M; this is twice continuously differentiable, convex with bounded Hessian. Add `$`\epsilon\sum_i y_i^2/2`$. The potential

```math
V_{\epsilon,M}(y)=\sum_i v_M(y_i)+\epsilon\sum_i y_i^2/2-\beta\sum_{i<j}h_\epsilon(y_j-y_i)
```

satisfies the principle, which therefore compares the regularized densities on any two hyperplanes.

Limit first M→∞ at fixed epsilon. The density is dominated by a Gaussian factor times exp of a linear bound in $`\|y\|`$`, since `$`v_M\ge0`$` and `$`h_\epsilon(t)\le C+|t|/2`$` with C independent of M,epsilon. Then epsilon↓0: on `$`H_s`$`, if `$`m=\max_i y_i`$`, the fixed sum implies `$`\min_i y_i\ge s-(r-1)m`$`; the density is bounded by `$`\exp[-ce^m+C_s(1+|m|)]`$, integrable against the polynomial growth of hyperplane volume. This is a uniform integrable bound and the limiting q_s is nonzero with finite normalization. Thus both marginal limits hold in total variation, and tight subsequences of their order couplings preserve the closed order in the limit. This proves coordinatewise stochastic ordering of ordered logarithms, hence ordered eigenvalues. The case r=1 is deterministic given the log sum.

In the whitened real Wishart, the eigenvector frame is Haar orthogonal (up to irrelevant signs) independently of the ordered eigenvalues; this follows from orthogonal invariance and the spectral Jacobian. Take the same independent Haar orthogonal $`U`$ for the two coupled eigenvalue vectors. Then

```math
U\mathrm{diag}(\lambda'_i-\lambda_i)U^T\succeq0.
```

Under the deterministic congruence by $`\Sigma^{1/2}`$` the determinant scales by det Sigma and Loewner order is preserved. Conditioning `$`\det G=d`$` corresponds to `$`\det S=d/\det\Sigma`$, giving the statement for arbitrary SPD Sigma. We are not comparing the eigenvectors of G in a fixed non-isotropic coordinate system independently of its eigenvalues.

## 3. Two-dimensional exact independent check

For r=2 and beta=1, change variables from ordered eigenvalues to $`d=\lambda_1\lambda_2`$`, `$`T=\lambda_1+\lambda_2`$`. The absolute Jacobian is `$`\lambda_2-\lambda_1`$`, exactly canceling the real Vandermonde. Hence the joint density on `$`T>2\sqrt d`$` is proportional to `$`d^{(n-3)/2}e^{-T/2}`$. This yields

```math
T=2\sqrt d+E,\qquad E\sim\mathrm{Exp}(1/2)\ \text{independent of }d.
```

The two conditional eigenvalues are $`\sqrt d+E/2\pm\frac12\sqrt{E^2+4 E\sqrt d}`$`. Holding E fixed couples both eigenvalues increasingly in d, since with `$`t=\sqrt d`$` the derivatives are `$`1\pm E/\sqrt{E^2+4Et}\ge0`$`. Equivalently their singular values have fixed difference `$`\sqrt E`$. This agrees with the independent 2×2 circular gap model used yesterday; in particular no dependence on n conditional on d.

## 4. Consequences relevant to the existing research

For any nonnegative nondecreasing test $`f(\det G)`$` with `$`0<E f<\infty`$, the weighted matrix law is a Loewner-stochastically larger law than the original one: for any bounded increasing matrix test F, condition on d, use the theorem, then the independent-copy covariance identity for f and the increasing conditional expectation. The same argument compares two determinant tilts when their ratio is nondecreasing. Ordinary association of the Wishart eigenvalues (earlier literature) alone does not give this exact level-set conditional statement. An increasing test under the matrix order cannot be silently replaced with a normalized-shape statistic (e.g. G/tr G).

More generally any regression target moment $`H(S)=E[\prod_j D_j^{p_j}\mid G=S]`$ that is known to be Loewner-increasing has a nondecreasing conditional moment given the first determinant. This uses the existing full-Gram sufficient row thresholds, not a new solution of saturated Q6.2. Conversely the eigenvalue order does **not** imply that H is increasing for arbitrary correlated targets; earlier full-Gram counterexamples still apply, including N=r.

For N≥r+d_max, a stronger affine determinant-value statement follows by conditioning on the singular spectrum and averaging individual left singular-vector radii even with fixed target offsets (separate note). The saturated r=N case remains the important unresolved generalization; the previous one-wide integrated separation works at N=r by a different 2×2 induction. Do not claim that conditioning on all Bartlett diagonal variables gives the same monotonicity.

## 5. Sources / scope

- Haoming Wang, *A subharmonicity principle with applications to product inequalities*, arXiv:2611.40994v1, Q6.2–6.3, Sections 3–5. His problem is about conditional product moments given the full Gram, and successive product separation. The present conditional law of the first Gram given its own determinant is a different ingredient.
- Genest, Ouimet, Richards, *On the Gaussian product inequality conjecture for disjoint principal minors of Wishart random matrices*, arXiv:2311.00202v3, Theorem 3.31 and its proof in Section 4, use MTP2 of the Wishart eigenvalues for ordinary product inequalities. Our conditional-order statement is different; MTP2 of the unconditioned vector is not a proof of it.
- Pellerey and Navarro, *Stochastic monotonicity of dependent variables given their sum*, TEST (2022), DOI:10.1007/s11749-021-00789-5, Prop. 1.1 (Efron's independent-variable theorem), Prop. 2.5 (bivariate TP2/logconcavity), Props. 3.1 and 3.3 (higher-dimensional marginals and Schur-constant special law, respectively). Their hypotheses do not directly give the multivariate log-eigenvalue law here. Projected-drift comparison gives a difference-interaction class, not a proof under arbitrary multivariate logconcavity and TP2. PDF https://d-nb.info/1248457706/34 .
- Andreas Eberle, *Reflection couplings and contraction rates for diffusions*, arXiv:1305.1233v4, pp.1–2, discusses classical synchronous contraction for convex overdamped Langevin and invariant Gibbs density; we use those standard ingredients on each hyperplane, not his reflection coupling result.
- Zhao, *Joint Responses and Induced Wishart Orders*, arXiv:2612.13579v1, §3 deals with cross-covariance rescaling and grouped determinants (different parameter and order). Search 2026-12-30 for Wishart conditioning on determinant/eigenvalue stochastic order and conditional-sum monotonicity did not identify a directly matching full-vector theorem. This is not a priority or novelty certificate.


## 6. Quantitative consequences of the ordered coupling

The coupled log-eigenvalue vectors have fixed sum difference $`s'-s=\log(d'/d)`$ (the whitening determinant cancels). Since every increment is nonnegative, each increment is at most the sum difference. Therefore the same matrix coupling in the theorem obeys the sharper two-sided sandwich

```math
G_d\preceq G_{d'}\preceq (d'/d)G_d.
```

No claim that the second bound is dimension-sharp for d far from zero.

For every full-column-rank deterministic compression E and every PSD matrix M of its compressed size, a stronger determinant statement follows using the *fixed determinant* in the coupling:

```math
1\le \frac{\det(M+E^TG_{d'}E)}{\det(M+E^TG_dE)}\le\frac{d'}{d}.
```

The lower bound is ordinary Loewner monotonicity. For the upper bound with M=0, complete a basis of the range of E to an orthogonal frame and absorb the invertible change of compressed basis into the two identical determinant scale factors. The Schur complement on the orthogonal complement increases under Loewner order: it is the inverse of the corresponding compression of the full inverse, which decreases. The determinant of the total matrix is its compressed determinant times the Schur complement determinant (up to the fixed basis scale); so the compressed ratio cannot exceed the full determinant ratio. For M≥0, apply the path from S=E^TG_dE to T=E^TG_{d'}E using

```math
\mathrm{tr}[(M+S+u(T-S))^{-1}(T-S)]\le
\mathrm{tr}[(S+u(T-S))^{-1}(T-S)],\quad 0\le u\le1,
```

and integrate to compare shifted vs unshifted determinant ratios. The case E full square is included. Equivalently the upper bound follows by Cauchy–Binet, since every nonnegative eigenvalue subset-product ratio for the coupled common Haar eigenbasis is at most the full product ratio.

These inequalities hold **simultaneously for all compressions and shifts under the same coupling**. For instance $`F(G)=\prod_j\det(M_j+E_j^TGE_j)^{p_j}`$ with positive exponents has determinant-level conditional expectation h obeying

```math
0\le\log h(d')-\log h(d)\le (\sum_jp_j)\log(d'/d)
```

whenever h is finite positive. Also the vector of compressed/shifted determinant ratios normalized by the full determinant, with components $`\det(M_j+E_j^T G E_j)/\det G`$, is stochastically **decreasing** given d, even though the unnormalized vector is increasing. In particular covariance with an increasing function of det G has opposite sign for increasing tests of these ratios, whenever integrable. This is not a statement about trace-normalized shapes; nor does it settle multi-block separation with correlated other targets. These quantitative corollaries are algebraic consequences of the conditional Loewner coupling, not independently searched claims.
