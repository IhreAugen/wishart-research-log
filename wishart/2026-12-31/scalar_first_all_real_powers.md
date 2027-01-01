# Alternate positive-measure proof of scalar-first Q6.2 at the minimum row count

2026-12-31 second Wishart block. Dot autonomous exploration; internal analytic proof and independent replays, pending human review. This is an independent analytic route to the ordered three-block (1,k,1) scalar-first theorem already recorded publicly on December 27 (see the earlier elementary theorem). The continuous thinning derivative here differs from the earlier discrete consecutive-count difference and is useful for higher-rank active-block generalizations. Neither a finite exponent grid nor a covariance subclass is required.

## Theorem

Let N iid centered real Gaussian rows have arbitrary strictly positive definite joint row covariance, partitioned into a first scalar X, a width-k matrix B, and a scalar Z. For every q,h>0 real, let (D_B=\det(B^TB)). Then
```math
x\longmapsto E[D_B^q(\xi+\|Z\|^2)^h\mid\|X\|^2=x],\qquad \xi\ge0,
```
has a continuous nondecreasing version on x>0 whenever N≥max(k,2). It is strictly increasing when at least one regression loading of B,Z on X is nonzero. For k≥2 this is the minimum admissible row count. At N=k=1 and any q,h>0 the unshifted universally nondecreasing assertion fails (see Section 6), hence max(k,2) is sharp for the unshifted question.

In particular this independently recovers the prior answer to Wang's Question 6.2 for this **ordered** family at every prescribed positive real target exponent pair. First scalar separation against any nonnegative increasing function of its squared norm follows by scalar covariance association; the remaining ordinary two-block separation holds by Wang's Lemma 5.2. The same full-Gram conditional result holds for a first wide block with arbitrary admissible width and rank at most one of the concatenated target regression loading (the target mean depends only on an active one-dimensional compressed Gram). It is not a proof for an arbitrary full-rank first wide block.

## 1. Gaussian Laplace tilt and the noncentral determinant factor

Regress B and Z on X. Whiten the B residual row covariance to I_k, standardize Z residual variance to 1, and absorb positive constants (including the shift in the latter scale). Write B=X u^T+E, Z=bX+Y. The residual cross covariance is c=Cov(E_i,Y_i), with η=||c||²<1. Conditional row orthogonal invariance permits evaluating X at √x times the first physical row vector.

If η=0 the residuals B,Z are conditionally independent. The target determinant and scalar moments are separately nondecreasing under their rank-one mean shifts (Anderson for one determinant, noncentral chi-square for scalar), so assume 0<η<1. Decompose
```math
u_\parallel=\frac{c^Tu}{\sqrt\eta},\quad L_\perp=\|u\|^2-u_\parallel^2\ge0,\quad \nu=N/2.
```
Use Laplace variable s≥0, put α=2s/(1+2s) and P=1−αη. The wide residual covariance under scalar exponential tilting exp(−s||Z||²) is I−αcc^T, and its regression loading becomes u−αbc. The scalar Gaussian normalization is (1+2s)^(-ν) exp(−αb²x/2). Define
```math
y=x\frac{(u_\parallel-\alpha b\sqrt\eta)^2}{P},\qquad z=xL_\perp,\qquad
m_{\nu,q}=2^q\frac{\Gamma(\nu+q)}{\Gamma(\nu)}.
```
Let f_{\nu,q}(w)= E[(χ²_{2ν}(w))^q]/m_{\nu,q} = {}_1F_1(-q;\nu;-w/2). The one-rank mean determinant moment is its central moment K_q times f_{\nu,q} of the noncentrality (proved independently in the first block, by determinant tilting the central Gram Wishart and averaging the first column's uniform sphere orientation). Thus the Laplace transform of the target scalar finite measure weighted by D_B^q, normalized by K_q, is exactly
```math
\mathcal L_x(s)=(1+2s)^{-\nu}e^{-\alpha b^2x/2}P^q f_{\nu,q}(y+z).\qquad (1)
```
All formulas use the marginal B Gram with N≥k, not a nonsingular full combined Gram, so they remain valid at N=k.

## 2. Poisson dimension increase and Beta thinning

The noncentral chi-square Poisson mixture gives, by splitting independent Poisson counts for y and z,
```math
f_{\nu,q}(y+z)
=\sum_{j=0}^{\infty}\Pr(J_z=j)\frac{m_{\nu+j,q}}{m_{\nu,q}}f_{\nu+j,q}(y),
\qquad J_z\sim\mathrm{Pois}(z/2).
```
By the elementary Beta moment expansion of {}_1F_1,
```math
f_{\nu+j,q}(y)=E_{V_j}\,f_{\nu,q}(V_j y),\quad
V_j\sim\mathrm{Beta}(\nu,j),\quad V_0=1.
```
The expansion follows from E[V_j^m]=(ν)_m/(ν+j)_m in the entire hypergeometric series; interchange on the compact interval [0,1] is justified by absolute convergence. These identities will reorganize (1), rather than require nonnegative coefficients of a truncated expansion for fractional q.

## 3. Construct the scalar pair measure and prove its V-order

For 0<v≤1 let (G,H) be two real standard N-vectors with iid per-row correlation √η, and let J_{v,x} be independent nonnegative compound Poisson, rate (1−v)b²x/2, jumps χ²_2. It has Laplace transform exp(−α(1−v)b²x/2). Form
```math
U_v=\|G+\sqrt{vx}u_\parallel e_1\|^2,\qquad
T_v=\|H+\sqrt{vx}b e_1\|^2+J_{v,x}.
```
For r any real r>−ν, write μ_{r,v,x} for the positive finite measure on [0,∞) whose integral against a nonnegative test φ is E[U_v^r φ(T_v)]/m_{\nu,r}. Conditioning on scalar Gaussian tilt gives
```math
L_{r,v,x}(s)=\int e^{-s t}\,d\mu_{r,v,x}(t)
=(1+2s)^{-\nu}e^{-\alpha b^2x/2}P^r f_{\nu,r}(v y).\qquad (2)
```
The prefactor combines the scalar Gaussian shift √v and independent compound Poisson remainder. In particular the entire scalar law T_v is unchanged marginally as v changes. All measures used below are finite: q>0 and q−1>−ν for ν≥1. Even q<1 causes no problem with U_v^{q−1} (negative but integrable power of a nondegenerate N-dimensional norm).

We need a stronger conclusion than a scalar Laplace-order comparison. The exact normalized noncentral-moment identity
```math
q f_{\nu,q}(w)-w f'_{\nu,q}(w)=q f_{\nu,q-1}(w)\qquad (3)
```
follows directly from the Poisson mixture. Indeed in central degree ν+j, m_{ν+j,q}=2(ν+j+q−1)m_{ν+j,q−1}. Pulling out the 2j term in the Poisson mean gives w E[m_{ν+1+J,q−1}], and M'_{ν,q}(w)=q M_{ν+1,q−1}(w) by the same mixture. Divide by m_{ν,q}=2(ν+q−1)m_{ν,q−1}. All moments in this identity are finite for q>0, ν≥1. In particular the proof does not differentiate a singular negative power at the origin.

Using (3) in (2) yields
```math
-\partial_v[v^{-q}L_{q,v,x}(s)]=q v^{-q-1} P\,L_{q-1,v,x}(s).
\qquad (4)
```
Crucially P=(1−η)+η/(1+2s) is itself the Laplace transform of the positive measure τ_η=(1−η)δ_0+η Law(χ²_2). Integrate (4) over any interval [v_1,v_2]⊂(0,1]. Uniqueness of Laplace transforms of finite measures gives the exact **positive-measure** identity
```math
v_1^{-q}\mu_{q,v_1,x}-v_2^{-q}\mu_{q,v_2,x}
=\int_{v_1}^{v_2}qv^{-q-1}\,(\tau_\eta*\mu_{q-1,v,x})\,dv\succeq0.
\qquad (5)
```
The integral is a positive finite measure since the total masses are continuous and bounded on this compact v-interval. This is the key repair: comparing Laplace transforms by sign alone would not imply positive-moment comparison, but (4) identifies the entire nonnegative difference measure through (5). Therefore for **any nonnegative Borel test φ** for which the moment is finite, v^{-q}∫φ dμ_{q,v,x} is nonincreasing in v at fixed x.

## 4. Tilt the Beta law, then use the independent Poisson and scalar-circle comparisons

Insert Section 2 into (1) and use (2). The ratio of central moments is (ν+j)_q/(ν)_q. Tilting Beta(ν,j) by v^q exactly changes it to Beta(ν+q,j), with normalization E[V_j^q]=(ν)_q/(ν+j)_q. Thus the original conditional scalar weighted measure is the mixture
```math
\frac1{K_q}E[D_B^q\,\delta_{\|Z\|^2}\mid\|X\|^2=x]
=\sum_{j\ge0}\Pr(J_z=j)E_{W_j}[W_j^{-q}\mu_{q,W_j,x}],
\quad W_j\sim\mathrm{Beta}(\nu+q,j),\quad W_0=1.
\qquad (6)
```
Equality follows from Laplace uniqueness. The total masses are finite; Poisson weights dominate polynomial growth of the gamma ratios. For nonnegative moment tests all further integration is by Tonelli. This also directly verifies that the mixture formula is meaningful when the underlying combined Wishart is singular (N=k).

Set φ(t)=(ξ+t)^h≥0. For each fixed x, the j-th mixture term in (6) is nondecreasing in j: couple W_j=G_a/(G_a+G_j), G_a gamma(ν+q, rate 1), G_j a sum of j independent rate-1 exponentials. This makes W_j nonincreasing in j, and (5) makes the integrand nonincreasing in v.

For each fixed v, the scalar-pair expectation defining μ_{q,v,x} is nondecreasing in x. Couple the extra compound Poisson J_{v,x} to increase with x. At each fixed value of that nonnegative shift, the product of the scalar pair powers has nondecreasing spherical mean as the common loading radius √(v x) increases. A short self-contained reason: physical row orthogonal invariance permits averaging over a circle in a fixed two-dimensional row plane (N≥2). For fixed Gaussian residuals each shifted scalar squared norm is a nonnegative constant plus the squared modulus of an affine holomorphic function of that complex circle coordinate. Its regularized logarithm is subharmonic, so the product of positive powers is subharmonic and the circle mean is nondecreasing in radius. Average over residuals and remove regularization by dominated convergence. This works with the independent compound Poisson extra readout shift, which itself increases, since h>0. Consequently each j-th term increases in x. Finally J_z~Poisson(xL_⊥/2) couples increasingly in x; apply the j-order and x-order together in (6). This proves the claimed scalar-first conditional monotonicity for **all real q,h>0**, including strongly noninteger pairs, nonzero oblique loadings, N=k=2, and arbitrary nonnegative scalar shift.

For strictness when u or b is nonzero, the conditional expectation is a real-analytic function of √x (Gaussian density smoothing of a polynomial-growth function, using the SPD residual covariance) and is even in √x, so real analytic on x>0. It is nonconstant, in fact unbounded: if u≠0 choose a positive probability bounded residual event with nonzero projected leading rank-one column minor of B, so D_B grows proportional to x while the scalar norm stays bounded below or also grows. Such an event exists by N≥k and full support of the residual gaussian. If u=0 and b≠0 the wide determinant stays positive on a bounded residual event and the scalar norm grows. A nonconstant nondecreasing real-analytic function cannot be constant on any open interval, hence increases strictly in values. This does not assert that every derivative is strictly positive at every x.

## 5. Scope and extensions

The proof also admits more general nonnegative scalar readouts φ that are nondecreasing and log-geometrically convex (log φ(e^t) convex nondecreasing, regularized at zeros), with appropriate polynomial integrability. In the scalar-circle step log-subharmonicity then passes through that convex nondecreasing composition. Equation (5) holds even for arbitrary nonnegative Borel readouts; the x-monotonicity step requires the stated radial subharmonic property, so **do not** claim arbitrary increasing scalar readouts from this proof. Arbitrary positive real wide target power q and one scalar positive real exponent h are fully included. Multiple independently correlated scalar target columns, multiple wide targets, arbitrary fixed non-Gaussian residual offsets, or arbitrary-rank first wide block are not included.

Rank-one concatenated loading of a first wider block reduces to dependence on a single compressed squared norm v^T S v. The proved scalar-first monotonicity is in that number, so full Gram Loewner comparison follows there for every admissible N≥max(r,k,2). These are not all arbitrary SPD covariances for r>1.

## 6. Sharp one-row obstruction for every positive real pair of target powers

For N=k=1 let the two scalar target residual covariance be standardized with correlation √λ (0<λ<1). Their product moment as a function of full positive definite covariance C is H(C)=const V^q z^h φ(λ), φ={}_2F_1(-q,-h;ν;λ), ν=1/2 (the known two-scalar formula, also from the tilt derivation in scalar_first_hypergeometric_scale.md). In a rank-one full covariance direction the normalized derivative quadratic at V=z=1 has determinant
```math
D(\lambda)=qh-\lambda(q+h)r-\lambda(1-\lambda)r^2,\qquad r=\phi'/\phi.
```
If q+h>1/2, the Gauss value at λ=1 gives r→qh/(q+h−1/2), so D→qh−(q+h)qh/(q+h−1/2)<0. If q+h≤1/2, φ has a finite positive limit at λ=1 (Gauss's theorem since ν+q+h>0), while φ' diverges: use φ'=(qh/ν){}_2F_1(1−q,1−h;ν+1;λ), Euler transformation, whose positive hypergeometric part and factor (1−λ)^{q+h−1/2} give divergence for q+h<1/2; at equality the zero-balanced positive series diverges logarithmically (Euler Beta integral). Thus D<0 for λ sufficiently close to 1 for every q,h>0. Choose a nonzero direction v with negative quadratic, at such a strictly SPD C. Now add a first scalar X independent in the regression construction Y=Xv^T+residual. For ψ(x)=E[|Y_1|^{2q}|Y_2|^{2h}|X²=x], Gaussian density smoothing gives ψ analytic near zero, and E ψ(s χ²_1)=H(C+s vv^T). Therefore ψ'(0)=D H(C)[vv^T]<0. Two small strictly positive conditioning values give failure of full conditional monotonicity, with strictly SPD original row covariance. This proves necessity of at least two rows when k=1 and shift ξ=0, for every positive real q,h. The first block exponent is immaterial to Q6.2. The earlier local initial-response formula also transfers this scale derivative into a true negative first separation for any prescribed positive first power with sufficiently small nonzero cross covariance, so the universal fixed-order successive separation for three scalar blocks fails at one row (choose the analogous covariance for each candidate first block). This is compatible with ordinary ungrouped Gaussian product inequalities.

## 7. Source attribution, checks and remaining open questions

- Haoming Wang, *A subharmonicity principle with applications to product inequalities*, [arXiv:2611.40994v1](https://arxiv.org/html/2611.40994v1), Questions 6.2 and 6.3; Lemmas 5.2–5.4. Generic real threshold N≥total width−1=k+1; the proof here reaches N=k whenever k≥2, with arbitrary real positive powers. Wang's circle subharmonicity principle is an ingredient; the Poisson/Beta reorganizing measure derivative (5) and its independent j ordering are the new route.
- Genest–Ouimet–Richards [arXiv:2409.14512v1](https://arxiv.org/html/2409.14512v1), Theorem 3.1 for two disjoint principal minors, and Zhao [arXiv:2612.13579v1](https://arxiv.org/html/2612.13579v1), Corollaries 3.1–3.2 and scale-response Eqs. (2.5),(2.7)–(2.9) concern ordinary two-block and covariance path/grouped comparisons, not arbitrary fixed-first sample-Gram conditioning. Scalar hypergeometric identities, Poisson noncentral chi-square mixture, Beta weights, and Laplace uniqueness are classical; see e.g. Yaming Yu [arXiv:1106.5241](https://arxiv.org/pdf/1106.5241) Section 2 for mixture normalization and NIST DLMF [13.4](https://dlmf.nist.gov/13.4) for Kummer integrals.
- Compare [Dec 27 elementary theorem](../2026-12-27/elementary_theorem.md), which already proved the same all-real scalar-first family using consecutive count increments, and the intermediate unit-target / integer-rank-one refinements of Dec 30–31. The new continuous thinning derivative gives an alternate proof with an actual scalar q−1 measure, and is the basis for the higher-rank structured multiscalar theorem in block 3.

Independent audit code in this block checks the Poisson/Beta measure formula (6), derivative identity (4) on a broad continuum of fractional q, including negative q−1 but integrable, and finite exact reductions to the previous integer moments / unit-scalar cases. These numerical and rational checks do not replace the analytic proof. Current targeted external literature search did not find this exact scalar-first threshold outside the prior public Dec 27 project record; no absolute priority claim, and no first-discovery claim for today. Arbitrary all-SPD conditioning with a first wide r>1 and two nonunit target powers remains open; the saturated nonunit counterexamples from the preceding block still apply. Do not interpret this success as solving all of Wang Q6.2.
