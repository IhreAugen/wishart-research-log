# Minimum-row scalar-first Q6.2 with arbitrary real wide target power and unit scalar power

2026-12-31 first research block. Internal analytic proof, independent replay pending human review. This complements the previous unit-wide/arbitrary-scalar-power result and the new both-integer result. Here the wide exponent is arbitrary positive real, not merely integer.

## Theorem

Let N iid centered real Gaussian rows have arbitrary strictly SPD covariance, ordered widths (1,k,1), first scalar X, width-k target B, scalar target Z. For every real q>0 with *unit* Z power,
```math
x\longmapsto E[\det(B^TB)^q\|Z\|^2\mid\|X\|^2=x]
```
is nondecreasing on x>0 for N≥max(k,2). It is strictly increasing unless both target regression loadings on X vanish. This is the minimal admissible count when k≥2. The same comparison holds for a first wide block with concatenated regression loading rank at most one, through its single active compressed scalar Gram; all positive real first exponents admit scalar-first successive separation in the scalar-first model. The corresponding N=k=1 universal order fails for all q>0: two scalar shifts with strongly correlated residuals and opposite loadings give a negative quadratic (or use the one-row conditional quadratic below at x=0).

No assumption of independent residuals between B and Z, or of alignment of their loadings, is used.

## 1. Exact rank-one determinant readout

Regress B=X u^T+E, Z=bX+Y. Whiten B's residual row covariance to identity, standardize scalar residual variance to 1, and absorb the resulting positive constants into the readout. Let c be E-Y residual cross-covariance, η=||c||²<1, L=||u||², γ=c^Tu. At fixed X norm squared x, physical row invariance permits a representative X=√x e_1.

For standard residual B and a rank-one mean with squared Frobenius norm w, the noncentral determinant power moment equals its central determinant power moment K times
```math
f(w)={}_1F_1(-q;N/2;-w/2)
=\frac{E[(\chi^2_N(w))^q]}{E[(\chi^2_N)^q]}.
```
To see this without a full nonsingular joint Wishart assumption: rotate the mean onto matrix entry (1,1), then shift the Gaussian density. Under the probability tilted by det(B^TB)^q, the whitened Gram has Wishart degrees N+2q. The first column therefore has radius² χ²_{N+2q} and uniform orientation in R^N. Its (1,1) entry's even moments are
```math
2^j(N/2+q)_j\,(1/2)_j/(N/2)_j.
```
Expand exp(√w B_11) and multiply by exp(−w/2). Kummer transformation gives the claimed f; equality to the scalar noncentral norm moment follows directly from the Poisson mixture. This holds at N=k.

Now insert e^{-a||Z||²}, a≥0, before computing the determinant moment. Completing the Gaussian square row by row in Z changes the B residual covariance to V_a=I−2a cc^T/(1+2a), mean loading to u_a=u−2a b c/(1+2a), and introduces the factor (1+2a)^(-N/2) exp(−a b²x/(1+2a)). Thus the joint Laplace readout divided by K equals
```math
(1+2a)^{-N/2}\exp\left(-\frac{a b^2x}{1+2a}\right)
\det(V_a)^q f(xu_a^TV_a^{-1}u_a).
```
Differentiate negatively at a=0 (Gaussian moments finite). The desired conditional moment divided by K is exactly
```math
(N+2q\eta+b^2x)f(Lx)+x(4b\gamma-2\gamma^2)f'(Lx).
\qquad (1)
```
This identity includes general oblique u and c. If L=0, it increases linearly with b²x; the vanishing case is constant.

## 2. Scalar log-derivative is decreasing

For any q>0, f'(w)>0 and s(w)=f'(w)/f(w) is strictly decreasing. Here is a direct argument using a Poisson count J of mean w/2. Write f as the normalized mean of the central moment sequence m_j=(N/2+j)_q. The ratio m_{j+1}/m_j=1+q/(N/2+j) strictly decreases in j. Differentiating the Poisson mixture, s is half the weighted expectation of this ratio minus 1, with tilted count weights proportional to m_j (w/2)^j/j!. As w increases the count law increases in likelihood-ratio order, hence the expectation of the strictly decreasing ratio decreases. At w=0, s(0)=q/N. The noncentral moment ODE is
```math
2w f''+(N+w) f'-q f=0.
```
Also T=w s<q for w>0: T'=(q−T)/2−T(N−2+2T)/(2w) and T(0)=0. A first crossing of q is impossible because the field there is strictly negative for N≥2,q>0.

## 3. Full derivative positivity

For L>0 set w=Lx, β=b/√L, δ=γ/√L. Then δ²≤η<1. Define A=f+wf'>0 and B=f'+wf''. The derivative of (1) with respect to w is
```math
(N+2q\eta)f'+\beta^2 A+(4\beta\delta-2\delta^2)B.
```
Completing the square in β bounds it below by
```math
(N+2q\eta)f'-\delta^2(2B+4B^2/A).
```
Put Y=2B/f=q−T−(N−2)s using the ODE. Then
```math
\frac{2B+4B^2/A}{f}=Y\frac{1+T+Y}{1+T}.
```
If Y≤0, this expression is nonpositive. Indeed for q≥1 the second derivative f''≥0 by the Poisson derivative relation and B>0, so Y≤0 can occur only for 0<q<1; in that case T<q and s≤q/N give Y>−(N−2)q/N>−1. If Y>0, log-concavity in w gives
```math
Y=2(s+Ts+ws')\le2s(1+T),\qquad 1+T+Y\le1+q.
```
Consequently 2B+4B²/A≤2(q+1) f'. The minimized derivative is then at least
```math
(N+2q\eta)f'-2\eta(q+1)f'=(N-2\eta)f'>0.
```
The strict inequality uses the actual SPD residual covariance η<1. This proves the entire real q range.

For N=k=1, use (1) at w=0, L>0. With δ≈1 (η=δ²), s(0)=q, A=f(0)=1 and B=f'(0)=q. The minimum derivative approaches (1+2q)q−(2q+4q²)=−q−2q²<0 when δ²→1 (same conclusion for a strictly subunit correlation close to 1). Choose β=−2δ B/A. Continuity gives a strict decrease between positive x values, with strictly SPD residual covariance. Thus the universal threshold for the unit scalar and arbitrary positive wide exponent includes the N=1 exclusion.

## 4. Research relation and next step

For target exponents (q,1) this establishes the exact scalar-first threshold, including noninteger q in every range. It does not claim the same for both q,h independently noninteger. The noncentral determinant exponential tilt identity is a useful route to that remaining case, but naive Bernstein integration of the **whole** conditional moment can fail (the bounded test 1−e^{-a||Z||²} does not always preserve the desired conditional derivative). Retain separate proof logic for the product power rather than mistaking each integral readout for positive.

Compare Haoming Wang, [arXiv:2611.40994v1](https://arxiv.org/html/2611.40994v1), Q6.2/Q6.3 and Lemma 5.4, which gives generic N≥total width−1=k+1 or the two-block case. The earlier Dec 30 project proof for unit wide target uses a different mixed-minor proof and already handles arbitrary positive scalar powers; this is the transposed exponent extension. Genest–Ouimet–Richards [arXiv:2409.14512v1](https://arxiv.org/html/2409.14512v1), Theorem 3.1 addresses ordinary two-minor moments; the two-row conditional regression tilt and derivative estimate here are different. Zhao [arXiv:2612.13579v1](https://arxiv.org/html/2612.13579v1), Corollary 3.1 compares covariance paths not conditioning on first norm. Poisson mixtures and Kummer transformation are classical; Yaming Yu [arXiv:1106.5241](https://arxiv.org/pdf/1106.5241), Section 2 gives mixture normalization. No matching arbitrary-wide/unit-scalar conditional threshold found in the targeted search; not a priority guarantee.

The independent two-row projection and real quadrature replay in verify_scalar_first_unit_scalar.py evaluates the noninteger cases with arbitrary oblique scalar residual loading. The finite integer cases also agree with verify_integer_rankone_scale.py. The analytic proof, not the quadrature, supplies the real-power statement.
