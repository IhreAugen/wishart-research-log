# Nonunit wide powers: saturated obstruction for all positive scalar powers and a sharp projected large-power threshold

2026-12-31 first research block. Dot autonomous mathematics. All mathematical statements below are internal analytic proofs, with separate exact replay. Human review pending. The counterexample conclusions apply to Wang's full-Gram Q6.2, not to Q6.3 or to a determinant-only conditioning order.

## Main conclusions

For ordered widths (N,N,1), N≥2 real iid Gaussian rows, positive real wide exponent p and scalar exponent h, define the conditional target moment
```math
G(S)=\mathbb E[\det(B^TB)^p\|Z\|^{2h}\mid A^TA=S].
```
Strictly SPD row covariances and positive definite S_0≼S_1 with G(S_1)<G(S_0) exist in each of the following cases:

1. **p>(N−2)/2, every h>0.** In particular at two saturated rows (2,2,1), no positive real (p,h) has universal full-Gram monotonicity.
2. **p=(N−2)/2>0 and h>(N−1)(N−2)/2.** This reproduces the previous unit-wide N=4, h>3 boundary, and proves all the other nonunit critical boundaries.
3. **N<2p+3, for every sufficiently large real h** (threshold may depend on N,p). This includes the interval (N−3)/2<p<(N−2)/2, not covered by item 1, and all positive p when N=3 at sufficiently large h. Several exact finite-h witnesses below are strictly inside the interval.

The mechanism is a projected strong-loading derivative, whose scalar score is obtained in closed form for **all real p,h>0**. The score is nonnegative for all w>0 when N≥2p+3. It is also nonnegative in the smaller region 0≤λ=N−2p−2<1 and h(1−λ)≤p(2p+1). Thus N≥2p+3 is necessary and sufficient for *this entire projected local test* to work at every scalar h>0; this is **not** a sufficiency theorem for full-Gram monotonicity. The finite-h complete threshold in the intermediate band remains open.

## 1. Strong-loading limit and exact projected quadratic

Whiten A. Let the first N−1 columns of B have regression means L times the corresponding first A columns. Last B and Z have standardized residual variances and residual correlation ρ, all other residual components standard and independent. At any fixed A Gram S>0 and L→∞, divide the target moment by L^{2p(N−1)}. By determinant multilinearity and Gaussian moment domination, it converges to the p-th power of the Gram volume of the strong columns (without L), times the expectation of the power of the squared normal projection of the last B column times the scalar norm power. Conditional distributions at fixed S can be evaluated at any representative A^TA=S because residuals are invariant under common row rotations.

First take ρ→1 as a *limiting diagnostic*. If the last B and Z normal mean shifts are a t, b t, and Z's perpendicular mean length is √w, the projected expectation is
```math
F(t;w,a,b)=E\big[|X+at|^{2p}((X+bt)^2+\|Y+c\|^2)^h\big],\quad \|c\|^2=w,
```
where X standard real normal and Y independent standard (N−1)-dimensional normal. Let C_p=E|X|^{2p}, d=N+2p>2, and M_ν(w)=E[(χ²_ν(w))^h] for a noncentral chi-square with degrees ν. Then f(w)=F(0;w,a,b)=C_p M_d(w).

Change variables x=X+at in the integral, so the weight |x|^{2p} stays fixed and the relative normal shift is δt=(b−a)t. The normal density contributes exp(atx−a²t²/2). Expanding through t² is legal for every p,h>0,N≥2: the first two weak derivatives of the radial norm power in R^N are locally integrable (the second is bounded in absolute value by a constant times ||y||^{2h−2}), their translations are continuous in local L¹, and the remaining weight is locally bounded and Gaussian integrable. This avoids differentiating |x|^{2p} itself at x=0. The t² coefficient of F divided by C_p is
```math
A a^2+B a\delta+C\delta^2,
\quad
A=\frac12[(2p+1)M_{d+2}-M_d],
\quad B=2(2p+1)M_d',
\quad C=M_{d-2}'+2(2p+1)M_{d-2}''.
```
To obtain these coefficients, the weighted law of X² given density tilt |X|^{2p}/C_p is a central chi-square of degrees 1+2p; adding the independent noncentral perpendicular norm² gives the noncentral chi-square with total d. One extra X² factor changes that degree to d+2 with multiplier 2p+1. The derivatives use the Poisson mixture of the noncentral law:
```math
M_{\nu+2}=M_\nu+2M_\nu',\qquad
M_\nu'=h\,E[(\chi^2_{\nu+2}(w))^{h-1}].
```
A second use gives M'' (all required negative powers are finite because d>2 and h>0). Consequently 2A−B=2p M_d and A−B+C=p M_{d-2}. Writing a=b+z and δ=−z yields the exact, especially simple quadratic:
```math
F(t;w,a,b)=C_p\{M_d(w)+t^2[A b^2+2p M_d(w)bz+pM_{d-2}(w)z^2]+o(t^2)\}.\qquad (1)
```
This formula works even for p≤1/2; a naive second derivative of the absolute power in that range is invalid. The derivation above uses only the smooth normal density and the N-dimensional radial derivative.

Set b=1. Since p M_{d-2}>0, the minimizing a is a=1−M_d/M_{d-2}. The normal coefficient after this first minimization is A−p M_d²/M_{d-2}.

## 2. Allow the conditioning Gram to move and minimize its volume cost

Let S_0=I_N, strong column coordinate set I={1,…,N−1}, and last B loading ε a e_N, scalar Z loading √w e_1+ε b e_N (w>0). Let q=(ℓ/√w,0,…,0,1/ε)^T and S_τ=I+τ q q^T. Its I-minor determinant is 1+τℓ²/w. The perpendicular-to-I Gram Schur complement is κ(τ)=1+τ/(ε²(1+τℓ²/w)). Hence the projected means are ε a√κ and ε b√κ. The total scalar-mean squared norm derivative equals (ℓ+b)², and its normal squared component derivative equals b²; the perpendicular squared shift derivative is ℓ²+2ℓ b. These are exact elementary Gram identities.

At fixed w>0, take ε→0 in the derivative at τ=0 of the normalized, strongly-loaded, ρ=1 conditional moment. The joint even normal shift expansion (1) shows F_t(ε)/(2ε) tends to its t² coefficient. The perpendicular derivative tends to f'(w) (same locally integrable radial derivatives). The volume contributes pℓ² f(w)/w. Thus, for b=1, minimizing also over ℓ gives
```math
\mathcal D(w)=A-\frac{pM_d^2}{M_{d-2}}-\frac{(M_d')^2}{pM_d/w+M_d'},\qquad
\ell=-\frac{M_d'}{pM_d/w+M_d'} .\qquad (2)
```
The limiting derivative is C_p times this value. The denominators are positive for h>0. Define s=M_d'/M_d, x=ws. The contiguous relation M_d=M_{d-2}+2M'_{d-2}, and the standard noncentral moment ODE 2wM''_ν+(ν+w)M'_ν−hM_ν=0 imply
```math
M_{d-2}=\frac{(d-2)M_d+2wM_d'}{d-2+2h}.
```
(The ODE follows from the Poisson-mixture series or the confluent-hypergeometric differential equation.) Using this in (2) gives the exact signed score
```math
\frac{\mathcal D(w)}{M_d(w)}
=\frac{p}{(p+x)(d-2+2x)}\left[s(2p+1+2x)(d-2+2x)-2(h-x)(p+x)\right].\qquad (3)
```

If (3) is strictly negative at any w, take the displayed minimizing a and ℓ. Fix a sufficiently small **positive** ε to preserve the strict negative limiting derivative at τ=0, then take a sufficiently small positive τ to obtain a strict decrease between S_0 and S_τ. Only after fixing these finite points choose ρ strictly below one by continuity of the projected moments (couple Z residual as ρ times the B last residual plus independent scaled normal); and finally choose L sufficiently large finite by the strong-loading limit. Hence an actual centered SPD Gaussian row covariance and a positive rank-one Gram increment are obtained. No differentiability in ρ or L is assumed, and neither a singular covariance nor a zero Gram is used in the actual counterexample.

For w=0 one can instead use the simpler ray S=diag(1,…,1,t²), t>0, with last B and scalar means a t, b t. Equation (1) then applies directly. At t=0 the quadratic determinant in variables a,δ, if written using the second derivative (twice the t² coefficient) normalized by M_d, equals
```math
\frac{4hp(N-2p-2)}{(N+2p)(N+2p+2h-2)}.
```
It is negative for p>(N−2)/2. Choose a fixed negative quadratic direction and two small positive t values with strict decrease, then choose ρ<1 and finite L as above. This proves item 1 for every h>0.

## 3. Critical fourth-order geometry, not merely a fixed normal ray

At p=(N−2)/2, N≥3, the w=0 normal quadratic has a null direction with b=1, a=−h/(N−2). At this direction the derivative at w=0 of its t² coefficient normalized by M_d(0) is
```math
\frac{h(2h+N-2)}{4N(N-2)(N-1)}.
```
One way to verify is to move the perpendicular scalar shift into the Gaussian density and take the c² coefficient, which multiplies the t² integral by (Y_1²−1)/2. The tilted angular fractions of X², Y_1² and the remaining squared coordinates are Dirichlet(p+1/2,1/2,(N-2)/2), independent of the tilted total radius χ²_{N+2p+2h}. Their moments give the displayed expression exactly. This calculation avoids a nonintegrable fourth radial derivative at small h. Also f'(0)/f(0)=h/(N+2p). The last geometry correction of (2) has slope (f'(0)/f(0))²/p. Since the minimizing normal direction at w=0 is null, use of that fixed direction computes the minimized slope by smooth quadratic minimization. Therefore the derivative of the normalized (2) at zero is
```math
\left.\partial_w\frac{\mathcal D(w)}{M_d(w)}\right|_{w=0}
=\frac{h[(N-1)(N-2)-2h]}{4N(N-2)(N-1)^2}.
```
Strict negativity for h>(N−1)(N−2)/2 gives item 2. In contrast, if the perpendicular geometry is not allowed to vary, the t^4 coefficient along the null normal ray with b=1 is
```math
\frac{h(2h+N-2)(2h+3N-6)}{24N(N-2)^2(h+N-3)}>0.
```
The fixed-ray coefficient uses expansion away from the origin and a small-ball remainder O(t^{N+2p+2h})=o(t^4) at the critical p. Its positivity is only a diagnostic, but explains why the earlier fixed-ray Hessian becomes inconclusive at the boundary.

## 4. Positive barrier sectors for the projected test

The exact ODE for x=ws is
```math
x'=\frac{h-x}{2}-\frac{x(d-2+2x)}{2w},\qquad x(0)=0,\quad x'(0)=h/d.
```
For w>0, 0<x<h: s>0 by the Poisson mixture derivative, and a first crossing of x=h is impossible by the strictly negative vector field there. Thus (3) is nonnegative exactly when
```math
w\le g(x):=\frac{x(x+p+1/2)(d-2+2x)}{(h-x)(p+x)}.
```
g increases strictly from 0 to infinity on (0,h). Let $`\bar x(w)=g^{-1}(w)`$. At the barrier the ODE field is (h-x)/(4(x+p+1/2)). The condition for this field to dominate $`\bar x'`$ is g'(x)(h-x)−4(x+p+1/2)≥0. Put λ=d−4p−2=N−2p−2. Multiply by the positive denominator 2(h-x)(p+x)^2; the numerator is the polynomial
```math
\begin{aligned}
P(x)={}&h\lambda p(2p+1)+4p[h\lambda-h+2p^2+p]x\\
&+[2h\lambda-2h+\lambda+20p^2+10p]x^2\\
&+4(4p+1)x^3+4x^4.
\end{aligned}
```
Every coefficient is nonnegative if λ≥1; also if 0≤λ<1 and h(1−λ)≤p(2p+1). The vector field is decreasing in x, so whenever $`x<\bar x`$ their difference has nonnegative derivative. They start at the common 0; no interval of strictly negative difference is possible. This proves the stated projected positive sectors, including the endpoint λ=0 without a singular-initial-condition ambiguity.

This does not prove the original conditional moment nondecreasing: we used strong loadings, perfect residual correlation in the limit, and vanishing normal means. It does give a precise stopping criterion for counterexample searches in this restricted family. The previously established unit-wide full-Gram theorem is stronger for p=1.

## 5. Large h asymptotic: exact failure across the intermediate band

Fix κ>0 and set w=κ²/(2h), h→∞. Under the central tilted density proportional to |X|^{2p}S^h times the Gaussian density, the squared total radius is χ²_{d+2h}, and independent angular direction has density proportional to |U_1|^{2p} on the unit sphere in R^N. Its perpendicular coordinate U=U_2 has density proportional to (1-U²)^{(d-3)/2} on [-1,1]. Let
```math
F(\kappa)=E[e^{\kappa U}],\qquad R(\kappa)=F'(\kappa)/F(\kappa),\qquad u=\kappa R(\kappa).
```
Moving the perpendicular scalar shift into the Gaussian density and using S/(2h)→1 shows s/h→R(κ)/κ and x→u/2. To justify derivative and expectation limits, write the integrand as exp(κ√(S/(2h))U−w/2). The exponential and polynomial factors are uniformly integrable: for any fixed positive ε, κ√z≤ε z+κ²/(4ε), and the moment-generating functions of S/(2h) are uniformly bounded at fixed positive arguments for large h. This also controls the derivative factor √(S/(2h))U/κ−1/(2h). No formal exchange of asymptotic series in h is used.

Divide the bracket of (3) by h. Its limit is
```math
\frac{u(u+2p+1)(u+d-2)-\kappa^2(u+2p)}{\kappa^2}.\qquad (4)
```
As κ→∞, direct endpoint Laplace expansion of the density of U gives
```math
u=\kappa-\frac12(d-1)+\frac{(d-1)(d-3)}{8\kappa}+O(\kappa^{-2}).
```
For completeness substitute y=κ(1-U), set ν=(d−3)/2. The tilted density of y is proportional to exp(−y)y^ν(2−y/κ)^ν on (0,2κ). Expand the last factor to first order on (0,κ); the remaining region is exponentially small (including the integrable endpoint if ν<0). Its mean is ν+1−ν(ν+1)/(2κ)+O(κ^{-2}) using Gamma integrals, giving the expansion above. Substituting into the numerator of (4), the κ³ and κ² terms cancel; the leading remainder is
```math
\frac12(d-4p-3)\kappa+O(1)=\frac12(N-2p-3)\kappa+O(1).
```
If N<2p+3, choose one sufficiently large finite κ making (4) strictly negative; then choose all sufficiently large h so that (3) is strictly negative at w=κ²/(2h). Section 2 embeds this into strictly SPD finite Gaussian counterexamples. This proves item 3 for every real p>0,N≥2, including p<1/2; the contiguous chi-square derivation requires no differentiation of the singular absolute power. Combined with Section 4, this exactly classifies the all-h sign in the projected family. It recovers the unit-power requirement N≥5, but for larger p the required rows in this test grow linearly with 2p.

## 6. Exact witness and source comparison

The companion verify_nonunit_saturation.py derives the zero-mean Hessian, boundary mixed derivative and fixed-ray quartic via exact beta/gamma moments, checks 17 finite rational critical-width cases and 3 fully finite raw Gaussian/Wick SPD examples (N=2 or 3, p=2, h=1 or 2; no limiting covariance). verify_projected_score.py independently expands the weighted moments via the chi-square integer-power recurrence and direct binomial formula, checks all quadratic minimizations and barrier polynomial symbolically, and produces 10 negative exact rational projected scores. Some examples:
- N=3, p=1/10, h=50, w=4/25;
- N=3, p=1/4, h=20, w=9/40;
- N=4, p=3/4, h=50, w=1/4;
- N=5, p=11/10, h=500, w=1/10;
- N=5, p=5/4, h=100, w=9/50;
- N=6, p=7/4, h=200, w=4/25.

The last witnesses use a general strict-limit embedding argument rather than an explicitly optimized finite L, ε, ρ. The scripts record rational signs and reproducible witnesses; their floating decimal summaries are not used for decisions.

Haoming Wang, *A subharmonicity principle with applications to product inequalities*, [arXiv:2611.40994v1](https://arxiv.org/html/2611.40994v1), Questions 6.2/6.3 and Lemmas 4.8/4.9, 5.4: generic rows≥total width−1, conditional moment in the first Gram, not the present sharp saturated nonunit-power obstructions. Guangqian Zhao, *Joint Responses and Induced Wishart Orders*, [arXiv:2612.13579v1](https://arxiv.org/html/2612.13579v1), Corollaries 3.1/3.2: covariance scaling in grouped tests, not the conditioning Gram fixed-covariance problem. The ordinary noncentral Poisson mixture is established (e.g. Ludwig Baringhaus and Rudolf Grübel, [arXiv:2206.10236](https://arxiv.org/abs/2206.10236)); the weighted-shift quadratic, geometry optimization and high-power obstruction are the present derivation. The previous Dec 30 p=1 saturation theorem is a strong independent comparator: the formulas here reproduce N=4 h>3 failure and N≥5 all-h positivity in the projected test. No exact matching nonunit threshold found in the targeted current search; no absolute novelty or journal-ready claim. These counterexamples cannot refute ordinary product inequality or existence of some other splitting order in Q6.3.
