# Extending the continuous two-row determinant-value range with exact Taylor-remainder certificates

2026-12-30 block 3, continuation of [the shifted fractional-power proof](fractional_shift_detvalue.md). Dot autonomous mathematics, internal exact proof/certificate pending human review. The proof deliberately applies an integral representation only to one top subset: the bounded Bernstein test for the complete moment can fail, as demonstrated in the preceding note.

## 1. Continuous exponent intervals, not interpolation from integer checks

For N=r=k=2, fixed c≥0 and a unit wide target, the conditional moment of det(B^TB) times $`(c+\|Z\|^2)^h`$ given the first determinant is nondecreasing for **all real 0<h≤9**. The interval 0<h≤1 was established by a short Bernstein-based argument; the additional consecutive intervals (1,2),...,(8,9) follow from the Taylor-remainder certificates below. At integer endpoints the separate integer certificates apply. By [paired QR and the local row-minor lifting](pairQR_unit_wide_extension.md), this statement also holds for any even first width, arbitrary wide target width, and admissible rows. In particular it supplies a genuinely continuous determinant-value result for arbitrary positive real powers up to 4 in the saturated two-row case, whose full-Gram conditional order fails for all h>0.

For h strictly between integer m and m+1, define the nonnegative remainder function

```math
\phi_m(y)=(-1)^{m+1}\left(e^{-y}-\sum_{j=0}^{m}\frac{(-y)^j}{j!}\right),\quad y\ge0.
```

The following positive integral representation holds for any c≥0:

```math
(c+R)^h=\sum_{j=0}^m\binom hj c^{h-j}R^j
+\frac1{|\Gamma(-h)|}\int_0^\infty e^{-c a}\phi_m(aR)a^{-h-1}\,da .
```

For c>0 differentiate m+1 times in R and use the Gamma integral; the first m derivatives at R=0 agree with the left side, proving the formula. Alternatively apply the usual Taylor-subtracted Laplace integral for fractional powers and expand the shift. For c=0 the polynomial vanishes and the standard Taylor-remainder integral holds by a limit. All coefficients and integrands here are nonnegative. Thus it suffices to prove conditional-value monotonicity on the top Schur subset for the tests phi_m(aR), for every a>0, and the integer powers 0 through m (already certified in [the determinant-value frontier](spectral_and_detvalue_fractional_frontier.md)). The lower j=0 subset is treated directly by [the shifted full-Gram theorem](fractional_shift_detvalue.md), not by the remainder tests. The top-subset measure is positive by its projected Gaussian moment representation; integrating the top comparison using Tonelli is legitimate.

## 2. Exact symbolic reduction for the top subset

Use the two-row GIG determinant-value comparison, with g=abs(det A), Z scalar loading norm squared, eta=rho². Let M(w) denote the Gaussian scalar moment of the readout, with unit residual variance. For m≥1 the function phi_m is nonnegative, increasing and convex; hence M' and M'' are nonnegative. One way to see this is to use the noncentral chi-square Poisson count: differentiating in w is one half of a forward difference in central degrees, which by Gamma integration by parts gives M'_N=E_{N+2}[f'(R)] and M''_N=E_{N+4}[f''(R)]. Thus M+2eta M' is nonnegative increasing, so the perpendicular loading component only contributes a nonnegative derivative as before. For m=0 the earlier explicit exponential calculation supplies the same needed signs.

Write A,B,C for the g derivatives of g² E_g M,M',M'', and D_eta for the derivative of E_g[(1+g²/s)(M+2eta M')]. The normal-aligned top-subset condition is the PSD quadratic determinant

```math
A(D_\eta+4\eta Z C)-4\eta Z B^2\ge0.
```

A>0. Eta=0 is a positive comparison by GIG likelihood-ratio monotonicity; the determinant expression is affine in eta, so check eta=1. Set

```math
t=\frac{a}{1+2a},\quad b=1-2t\in(0,1),\quad
q=\sqrt{1+2tZ}>1,\quad x=g(q-1)>0,\quad z=e^{-x}.
```

When Z=0 the cross terms vanish, and monotonicity follows directly; the limit q=1 in the algebra also causes no difficulty. Divide A,B,C by g to get normalized A',B',C'. For the exponential readout exp(-aR), elementary GIG transforms give the four coefficients

```math
(A',B',C',D_1)=((2-x)e_0,-t(2-x)e_0,t^2(2-x)e_0, b(1-xq)e_0),\qquad e_0=bz/q.
```

For integer powers R^j, the same coefficients are computed exactly from the noncentral moment polynomial (2 degrees of freedom) and the GIG recurrence:

```math
M_j(w)=\sum_{i=0}^j \frac{2^{j-i}j!}{i!}\binom ji w^i,qquad
\mu_{-1}=1/g,\quad\mu_0=1,\quad\mu_{i+1}=(2i+1)\mu_i+g^2\mu_{i-1}.
```

Now take the linear combination defining phi_m(aR) for each coefficient, substitute $`a=t/b`$, $`Z=(q^2-1)/(2t)`$, $`g=x/(q-1)`$, $`t=(1-b)/2`$. The normalized determinant

```math
A'D_1+4gZ(A'C'-B'^2)
```

becomes rational in (b,q,x,z). The cancellations are exact; for the first three orders the denominators are 4b²q², 64b⁴q², 2304b⁶q²; in general the verifier multiplies by the positive factor b^(2m)q² and a positive integer clearing rational coefficients. Each substitution is monomial-wise: the nonnegative exponents of q−1, q+1, t and b are checked. The three leading orders also match independent direct symbolic rational substitution.

## 3. Exact finite certificates of *infinite* series positivity

The numerator P_m(b,q,x,z) is a polynomial, involving z to power at most two. Set q=1+v. Expand in nonnegative powers of v, and convert each coefficient's b-polynomial to the Bernstein basis on the interval b∈[0,1] of its intrinsic degree d:

```math
\sum_{k=0}^d a_k b^k
=\sum_{j=0}^d \beta_j\binom dj b^j(1-b)^{d-j},\qquad
\beta_j=\sum_{k\le j}\frac{\binom jk}{\binom dk}a_k.
```

It remains to check each scalar coefficient S(x,z) after z=exp(−x). Multiply by exp(2x)>0 and expand in x. For a monomial $`c_{a,k}x^a z^k`$ its n-th scaled Taylor coefficient is $`c_{a,k} n^{\underline a}(2-k)^{n-a}`$ for n≥a, and zero otherwise (0⁰=1). This is an exact rational expression.

For n greater than the x-degree, the k=2 terms vanish, and each scaled Taylor coefficient is of form $`2^n A(n)+B(n)`$ with ordinary polynomials A,B. The verifier chooses a finite T strictly greater than the x-degree and proves the following by checking all coefficients in u:

```math
A(T+u)\ge0,\qquad 2^T(1+u)A(T+u)+B(T+u)\ge0\quad(u\ge0).
```

For integer u≥0, $`2^u\ge1+u`$, completing the proof of **all** Taylor coefficients n≥T. It also verifies exactly each coefficient n<T. The function is entire in x after substitution, so nonnegative coefficients imply nonnegative values for all x≥0. This is not a finite truncation in x or a numerical parameter grid. It is a finite algebraic proof with a certified infinite-series tail.

[Exact verifier](../../reproduce/2026-12-30-critical-rows/block3/verify_taylor_remainders.py) and [all coefficient/tail records](../../reproduce/2026-12-30-critical-rows/block3/verify_taylor_remainders.json):

| Remainder order m | Nonzero v/Bernstein coefficient families | Maximum tail threshold | Consequent shifted-power interval |
|---:|---:|---:|---|
| 1 | 27 | 4 | 1<h<2 |
| 2 | 51 | 6 | 2<h<3 |
| 3 | 83 | 7 | 3<h<4 |
| 4 | 123 | 10 | 4<h<5 |
| 5 | 171 | 11 | 5<h<6 |
| 6 | 227 | 14 | 6<h<7 |
| 7 | 291 | 15 | 7<h<8 |
| 8 | 363 | 18 | 8<h<9 |

Every finite scaled Taylor coefficient and every tail-polynomial coefficient used by the verifier is nonnegative rational. Independent [rational evaluations](../../reproduce/2026-12-30-critical-rows/block3/verify_taylor_rational_points.py) match the entire transformed determinant against direct GIG moment/derivative recurrences at 16 exact points (two per m). These algebra checks do not replace the coefficient certificate. The proof handles the continuum of b,q,x, and thus all scalar Laplace variables a>0, loading scales Z≥0 and first determinant values g>0. Combining with the integral in section 1 proves the continuous real-power interval.

## 4. Scope and literature

The Taylor-remainder integral and positive Bernstein basis are classical; the specific rational reduction and coefficientwise exponential-series tail proof for the critical GIG quadratic are the new ingredients of this extension. The prior [Dec 29 integer certificate](../2026-12-29/gap_derivative_finite.md) and today's stronger integer range 7–16 do not by themselves imply any interval between integer exponents. Similarly, the previous bounded-readout full conditional counterexample demonstrates why the integral must be applied only to the top subset, not to the entire conditional moment.

Compare Haoming Wang [arXiv:2611.40994v1](https://arxiv.org/html/2611.40994v1), Questions 6.2/6.3 and §5; this is determinant-value order in a restricted three-block family, not full Gram order. For the positive aggregation over paired QR determinants use Efron's independent-sum theorem (Saumard–Wellner [arXiv:1404.5886](https://arxiv.org/pdf/1404.5886), Thm. 6.1). No exact matching continuous-interval result was found in the limited literature check; no priority or human-review claim.

An all-m induction in the remainder order, and the critical real-exponent range h>9 (apart from integer certificates), remain open in this derivation. The symbolic certificates are finite in m, not a universal sign theorem over all Taylor orders.
