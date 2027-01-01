# Stochastic monotonicity of the scaled Poisson–Beta thinning radius

2027-01-01 second block. This elementary probability lemma may assist the remaining real power comparison. It is an actual stochastic order, not just a comparison of means. It does not by itself settle the conditional determinant inequality or its Euler/elasticity bound.

Let a>=1, lambda>=0, J_x~Poisson(lambda x), and V_x conditional on J_x=j have Beta(a,j) law, with V=1 at j=0. Then simultaneously

```math
 V_x\text{ is stochastically nonincreasing in }x,\qquad Y_x=xV_x\text{ is stochastically nondecreasing in }x.
```

In consequence there is a common-quantile coupling of all x>0 in which V_x decreases, x V_x increases, and x(1-V_x) also increases. The first order follows immediately by coupling the count and Gamma denominator. The second is the substantive part; it is not a pathwise consequence of x times a decreasing fraction. For integer a, interpret xV as the ath order statistic of J_x Poisson points in [0,x] and a-1 auxiliary uniform points in [0,x], with endpoint x when necessary. New event points only enter beyond the previous x, and the fixed auxiliary uniform variates move outwards as x grows, giving a useful discrete proof.

## General real a>=1 proof by density differentiation

At lambda=0 the statement is immediate. For lambda>0 the law of Y_x on [0,x] has atom e^{-lambda x} at x. Its mixture density on 0<y<x, after summing j>=1, is

```math
 g_x(y)=a\lambda e^{-\lambda x}(y/x)^{a-1}{}_1F_1(a+1;2;\lambda(x-y))
      =a\lambda e^{-\lambda y}(y/x)^{a-1}h(\lambda(x-y)),\quad
 h(z)={}_1F_1(1-a;2;-z).
```

The first identity follows from the Beta density; the second from Kummer. The h-function is the normalized noncentral chi-square moment in shape 2 (df4) with exponent a-1>=0 and noncentrality 2z. The Poisson series shows its positive log derivative is nonincreasing: set c_n=(a+1)_n/(2)_n, then h(z)=e^{-z} sum_n c_n z^n/n!, and

```math
 h'(z)/h(z)=(a-1)\,\mathbb E_z[1/(2+n)],
```

where the probability weights are proportional to c_n z^n/n!. These weights are increasing in n in monotone likelihood-ratio order as z increases, so the expectation of 1/(2+n) is nonincreasing. At a=1, h=1 and Y_x=min(x,Exp(lambda)), as expected. For a>1, fix x and differentiate g_x at each y<x:

```math
 \partial_x\log g_x(y)=-(a-1)/x+\lambda h'(\lambda(x-y))/h(\lambda(x-y)).
```

It is nondecreasing in y. Hence the sign of ∂_x g_x(y) has at most one change from negative to positive, allowing zero intervals. By total mass identity ∫_0^x g_x(y)dy=1-e^{-lambda x},

```math
 \int_0^x\partial_x g_x(y)dy=\lambda e^{-\lambda x}-g_x(x^-)
 =(1-a)\lambda e^{-\lambda x}\le0.
```

For any fixed cutoff y<x, the partial integral ∫_0^y ∂_x g_x≤max(0,∫_0^x ∂_x g_x)≤0 because the integrand sign can change only negative to positive. Therefore the distribution function at y is nonincreasing when x>y. When x passes y it jumps down or keeps the same direction (the endpoint atom leaves); for x<y the distribution function is one. This proves stochastic monotonicity globally. Differentiation is justified on compact positive x intervals by the smooth density and y^{a-1} integrable near zero; all expressions finite. Common-quantile coupling follows because Y_x/x is exactly V_x in distribution, so their quantiles scale by x.

The threshold a>=1 is sharp for the universal scaled stochastic order: for 0<a<1 and lambda>0, E Y_x=ax E[1/(a+J_x)] approaches a/lambda from above as x→∞ via expansion a/lambda+a(1-a)/(lambda^2 x)+O(x^{-2}), so cannot be nondecreasing; alternatively the density derivative integral (1-a)lambda e^{-lambda x}>0 implies ∂_x CDF positive for cutoffs just below x (continuity in the cutoff), giving direct failure without asymptotic expansions.

## Relation to current program

In the December 31 scalar-complement Poisson/Beta proof, a=nu+p>1 (N>=2 and p>0), and lambda=||u0||²/2. The lemma supplies a coupling of shared effective squared mean xV and complementary mean x(1-V) that are both nondecreasing, while the fraction V decreases. This removes a potential obstruction when attempting to compare radial responses or normalized Euler elasticity. The original scalar-first monotonicity was already proved without it; we do not present it as new proof of the old theorem. For the full-matrix projected count representation, before any power tilt the analogous Beta first parameter is (N−1)/2, which is >=1 for N>=3; there is also a fixed extra j+1/2 base denominator. The main density proof concerns Beta(a,J); the fixed-shape offset is handled separately by the exact extension below. In particular joint noise dilation comparisons for correlated targets cannot be inferred merely from separate stochastic increase of the two mean amplitudes. Adjacent p<1/2 remains unsolved.

The underlying Poisson/Beta and Kummer identities are standard (December 27/31 notes, and DLMF 13.2). The log-slope order via tilted Poisson likelihood ratios was previously derived in our scalar noncentral moment work. No separate direct matching scaled Poisson–Beta radius theorem was identified in the checked Wishart references (Wang 2611.40994v1 and Zhao 2612.13579v1 do not use this variable); broader probability-literature review needed before a novelty claim. Exact derivative and numerical density checks accompany it as verification of the algebra, not proof by grid.

## Exact extension: arbitrary fixed shape c>=0 in the second Beta parameter

Resolve the proposed fixed offset immediately via Dirichlet associativity. If V_x|J=j~Beta(a,c+j) with a>0,c>=0, write V_x=U W_x with independent U~Beta(a,c) (U=1 if c=0) and W_x|J=j~Beta(a+c,j). This product-Beta identity follows from one independent Gamma(a),Gamma(c),Gamma(j) triple (the ratio internal to the first two is independent of their sum). If a+c>=1, apply the preceding theorem to W_x, multiply by the common independent U, and retain both stochastic orders and the common-quantile coupling. This condition is exact: if A=a+c<1, lambda>0, then

```math
 E[x V_x]=a x E[(A+J_x)^{-1}]=a/\lambda +a(1-A)/(\lambda^2 x)+O(x^{-2}),
```

so it cannot increase to its limiting value a/lambda. The expansion can be verified by the elementary identity E[(A+J_x)^-1]=∫_0^1 t^{A-1} exp[-lambda x(1-t)]dt and Watson expansion at t=1 (the t=0 endpoint contributes exponentially small terms with an integrable power). Thus the fixed-offset condition is a+c>=1, not separately a>=1. In the projected full-matrix representation a=(N-1)/2, c=1/2 so a+c=N/2>=1 for every N>=2, including the difficult N=2 case. After any positive power tilt increasing a, the condition still holds. This repair is rigorous and does not rely on noninteger numbers of Poisson points.
