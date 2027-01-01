# Unit wide target and arbitrary scalar powers: sharpened Q6.2 thresholds

2026-12-30, block 2 continuation of [unit-unit threshold](unit_wide_unit_scalar_q62.md). Internal proof with exact algebra replay, pending independent human audit.

## Result

Third-block update: [the shifted scalar power theorem](fractional_shift_detvalue.md) retains exactly the same universal full-Gram threshold for arbitrary fixed nonnegative shift. It relies on a direct shifted fractional base and positive integral induction, not reusing the unshifted ODE blindly.

Let the target blocks in Q6.2 be a width-k determinant with exponent 1 and one scalar norm-squared with exponent h>0; the first conditioning block has width r, N≥max(r,k) real Gaussian rows, arbitrary SPD covariance.

- For **every h>0**, the conditional expectation is continuous and Loewner-nondecreasing if N≥k+1, or if r<k=N. The general sufficient row threshold is thus independent of r (except N≥r) and improves the earlier N≥r+k bound.
- The **exact universal saturated threshold** is: for every real h>0, the only excluded triples are r=k=N∈{1,2,3}, and additionally r=k=N=4 if h>3. Thus the four-row saturation works all the way to h=3, but fails for any h>3. For N≥5 all positive real h work. “Excluded” means there exists a strictly SPD covariance violating conditional Loewner monotonicity, not that all such covariances fail.

## 1. General exact subset decomposition

Keep the subset notation of the unit-unit note: $`m=N-j,\ a=\|P_Iu\|^2,\ v=\|P_Iz\|^2,\ z_*=u^TP_Iz,\ w=\|z\|^2`$` for the deterministic mean Schur complement corresponding to a subset I of j of B's first k−1 residual-independent columns; `$`D_I`$ its Gram determinant. Normalize the residual covariance as in that note. Let

```math
M(w)=E\|G+z\|^{2h},\qquad G\sim N(0,I_N),\quad\|z\|^2=w.
```

The same exact scalar Laplace-tilted subset formula proves, by uniqueness of finite measures on the nonnegative scalar squared-norm variable, that the conditional moment is

```math
F(T)=\sum_I c_{j+1}D_I H_I,\qquad
H_I=(m+a)M+(2m\rho^2+4\rho z_*)M'+4\rho^2v M''. \qquad (1)
```

Here the sum weights are the positive falling factorials in the previous note. More explicitly, each bracket is the genuine moment for an auxiliary m-dimensional projected scalar column with mean $`P_Iu`$`, correlated residual with the corresponding m coordinates of the N-dimensional scalar target, plus N−m independent target residual coordinates. Its Laplace transform is exactly the bracket of the previous note times the scalar normalization. Conditional on the full scalar residual G, the projected column has conditional mean `$`P_Iu+\rho P_I G`$` and covariance `$`(1-\rho^2)I_m`$`. Gaussian Stein identities `$`E[G_i \|G+z\|^{2h}]=2z_iM'`$` and `$`E[G_iG_j\|G+z\|^{2h}]=\delta_{ij}(M+2M')+4z_i z_j M''`$ follow by differentiating the smooth Gaussian convolution, not by requiring pointwise smoothness of a fractional power. This proves (1) for all h>0. Laplace equality used as an identity, not an implication from transform order to power order. Equivalently compare the conditional Laplace auxiliary functions explicitly, then integrate the positive scalar measures against x^h.

For rank-one increments relative to the mean Gram, keep the previous notation $`\alpha,\tilde a,\ell,\tilde b=q_z-\ell`$`, with `$`\ell^2\le(w-v)\alpha`$`. Put `$`\eta=\rho^2`$`. The derivative of each summand divided by `$`c_{j+1}D_I>0`$ is

```math
\alpha H+M\tilde a^2+4\rho M'\tilde a(q_z-\ell)+4\eta M''(q_z-\ell)^2+H_w q_z^2 .
```

Here $`H_w`$` differentiates (1) holding a,v,z_* fixed. Completing the square in `$`\tilde a`$ leaves the sufficient condition

```math
K\left(\frac1{H_w}+\frac{w-v}{H}\right)\le1,\qquad
K=4\eta[(M')^2/M-M'']\ge0, \qquad (2)
```

provided H,H_w>0. Indeed $`\ell^2/(w-v)\le\alpha`$` and the weighted Cauchy inequality for `$`(q_z-\ell)^2`$` give (2). If w=v then ell=0 and the second fraction term is zero. Conditions with `$`\eta=0`$ are immediate. The condition is only sufficient if some of the rank-one directions are restricted by the loading rank; that restriction causes no problem below.

## 2. Scalar response quantities

Set $`s=M'/M>0,\ r_0=M''/M',\ A=s-r_0,\ B=1+2r_0,\ T=N+wB`$`. (Use r_0 to avoid confusing it with the first block width r.) The earlier Poisson-mixture proof in [December 27 scalar proof](../2026-12-27/wide_first_extension.md) gives `$`s'=-s A\le0`$`, so A≥0; also `$`r_0\ge-1/2`$` and B>0. For clarity, the ordinary central Poisson mixture underlying M uses positive weights `$`(N/2+h)_j/(N/2)_j`$`, and its likelihood-ratio count order makes `$`M'/M`$ decreasing for any h>0. The ODE for the noncentral squared-norm moment and its derivative give

```math
h=T s,\qquad T A=B+2w r_0' . \qquad (3)
```

At w=0, $`s=h/N`$`, `$`r_0=(h-1)/(N+2)`$` and `$`A/B=1/N`$.

The nonnegative Gram constraint implies $`z_*^2\le av`$`. Completing the squares in `$`\sqrt a`$ in (1) and in its w derivative gives two key bounds:

```math
\frac{H}{M}\ge m(1+2\eta s)-4\eta v s A,\qquad
\frac{H_w}{M'}\ge m(1+2\eta r_0)+4\eta v r_0'. \qquad (4)
```

The second uses $`M'''/M'-(M''/M')^2=r_0'`$. These lower bounds hold even when the two worst mean directions differ, so using them simultaneously is conservative.

### Case h>1 and m≥2

$`M'`$` is a positive constant times the noncentral chi-square moment of exponent h−1 with N+2 rows; its log slope `$`r_0\ge0`$` is nonincreasing by the same positive-power Poisson likelihood-ratio argument, so `$`r_0'\le0`$`. Write `$`\xi=A/B`$`, `$`\theta=v/w\in[0,1]`$` (take 0 if w=0), `$`u_0=wA`$`, `$`v_0=N\xi`$`. From (3) we have `$`T\xi=u_0+v_0\le1`$. All quantities are nonnegative. From (4),

```math
H/M\ge 2+4\eta s(1-\theta u_0)>0,
```


```math
H_w/M'\ge m(1+2\eta r_0)+2\eta\theta(T A-B)
\ge2\eta B[(1-\theta)+\theta(u_0+v_0)]>0 .
```

For the last step divide by eta≤1 and use m≥2. Trivial limiting cases follow by continuity; for finite w/h the Poisson ratio makes A>0. Consequently

```math
\frac{K}{H_w}
\le \frac{2\xi}{1-\theta+\theta(u_0+v_0)}
\le \frac{v_0}{1-\theta+\theta(u_0+v_0)}
\le 1-u_0,
```

since N≥2, and the fraction in v_0 is nondecreasing on 0≤v_0≤1−u_0. Also

```math
\frac{K(w-v)}{H}
\le \frac{u_0(1-\theta)}{1-\theta u_0}\le u_0 .
```

Their sum is at most one. Thus (2) holds for any positive h>1 with m≥2, no restriction on correlation or loading directions in this regime.

### Case 0<h≤1 and Nm≥4, N≥2

For h<1, the derivative $`M'`$` is a positive multiple of the Laplace transform of a Beta(1−h,N/2+h) variable at w/2 (the Kummer integral). Thus `$`r_0\le0`$` and `$`r_0'\ge0`$`; h=1 gives r_0=r_0'=0. Beta integration by parts gives `$`-w r_0\le1-h`$` (its second shape N/2+h>1, so no boundary term), and (3) gives `$`w s\le h`$` since `$`T\ge w+N-2(1-h)\ge w`$`. Hence `$`u_0=wA\le1`$`, `$`s\le h/N\le1/N`$` and B≤1. Define `$`\xi=A/B`$`. Since `$`s'=-s A\le0`$` and `$`r_0'\ge0`$,

```math
\xi'\le -s A/B=-s\xi,\qquad
\xi(0)=1/N .
```

In particular s and xi are nonincreasing. The lower bounds (4) give strict positive H_w and H: use $`1+2\eta r_0>0`$` for the former, and `$`4s u_0\le4/N\le m`$ for the latter. They also give

```math
\frac{K}{H_w}\le\frac{4\xi}{m},\qquad
\frac{K(w-v)}{H}\le
\frac{4\eta s u_0(1-\theta)}{m(1+2\eta s)-4\eta s\theta u_0}
\le \frac{4s u_0}{m(1+2s)}\le\frac{4 w s A}{m}.
```

The theta-dependent fraction is largest at theta=0 because $`4\eta s u_0\le m(1+2\eta s)`$; then maximize eta at 1. On the other hand,

```math
1-\frac{4\xi(w)}{m}\ge\frac4m\int_0^w s(t)\xi(t)dt
\ge \frac{4w s A}{mB}\ge \frac{4w s A}{m}.
```

The first inequality uses Nm≥4 and the differential bound. This proves (2). At w=0 all estimates hold as limits (the ratio theta is unnecessary when w-v=0).


### Case h>1 and m=1: exact barrier for N≥5 or N=4, h≤3

All quantities below are evaluated for finite w. Let $`C=1+2s`$. Divide the two bounds (4) by eta and use eta≤1. Thus the worst sufficient score in (2) is bounded by

```math
\frac{4A}{B+4v r_0'}+\frac{4sA(w-v)}{C-4sAv}.
```

When both denominators are positive, this score is ≤1 if and only if

```math
(B+4v r_0')(C-4sAw)-4A(C-4sAv)\ge0. \qquad (5)
```

The left side is **affine in v**, so only v=0,w matter. Put $`t=wB`$`, `$`\xi=A/B`$`, `$`T=N+t`$. The endpoint inequalities become

```math
L(t):=\frac1{2(T-2)}\le\xi(t)\le U(t):=\frac{T+2h}{4(T+2h+ht)}. \qquad (6)
```

Indeed v=w gives $`B+4w r_0'=2TA-B\ge4A`$`, and v=0 is `$`4A/B+4sAw/C\le1`$`. The latter ensures `$`C-4sAw>0`$` (strict because A>0), while the former guarantees `$`B+4w r_0'>0`$. Linearity gives all the intervening positive denominators. Therefore these endpoints suffice.

Equations (3), $`s'=-sA`$`, and `$`B=C/(1+2\xi)`$` give `$`dt/dw=B T\xi>0`$ and the exact scalar ODE

```math
\frac{d\xi}{dt}=f(t,\xi):=(1+2\xi)\left[\frac{1-T\xi}{2tT\xi}-\frac h{T(T+2h)}\right],\quad \xi(0)=1/N. \qquad (7)
```

Here t goes from zero to infinity since B≥1 for h>1. For N≥4, $`L(0)\le1/N\le U(0)`$, with equality at N=4. For t>0,

```math
f(t,L)=(1+2L)\left[\frac{T-4}{2tT}-\frac h{T(T+2h)}\right]\ge0>L'.
```

The upper-barrier residual can be written

```math
U'-f(t,U)=\frac{P(N,h,t)}{4tT(T+2h)(T+ht+2h)^2}.
```

For N=5+z, write $`P=\sum_{j=0}^4p_j t^j`$; explicit coefficients are

```math
\begin{aligned}
p_4&=2h^2+5h+3,\\
p_3&=(4z+20)h^2+(14z+62)h+12z+48,\\
p_2&=4zh^3+(2z^2+36z+62)h^2+(13z^2+132z+263)h+18z^2+144z+270,\\
p_1&=16zh^3+(16z^2+128z+96)h^2+(4z^3+88z^2+436z+480)h\\
&\qquad+12z^3+144z^2+540z+600,\\
p_0&=(24z+24)h^3+(36z^2+216z+180)h^2+(18z^3+198z^2+630z+450)h\\
&\qquad+3z^4+48z^3+270z^2+600z+375.
\end{aligned}
```

All 45 nonzero coefficients in (z,h,t) are strictly positive (minimum 2; exact algebra replay in the accompanying script). For N=4,

```math
P=t(t+4)\big[4(3-h)(h+2)^2+(8h^2+28h+24)t+(2h^2+5h+3)t^2\big].
```

This is nonnegative for 1<h≤3. These residual checks are algebraic, not floating-point integration.

The initial endpoint equality at N=4 causes no singular-ODE ambiguity: for each t>0,

```math
\partial_x f(t,x)=-\frac1{2tT x^2}-\frac1t-\frac{2h}{T(T+2h)}<0.
```

On any interval where $`\xi>U`$`, the difference has strictly negative derivative, incompatible with either zero left endpoint or the nonpositive limiting difference at t=0. The same argument for `$`L-\xi`$ rules out crossing below L. This proves (6), hence (5) and (2), for the claimed range.

## 3. From subset conditions to the row threshold

N≥k+1 ensures m≥2 and N≥2, so all subsets satisfy these results for h>0. When r<k=N, any subset with m=1 is either identically rank-deficient, or r=j=k−1 and its span contains both mean columns u,z. In the latter case a=v=z_*=0 identically on the conditioning Gram cone. Its H=m(M+2η M') increases in w because $`M'(1+2ηr_0)>0`$. All remaining subsets have m≥2. For 0<h≤1 and N=k≥4, even m=1 satisfies Nm≥4. For h>1 the new m=1 barrier gives N≥5 or N=4 and h≤3. Sum the subset derivatives (identically zero rank-deficient terms omitted). Any PSD increment of the conditioning Gram decomposes into rank-one increments, so Q6.2 follows with its full positive definite cone and continuous version.

The positive cases also give **strictness exactly on nonzero loading increments**. For the nontrivial subsets above, the upper bound on the sufficient score can always be taken at eta=1; in (4) divide each lower bound by eta, so each denominator increases strictly when eta decreases below 1 due to the positive m/eta term. Since A>0 for h>0 and finite w, the first quotient of (2) is strictly improved at 0<eta<1. The correlation is strictly subunit by the SPD residual covariance. Thus the actual score in (2) is strictly less than one. If eta=0 then K=0 and the derivative is a sum of nonnegative squares with strictly positive coefficients. In either case the summand derivative is strictly positive whenever one of q_I,q_u,q_z is nonzero: the completed-square derivative is bounded below by a positive multiple of $`\alpha H+H_w q_z^2`$` plus the remaining square; if alpha=q_z=0 then ell=0, and the derivative is `$`M\tilde a^2`$` with `$`\tilde a=q_u`$`. In the exceptional rank-reduced top-subset argument, the same strictness follows directly from monotonicity of `$`D_I`$` and `$`M+2\eta M'`$ along the restricted conditioning path. For any nonzero rank-one mean-Gram increment, either its final two components are nonzero (use I empty), or a preceding loading column has nonzero increment (use its singleton I, of positive rank). The sum is then strictly increased. Decompose a general PSD increment of S into rank-one increments to conclude strictness if and only if its induced increment of the augmented mean Gram is nonzero. Zero induced increment leaves the regression mean Gram, hence the entire conditional moment, unchanged. This statement concerns the universally positive parameter cases only.


## 4. Counterexample for every h>0 at N=r=k=1,2,3

Use the same limiting projected last column construction as the unit-unit note: the first k−1 B columns have mean L times the corresponding conditioning columns and independent standard residuals. The last B column and Z have means $`a t e_N,b t e_N`$ respectively and standardized residual correlation rho; condition first Gram diag(1,…,1,t²). Divide the target determinant by L^(2(k−1)) and take L→∞. The limiting conditional function is

```math
E[(X+a t)^2\|Y+b t e_N\|^{2h}],
```

with Y standard N-dimensional Gaussian and $`\mathrm{Cov}(X,Y_N)=\rho`$`. This is analytic in the shift near zero by Gaussian convolution for |rho|<1. Its t² coefficient divided by `$`M(0)`$ is the quadratic form in (a,b)

```math
a^2+\frac{4\rho h}{N}ab+
\frac hN\left[1+\frac{6\rho^2(h-1)}{N+2}\right]b^2 .
```

Derive it directly from (1) for the auxiliary m=1 model, using the central derivative ratios above. At rho=1 the determinant of this 2×2 coefficient matrix is

```math
\frac{h(N-4)(N+2h)}{N^2(N+2)}<0
```

for N=1,2,3 and every h>0. Therefore for some rho strictly below 1 a fixed finite direction a,b has negative coefficient (take b=1 and a=−2rho h/N). Choose two sufficiently small positive t² values with strict decrease in the limiting analytic function. At these fixed points the actual normalized conditional moments converge by Gaussian polynomial-moment domination, even for fractional h, so sufficiently large finite L gives the same strict decrease. This uses no singular original covariance; the residual pair and all other independent residuals remain SPD. For h=1 explicit rational examples and exact raw replay are in the unit-unit note.


## 5. Sharp failure at N=r=k=4, h>3

The m=1 sufficient score at a=v=z_*=0, eta=1, w≥0 is

```math
J(w)=4A/B+4sAw/C.
```

Using central derivative ratios $`s(0)=h/4`$`, `$`r_0(0)=(h-1)/6`$`, `$`r_0'(0)=r_0(0)[(h-2)/8-r_0(0)]`$, one obtains exactly

```math
J(0)=1,\qquad J'(0)=(h-3)/24.
```

Thus for every fixed h>3 there is a small w>0 where J>1. By continuity choose eta=rho² strictly below one retaining J>1 (at eta=1 this was only a limiting calculation). At a=v=z_*=0 fix a nonzero $`\tilde b=q_z-\ell`$` normalized to 1. For the auxiliary m=1 derivative, minimize the squared term over `$`\tilde a`$` and minimize the remaining positive quadratic `$`H\ell^2/w+H_w q_z^2`$` subject to `$`q_z-\ell=1`$`. The minimum is `$`1/(1/H_w+w/H)-K<0`$`. This demonstrates a genuine negative rank-one derivative when the bound `$`\alpha=\ell^2/w`$ is attained, not merely the loss of a sufficient condition.

Embed in the full saturated conditional problem as follows. The first block has identity covariance and condition on its Gram $`S_0=I_4`$`. Choose deterministic loadings for the first three B columns `$`L e_1,L e_2,L e_3`$`, the last B column `$`\epsilon e_4`$`, and the scalar `$`\sqrt w e_1+\epsilon e_4/\tilde a`$`. B has independent standardized residual columns, Z standard residual correlated only with B's last column by rho. This is strictly SPD for finite L, epsilon>0, |rho|<1. Choose first-Gram increment direction `$`q=(\ell/\sqrt w,0,0,\tilde a/\epsilon)^T`$`. For the top subset I={1,2,3}, the normalized derivative has `$`\alpha=\ell^2/w`$`, projected directional components `$`\tilde a,\tilde b=1`$`, and total scalar direction `$`q_z=\ell+1`$. As epsilon tends to zero, its a,v,z_* tend to zero and scalar total norm tends to w. Its derivative tends to the strict negative value above. Fix sufficiently small *positive* epsilon, then take L large: the derivative from the top subset has weight L^6, whereas lower subsets have weights at most L^4, and their normalized derivative is independent of L. Hence the full derivative is negative at S0. A sufficiently small positive rank-one increment gives strict failure on the positive definite conditioning cone. This argument allows any real h>3.

For h=4 an explicit finite rational instance is provided in [verify_arbitrary_scalar_threshold.py](../../reproduce/2026-12-30-critical-rows/block2/verify_arbitrary_scalar_threshold.py): use L=100, epsilon=1/1000, sqrt(w)=2/5, tilde a=−37/20, ell=−9/100, rho=999/1000, and increment $`S_1=I_4+10^{-12}qq^T`$` with `$`q=(-9/40,0,0,-1850)^T`$. The exact difference of the conditional moments is strictly negative; normalized by L^6 times the step it is approximately −5.26265. The script evaluates the complete Schur subset formula using exact noncentral chi-square moment polynomials, not only the limiting subset. The JSON retains the exact rational difference.

## 6. Scope and literature

This extends the exact unit-unit result to a full real-power range, not just integer-power screening. The scalar ODE, Poisson ratio monotonicity and Beta integral ingredients are from the 2026-12-27 scalar unit-target line, adapted to the new Schur subset identity and derivative bounds. Wang arXiv:2611.40994v1 Q6.2, Lemma 5.4 and its subharmonic row argument give the generic bound N≥total width−1; the present width-only threshold and fractional-power saturation result are more specialized. The new upper-barrier and counterexample arguments resolve the entire real-power saturation endpoint for the unit-wide, one-scalar target family. They do not settle Q6.2 for a nonunit wide target, multiple scalar targets, or general Q6.3. Zhao arXiv:2612.13579v1 §3 concerns grouped covariance scaling and does not imply this conditional noncentral Gram order. The literature comparison does not certify novelty.
