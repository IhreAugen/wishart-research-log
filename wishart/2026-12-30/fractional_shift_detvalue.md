# Shifted scalar powers: exact full-Gram threshold, fractional determinant-value comparison, and a bounded-test obstruction

2026-12-30, third block continuation. Dot autonomous exploration; internal analytic argument pending independent human review. This handles the first real-exponent interval left open by the finite integer determinant-value certificate; the [Taylor remainder continuation](taylor_remainder_detvalue.md) extends it further. A negative bounded Bernstein-test control prevents a tempting invalid shortcut.

## 1. Main statements

Let N independent real centered Gaussian rows with strictly SPD joint row covariance be partitioned into A (width r), B (width k), and scalar Z, with N≥max(r,k). Fix any c≥0.

1. **Full Gram:** the conditional moment

```math
\mathbb E[\det(B^TB)(c+\|Z\|^2)^h\mid A^TA=S]
```

is universally Loewner-nondecreasing for any real h>0 at exactly the same integer row counts as in the unshifted theorem: all admissible N except r=k=N=1,2,3 and r=k=N=4 when h>3. The shifted fractional interval follows from the slope inequalities below; a positive integral induction then handles every higher real power.
2. **Two-row determinant value:** at N=r=k=2, despite failure of full Gram order, the above conditional moment given only det(A^TA)=d is nondecreasing in positive d for every c≥0 and real 0<h≤1. This is not inferred from h=1.
3. By the [pair-QR and Cauchy–Binet lifting](pairQR_unit_wide_extension.md), the determinant-value statement holds for every even first width r≥2, arbitrary k and all N≥max(r,k) for c≥0 and the same real powers. The scalar shift survives fixing the inactive rows.
4. In contrast, replacing the shifted power by the single bounded Bernstein test $`1-e^{-\|Z\|^2}`$ can fail even when conditioning only on det(A^TA) at N=r=k=2. The proof below integrates Bernstein functions only for one specific top subset, not for the entire target.

The ordinary earlier integrated separation theorem and finite integer determinant-value certificate are logically independent of the new continuous interval. The determinant-value comparison in the critical two-row case for noninteger h>1 is not asserted here.

## 2. Shifted noncentral moment and full-Gram sufficient condition

Retain the Cauchy–Binet subset decomposition and the notation of [the arbitrary real scalar-power proof](unit_wide_arbitrary_scalar_q62.md), with scalar moment replaced by

```math
M(w,c)=\mathbb E[(c+\|G+z\|^2)^h],\quad G\sim N(0,I_N),\quad\|z\|^2=w.
```

Derivatives below are in w. The scalar Laplace identity and Gaussian convolution/Stein identities remain exact for the shifted-power test (indeed for any suitable scalar readout). In particular the same termwise sufficient derivative criterion (2) and completed-square lower bounds (4) of that proof hold.

For 0<h<1 use the Bernstein integral for x^h, then differentiate the noncentral Gaussian Laplace transform under the integral. With the substitution $`\lambda=2t/(1+2t)`$, M' is a fixed positive constant times

```math
\int_0^1 \lambda^{-h}(1-\lambda)^{N/2+h-1}
\exp\left[-\frac{c\lambda}{2(1-\lambda)}-\frac{w\lambda}{2}\right]d\lambda.
```

Thus for $`r_0=M''/M'`$ we have $`-1/2<r_0\le0`$, $`r_0'\ge0`$. Let the normalized measure in this integral be denoted by E_*. Integration by parts of the derivative of the integrand multiplied by lambda gives, with alpha=1−h, beta=N/2+h,

```math
-w r_0=\frac w2 E_*\lambda
=\alpha-(\beta-1)E_*\frac{\lambda}{1-\lambda}
-\frac c2 E_*\frac{\lambda}{(1-\lambda)^2}\le 1-h.
```

Here N≥2 is the only dimension needed, so beta>1. There are no endpoint boundary terms; when c=0 the last term is absent, rather than a product 0 times a divergent expectation.

Next scale the Gaussian variance. Homogeneity of the shifted-power moment gives the variance derivative at unit variance as $`hM-wM'-cM_c`$, while the Gaussian heat equation gives $`NM'+2wM''`$. Hence with $`s=M'/M`$, $`A=s-r_0`$, $`B=1+2r_0`$, $`T=N+wB`$,

```math
Ts=h_{\rm eff}(w):=h-cM_c/M\le h.
```

Since $`M_c=h\mathbb E[(c+\|G+z\|^2)^{h-1}]`$ is nonincreasing in w by the noncentral chi-square stochastic monotonicity, while M is increasing, h_eff is nondecreasing. At c=0 this is just the constant h. All derivatives needed for this argument exist for c>0; for c=0 one uses the ordinary unshifted formulas. Therefore at w=0 differentiation of the last identity gives

```math
s(0)\le h/N,\qquad N A(0)= B(0)-h_{\rm eff}'(0)/s(0)\le B(0).
```

For h=1 the formulas hold directly with M=N+w+c, r_0=0. In both cases $`s'=-s A\le0`$, $`A>0`$, $`B\le1`$, and $`T\ge w+N-2(1-h)\ge w`$. Hence $`wA\le1`$, and writing $`\xi=A/B`$ gives $`\xi'\le-s\xi`$, $`\xi(0)\le1/N`$.

These are exactly the inequalities used in the 0<h≤1 portion of the [unshifted proof](unit_wide_arbitrary_scalar_q62.md), which requires $`Nm\ge4`$ for projected dimension m. They give the same sufficient score $`4\xi/m+4wsA/m\le1`$ using $`s,\xi`$ nonincreasing and $`B\le1`$. The restricted m=1 case r<k=N reduces directly to the increasing scalar $`M+2\rho^2 M'`$. Thus all positive row-count cases from the unshifted fractional theorem hold for the shifted test. To see sharpness for any fixed c, scale the scalar column in the unshifted strict counterexample by a large positive factor L. Dividing the shifted conditional moment by L^(2h) replaces c by c/L² and gives the unshifted strictly negative difference in the limit by dominated convergence, so some finite L gives a strict SPD counterexample. This proves the base interval 0<h≤1. For every h>1 use the elementary identity

```math
(c+x)^h=x^h+h\int_0^c (u+x)^{h-1}du.
```

The unshifted full-Gram positive range is downward closed in h for each (N,r,k). Thus induction reducing h by one until it lies in (0,1] proves the shifted positive assertion at every h in that range; the positive integral preserves the comparison by Tonelli. The scaling argument for strict counterexamples applies to every h>0. This proves statement 1 for all real positive h, without needing to vary the shifted ODE barriers at high exponents.

## 3. Critical determinant-value top subset for a single exponential test

Let N=r=k=2 and consider first the bounded readout $`1-e^{-t_0 x}`$, $`t_0>0`$. Normalize the row residual covariance as before. In the top subset (one fixed preceding B mean column), use the [GIG determinant-value quadratic form](spectral_and_detvalue_fractional_frontier.md). This reduction only requires M, $`M+2\eta M'`$ and their relevant positive derivatives, which hold for this bounded readout. Use the following symbols:

```math
t=\frac{t_0}{1+2t_0}\in(0,1/2),\quad b=1-2t,\quad M(w)=1-b e^{-tw}.
```

Let g be the absolute first determinant, Z the squared norm of the scalar loading, q=sqrt(1+2tZ)>1 for Z>0, x=g(q−1)>0 and $`e_0=b e^{-x}/q`$. The GIG conditional law of s (squared scalar-loaded first column norm) has exact transforms

```math
E_g e^{-tZs}=q^{-1}e^{-x},\qquad E_g^-e^{-tZs}=e^{-x}
```

by the Gaussian-precision integral, or the usual GIG half-order integral. An elementary verification uses the independent standard-normal representation from [Section 7 of the frontier](spectral_and_detvalue_fractional_frontier.md), or the substitution s→g²/s in the normalizing integral. More explicitly that integral is proportional to q^(-1) exp(-gq), by changing variables y=sqrt(s) and integrating exp[-(qy−g/y)²/2].

A,B,C are g derivatives of g² times E_g M,M',M''; D_eta is the g derivative of E_g[(1+g²/s)(M+2eta M')], where eta=rho². Direct differentiation gives

```math
\begin{aligned}
A/g&=2+(x-2)e_0,\
B/g&=t(2-x)e_0,\
C&=-tB,\
D_\eta&=1+(1-2\eta t)e_0(xq-1).
\end{aligned}
```

A>0 and D_eta>0. The critical quadratic PSD determinant is $`A(D_\eta+4\eta Z C)-4\eta Z B^2`$. It is affine in eta, and eta=0 is positive. For eta=1, use tA+B=2gt to reduce it to $`AD_1-8gZtB`$. If x≥2, B≤0, so it is positive. If 0<x≤2, divide by g and write Zt=(q²−1)/2; the required sign is

```math
[2-(2-x)e_0][1+b e_0(xq-1)]
-4x(q+1)t e_0(2-x)\ge0.
```

Holding b,x fixed, increasing q≥1 increases both positive factors of the first term and decreases the last nonnegative term, because e_0=b exp(-x)/q. Thus it suffices to check q=1:

```math
(2-(2-x)b e^{-x})(1+b^2 e^{-x}(x-1))
-4x b(1-b)e^{-x}(2-x)\ge0.
```

For 1≤x≤2 the first term is at least 2−e^(-1)>1, and the subtracted term is at most e^(-1). For 0<x≤1 both first factors increase when exp(-x) decreases, and the subtracted term decreases. Use $`e^{-x}\le1/(1+x)`$; multiplying the resulting lower bound by $`(1+x)^2`$ and putting y=1−b gives

```math
\begin{aligned}
&4y(1-y)x^3 +(-y^3+9y^2-12y+6)x^2\\
&\quad +(3y^3-y^2+2y)x+2y^2(2-y)\
&\ge 0.
\end{aligned}
```

Every coefficient is nonnegative for y∈[0,1]: the quadratic coefficient is $`9(y-2/3)^2+2-y^3\ge1`$, and the linear coefficient is y times a strictly positive quadratic. The boundary Z=0 has a constant scalar mean and gives the sign immediately. Therefore the normal-aligned top-subset quadratic determinant is nonnegative, and the perpendicular component again adds a nonnegative term. This proves determinant-value monotonicity of **this single top subset** for the bounded readout.

## 4. Fractional power by termwise combination, not by applying a false general Bernstein theorem

Apply Section 3 only to the top subset using the positive representation

```math
(c+x)^h=c^h+\frac{h}{\Gamma(1-h)}\int_0^\infty
e^{-ct}(1-e^{-t x})t^{-h-1}dt,\quad 0<h<1.
```

The top-subset measure is genuine and nonnegative by the scalar-projected Gaussian construction (not just a formal signed coefficient). Its conditional product against the nonnegative integrand is monotone; Tonelli integrates the comparison. The constant term is the unit determinant conditional comparison, or follows from the top expression with M constant. At h=1, the shifted result follows by addition of the earlier unit spectral theorem and the constant test.

For the remaining j=0 subset the full-Gram comparison of Section 2 holds because N=m=2 there, hence its determinant-conditioned comparison holds by the [conditional Wishart order](conditional_determinant_order.md). Do **not** replace this step by a Bernstein-readout comparison for j=0. Summing both terms proves the shifted fractional determinant-value statement. The even-width lifting from [paired QR](pairQR_unit_wide_extension.md) now uses the actual shift-stable two-row comparison in the two-active-row minor group; the zero/one-row groups already allow affine fractional shifted scalar targets. This proves statement 3.

## 5. A finite negative control: the bounded test fails for the complete conditional value

Take N=r=k=2. A is standard. Let the first B column have zero loading and independent standard residual. The last B and scalar Z have loadings gamma z,z on A, where gamma=−1/5 and z=sqrt(63/200) e2, with standardized residual correlation rho=9/10. All residual covariance and thus joint row covariance are strictly SPD. Consider target exponent one on det(B^TB) and readout $`1-e^{-\|Z\|^2}`$ (t_0=1). Because the first B column has zero loading, the top mean subset vanishes. Only j=0 remains, with projected dimension two. Set g=1/100, t=1/3, b=1/3, q=11/10, x=1/1000.

Let $`L'=\partial_g E_g[s b e^{-t Zs}]=e_0(1-xq)/q^2`$. The exact g derivative of the full conditional moment is

```math
2(1-2\rho^2t)(q-1)e_0
+Z\left[\gamma^2(1-L')+4\rho\gamma t L'-4\rho^2 t^2 L'\right]
=\frac{63}{5000}-\frac{281432}{12478125} e^{-1/1000}<0.
```

The strict inequality follows from $`e^{-1/1000}\ge1-1/1000`$: the resulting rational upper bound is −41308731/4159375000. The continuous derivative is strictly negative at a positive determinant, so it gives an interior conditional-value decrease. This is an exact obstruction to using universal Bernstein-readout monotonicity before integrating fractional powers. It does not contradict shifted-power monotonicity, where the lower subset is treated by Section 2 instead. The exact rational and symbolic sign checks are in [verify_fractional_shift_detvalue.py](../../reproduce/2026-12-30-critical-rows/block3/verify_fractional_shift_detvalue.py).

## Literature and scope

The standard fractional-power Bernstein integral and Gaussian/noncentral chi-square transform are classical. The beta-integral slope method extends [the Dec 27 scalar calculation](../2026-12-27/wide_first_extension.md), which already contains a **full-Gram** bounded Bernstein-readout counterexample, not the present determinant-value failure. For the distinct problem statements and generic sufficient row assumption see Haoming Wang, *A subharmonicity principle with applications to product inequalities*, [arXiv:2611.40994v1](https://arxiv.org/html/2611.40994v1), Questions 6.2/6.3 and Lemma 5.4. Compare the differing covariance-path comparisons of Guangqian Zhao [arXiv:2612.13579v1](https://arxiv.org/html/2612.13579v1) §3 and eigenvalue MTP2 of Genest–Ouimet–Richards [arXiv:2311.00202v3](https://arxiv.org/html/2311.00202v3). The new continuous interval follows from the shifted-moment slope bounds and exact top-subset Bernstein-test inequality, not integer interpolation. The shifted full-Gram result is extended to all positive real powers by the integral induction; the remaining general real-power gap noted here is determinant-value comparison at saturated small row count (e.g. N=r=k=2 for arbitrary noninteger h>1). No priority guarantee.
