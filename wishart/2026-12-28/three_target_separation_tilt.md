# Fixed wide-first separation at the saturated count despite failed conditional monotonicity

2026-12-28, block 2. This is a distinct positive result for Wang Q6.3, following the exact negative result for Q6.2 and the three-unit-power derivative certificate. Internally audited in block 3; external human review remains pending. Do not infer that conditional monotonicity holds at two rows.

## Theorem

Take n>=2 real Gaussian rows with an arbitrary SPD full row covariance, first block of width r<=n, and three scalar target blocks. Let A denote the first block, S=A^T A, and R_1,R_2,R_3 denote the three target squared column norms (unit determinant powers). For every real alpha>0,
```math
\frac{\mathbb E[(\det S)^\alpha R_1R_2R_3]}{\mathbb E(\det S)^\alpha}
\ge\mathbb E[R_1R_2R_3].
```

The inequality is strict exactly when the regression loading L is nonzero (proved below). In particular r=2, n=2 works for this exact separation even though the conditional product moment is not Loewner-monotone. Since the remaining three scalar blocks can be separated successively by the two-real-row comparison, the fixed order (r,1,1,1) satisfies Q6.3 at every n>=max(r,2) for powers (alpha,1,1,1). For r>=2 this is the smallest admissible row count. For r=1 the minimum for existence of a covariance-independent order is also two for every alpha>0: the one-row obstruction extends to every specified first positive power, using two of the remaining unit-power scalar targets. See the explicit lower-bound construction below.

## Reduction by determinant tilting

Whiten A (this multiplies the determinant by a constant that cancels). Write the target columns as A L+G, with residual covariance C>0, regression Gram K=L^T L>=0, and total target covariance B=C+K. The original n-row Gram S of the first block is Wishart with identity scale; weighting by (det S)^alpha and normalizing changes its real degrees of freedom from n to n+delta with delta=2alpha. This follows directly from its density, proportional to (det S)^((n-r-1)/2) exp(-tr S/2), valid also at n=r. The tilted law exists for all real delta>0.

Set T=diag(t_1,t_2,t_3), in a neighborhood of zero. By Gaussian regression the conditional target MGF given S is
```math
\det(I-2CT)^{-n/2}\exp\big(\mathrm{tr}[T(I-2CT)^{-1}L^T S L]\big).
```

Integrating the tilted Wishart S and applying the determinant identity det(I-AB)=det(I-BA) yields
```math
\mathcal M_\delta(T)=\det(I-2BT)^{-(n+\delta)/2}\det(I-2CT)^{\delta/2}.
```

It is an actual MGF inherited from a positive tilted measure, not an assertion that the ratio factor alone is an MGF.

Let a_i=B_ii, k_i=K_ii. The first moments are mu_i=n a_i+delta k_i; the cross-cumulants for i not equal to j are
```math
2nB_{ij}^2+2\delta(B_{ij}^2-C_{ij}^2).
```

The third mixed cumulant is 8n times the product of the three off-diagonal entries of B plus 8delta times the difference of such products between B and C. Using the moment/cumulant identity for three distinct variables gives the tilted unit-power expectation
```math
F(\delta)=F(0)+\delta c_1+\delta^2 c_2+\delta^3 c_3.
```

For complements i,j,k (each i occurs once), and cyc(X)=X_12 X_23 X_31,
```math
\begin{aligned}
c_1&=n^2\sum_i k_i a_j a_k
+2n\sum_i[k_i B_{jk}^2+a_i(B_{jk}^2-C_{jk}^2)]
+8[\mathrm{cyc}(B)-\mathrm{cyc}(C)],\\
c_2&=n\sum_i a_i k_j k_k+2\sum_i k_i(B_{jk}^2-C_{jk}^2),\\
c_3&=k_1k_2k_3.
\end{aligned}
```

The mixed cumulants need not separately increase with delta. The key is positivity of the final moment coefficients.

## Positive coefficients

Write P=k_1 k_2 k_3. Define the symmetric matrix H by H_ii=k_j k_k and H_ij=k_k K_ij for i,j,k distinct. If all k_i>0, H=P diag(1/k_i) K diag(1/k_i)>=0; zero diagonal cases follow by continuity. Put v=(K_23,K_13,K_12)^T. Both H and vv^T are PSD.

For c_2, expand B=C+K:
```math
c_2=2\mathrm{tr}(C H)+(n-2)\sum_i C_{ii} k_jk_k
+3nP+2\sum_i k_i K_{jk}^2\ge0.
```

Clearly c_3=P>=0.

For c_1, group terms homogeneous in K by degree one, two, and three. The linear part is
```math
L_1=\mathrm{tr}(K D_0(C,n)),
```

where D_0 is precisely the mean-Gram derivative matrix at U=0 from the companion three-unit-power proof. For unit diagonal C it equals
```math
2n C+4v_Cv_C^T+\mathrm{diag}_i[n(n-2)+(2n-4)(v_C)_i^2],
```

with v_C=(C_23,C_13,C_12)^T. It is PSD for n>=2. For arbitrary positive diagonal, rescale C to correlation form: D_0 transforms by a congruence times the product of the diagonal scales. Hence L_1>=0. In fact D_0 is strictly positive definite for C>0 and n>=2, because its correlation-form decomposition includes 2n C and nonnegative remaining pieces. As K>=0, L_1>0 if K is nonzero. Thus c_1>0 and the separation is strict for nonzero L; if L=0, the first block is independent of the target blocks and equality holds.

The quadratic part is
```math
\begin{aligned}
L_2={}&4n\mathrm{tr}(C H)+4\mathrm{tr}(C vv^T)\\
&+(2n^2-4n)\sum_i C_{ii}k_jk_k
+(2n-4)\sum_i C_{ii}K_{jk}^2\ge0.
\end{aligned}
```

The cubic part is
```math
L_3=3n^2P+4n\sum_i k_i K_{jk}^2+8\mathrm{cyc}(K).
```

Using det K=P+2 cyc(K)-sum_i k_i K_jk^2>=0 gives
```math
L_3\ge (3n^2-4)P+(4n+4)\sum_i k_iK_{jk}^2\ge0.
```

Therefore all three coefficients are nonnegative for n>=2, and the desired inequality follows for every delta>0. In fact the derivative in delta is nonnegative throughout delta>=0. This proof works for arbitrary PSD K (the regression rank constraint is not used), arbitrary positive definite residual C, and all real alpha>0.

## One-row lower bound when the first block also has width one

Fix any candidate first scalar block and let its determinant power be h>0. Two of the three remaining blocks necessarily have unit power. Let Z be that first standard Gaussian scalar. Write X=G_1+tZ and Y=G_2-tZ, where (G_1,G_2) is a centered standard-variance Gaussian pair with correlation 3/4, independent of Z. Append the last scalar as a completely independent standard Gaussian, with its prescribed positive exponent. The full covariance is SPD by the independent innovations. For x=Z^2,

```math
\mathbb E[X^2Y^2\mid Z^2=x]=17/8-t^2x+t^4x^2.
```

The covariance against x^h, divided by its positive mean, is exactly

```math
-2h t^2+4h(h+2)t^4,
```

which is negative whenever 0<t^2<1/[2(h+2)]. Relabeling the blocks handles every fixed candidate order, because at least two remaining scalar powers are one. This is the adjustable-loading variant of Wang's one-row example (which uses t=1/4 and h=1), or alternatively follows from the [December 21 arbitrary three-scalar powers fixed-order obstruction](../2026-12-21-three-scalar-order.md). The independent fourth block merely multiplies the failed covariance by its positive moment. It settles the lower bound for all alpha>0; it is not a single covariance defeating all possible orders simultaneously.

## Meaning and limits

The two-row counterexample in the companion block explicitly contradicts universal *pointwise* monotonicity of S->E[R_1R_2R_3|S] for r=2. This coefficient proof shows that weighting by a specific increasing matrix function, det(S)^alpha, nonetheless always increases the average of that product. It illustrates why Q6.2 is a stronger question than Q6.3; a negative conditional result does not settle successive separation.

This result depends on the last three determinant powers being exactly one, with the first exponent arbitrary positive real. No claim for arbitrary scalar powers, more than three interacting target scalars, or ordinary WPI priority. Extra independent targets can be factored out, but do not prove the correlated case.

## Literature and verification

Wang, *A subharmonicity principle with applications to product inequalities*, arXiv:2611.40994v1, [Discussion Q6.2–Q6.3](https://arxiv.org/html/2611.40994v1#S6), [Lemmas 5.3–5.4 and 5.6](https://arxiv.org/html/2611.40994v1#S5). General separation is given for n>=p-1; ordinary WPI at singular shapes is handled separately, not by general separation. Here p=r+3, so the stated general sufficient row count is r+2; the present direct determinant-tilt algebra reaches r at every r>=2 (unit target powers). The one-row obstruction is Wang's example, not ours. The determinant-tilt density and MGF are classical Wishart calculations (compare Letac–Massam 2008, DOI 10.1016/j.jmva.2008.04.006; abstract checked); our candidate contribution is the nonnegative coefficient decomposition and precise saturated separation despite failed pointwise monotonicity. A targeted search did not locate this exact coefficient result; this is not a priority claim.

### Negative control for a tempting stronger argument

The MGF ratio raised to delta/2 cannot simply be regarded as an independent nonnegative increment distribution. Already for two scalar columns, take C=[[1,4/5],[4/5,1]], K=(1/100)[[1,-1],[-1,1]], delta=2. The ratio by itself has first cumulants delta K_ii and cross-cumulant 2delta[(C_12+K_12)^2-C_12^2]; its putative cross moment is -79/1250=-0.0632<0. This is impossible for a pair of nonnegative random variables. Our proof uses the ratio only inside the actual tilted MGF and explicitly includes the original Gaussian moment factor. No stochastic-additive-order inference is warranted.

verify_separation_tilt.py passed 192 exact shape-polynomial coefficient comparisons for rational covariances, Gram loadings, and real rational shape increments, plus 36 independent determinant-weighted real Gaussian Wick comparisons for the original two-row wide-first problem with alpha=1,2,3. The latter compares the actual joint moment divided by the exact determinant moment, without using the tilted MGF. The proof covers alpha>0, not only those finite checks.
