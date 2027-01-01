# No conditional elimination order at saturated widths, despite a valid product separation

2026-12-30 block 2. Internal analytic result with two exact rational fixtures, independent human audit pending. This is an obstruction to a proof strategy, not a disproof of Q6.3.

## 1. Main example and distinction

For every integer k≥2, take N=k real Gaussian rows, ordered widths (k,k,1), powers (p,p,1) with p=k. There exist strictly SPD row covariances for which **none of the three choices of first conditioning block has a Loewner-nondecreasing conditional product moment**. Nevertheless the particular covariances constructed below have a valid successive wide-first separation for every positive real exponent tuple, by block 1's paired-column peeling. For k=2 the same rational covariance even has a strictly *negative* first scalar separation and strictly positive first wide separation. Thus the absence of monotonicity for all choices is not evidence that no Q6.3 order exists.

Use k−1 independent matched coordinate pairs (A_i,B_i) with marginal variance 1 and correlation c0<1 sufficiently near 1. They are independent of the final triple (a,b,z) with correlation matrix

```math
\begin{pmatrix}1&r&s\\r&1&-s\\s&-s&1\end{pmatrix},
\qquad r=1/(2p),\quad s^2=(1-r)(1-1/(100p))/2.
```

The determinant is $`(1+r)(1-r-2s^2)>0`$, so all covariances remain SPD. Interchange of A,B and a sign flip of z leaves the model invariant. Consequently it suffices to show A-first and z-first conditional failure.

## 2. Wide-first negative conditional derivative

Condition on $`A^TA=\mathrm{diag}(L^2,\ldots,L^2,x)`$`. The first k−1 B columns are independent Gaussian columns with means c0 L e_i and residual variance `$`1-c0^2`$`. Let l denote their cofactor vector, `$`V=\|l\|^2`$`, `$`u=l_N/\sqrt V`$`. Given these columns the B determinant is `$`(l^T b)^2`$`. The conditional last residual variances are `$`v_b=1-r^2`$`, `$`v_z=1-s^2`$` and correlation `$`c=-s(1+r)/\sqrt{v_bv_z}`$`. Write `$`a_0=r/\sqrt{v_b}`$` and `$`b_0=s/\sqrt{v_z}`$. The normalized conditional last-column moment is

```math
V^p v_b^p v_z \, E[(X+a_0 u\sqrt x)^{2p}\|Y+b_0\sqrt x e_N\|^2],
```

with X standard normal, Y standard N-vector, and Cov(X,Y)=c l/√V. Expanding in x via the Gaussian identities

```math
E[X^{2p-2}\|Y\|^2]=(N-c^2)E X^{2p-2}+c^2 E X^{2p},\qquad
E[X^{2p-1}Y_N]=cu E X^{2p}
```

gives the x coefficient, divided by $`v_b^p v_z(2p-1)!!`$,

```math
b_0^2 E V^p+[p a_0^2(N+(2p-2)c^2)+4p a_0 b_0 c] E[V^{p-1}l_N^2].
```

For finite c0>0, as L→∞, both cofactor moments divided by $`(c0 L)^{2p(k-1)}`$ tend to one by polynomial Gaussian domination. The limiting normalized coefficient, with N=p and the indicated r,s, is exactly

```math
-\frac{200p^4+494p^3-5p^2-100p+1}{(2p-1)(2p+1)(200p^2+102p-1)}<0 .
```

The numerator after p=2+y has coefficients 200,2094,7759,12208,6933 in descending order, so all p≥2 are covered. Thus choose finite L large enough to give a strict negative derivative at x=0 and hence a decrease between interior x>0 values. By block interchange symmetry both wide-first choices fail.

## 3. Scalar-first negative conditional derivative

Condition z on norm-squared x, orient the vector along e_N. First take c0=1 as a limit: the first k−1 columns of A,B are identical centered Gaussian columns, with common cofactor l and $`V=\|l\|^2`$`. The projected last columns, after standardizing their residual variance `$`1-s^2`$, are unit centered correlated Gaussians X,Y with

```math
\kappa=(r+s^2)/(1-s^2),
```

and opposite means proportional to $`u\sqrt x`$` with `$`u=l_N/\sqrt V`$`. Let `$`W_{ij}=E[X^iY^j]`$ at correlation kappa. Up to strictly positive constants the derivative at x=0 has sign

```math
2\binom{2p}{2}W_{2p-2,2p}-4p^2 W_{2p-1,2p-1}.
```

Writing $`W_e=W_{2p-2,2p-2}`$`, `$`W_o=W_{2p-3,2p-1}`$ and dividing by 2p, Wick recurrence reduces this to

```math
(2p-1)[(2p-1)-2p\kappa]W_e+(2p-2)[(2p-1)\kappa-2p]W_o.
```

Both terms are negative when $`\kappa>1-1/(2p)`$`: the even moment is positive, and the odd-odd moment is nonnegative for positive kappa. The factor `$`E[V^{2p}u^2]`$` omitted in this sign reduction is strictly positive by isotropy. Here `$`1-\kappa=(1-r-2s^2)/(1-s^2)\le2/(100p)<1/(2p)`$. The strict sign survives for c0<1 sufficiently near 1, by continuous polynomial Gaussian moments. Choose such a finite c0 first, then finite L large as above. Conditional polynomials are their unique continuous versions on the respective interior Gram cones. A negative slope at zero produces interior decreases, not merely a null-boundary artifact.

## 4. Exact finite witnesses

For N=k=p=2 use rational r=2/5,s=1/2,c0=3/4,L=2; the last triple determinant is 7/50, strictly positive. This example uses the same independent-pair structure, with separately chosen parameters. The exact conditional wide derivative at x=0 is −71211/80000, scalar derivative −3202731/8000. Moving x from 1/10 to 1/5 yields respectively −482649/8000000 and −3197507859/81920000. All three first choices fail. Raw exact real Wick yields full product moment 5665842/625, first wide separation gap +4585842/625, first scalar separation gap −32697/250 and second wide separation gap +24. See all_first_choices_exact.py/.json.

An independent cofactor derivative replay at N=k=p=3, r=1/6,s=9/14,c0=19/20,L=2 finds exact negative slopes for both wide and scalar, recorded in [`cofactor_derivative_replay.json`](../../reproduce/2026-12-30-critical-rows/block2/cofactor_derivative_replay.json). This is additional finite validation, not the proof for all k.

## 5. Scope, failed inference, and prior literature

Wang arXiv:2611.40994v1 Questions 6.2/6.3 distinguish all-covariance conditional monotonicity from existence of a successive separation order. Zhao arXiv:2612.13579v1's saturation obstruction for grouped covariance scaling and scalar-first conditional tests is related, but is not a proof that every first choice can fail within the *same* SPD covariance. This construction explicitly distinguishes those statements. It establishes neither a universal row threshold for nonunit targets nor a violation of Q6.3. Indeed the block 1 paired-removal theorem proves wide-first separation in the entire constructed family. The restricted simultaneous no-choice obstruction means it is not enough to try arbitrary block reordering and insist on full-Gram conditional monotonicity as the sole mechanism. The literature check is not exhaustive and no priority claim is made.
