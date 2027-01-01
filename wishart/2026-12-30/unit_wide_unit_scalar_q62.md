# Exact row threshold for Q6.2 with a wide unit determinant and a scalar unit norm

2026-12-30, block 2. Internal analytic proof, awaiting independent human review. This addresses the **full conditioning Gram** problem Q6.2, not just separation or conditioning on the determinant value.

## Theorem

Let N iid centered real Gaussian rows be partitioned into ordered sample blocks A (width r), B (width k) and a scalar column Z, arbitrary strictly positive definite row covariance. Suppose N≥max(r,k). Then the continuous conditional moment

```math
F(S)=E[\det(B^TB)\,\|Z\|^2\mid A^TA=S],\qquad S\succ0,
```

is Loewner-nondecreasing for **every** such covariance exactly for the admissible integers N other than

```math
N=r=k\in\{1,2,3\}.
```

If k=1 and r=1 this excludes the already-known one-row three-scalar case. In particular at the critical row count r=k=N≥4 both unit target powers really do have conditional monotonicity, despite large-power counterexamples at every saturated width (separate note). If r<k=N, monotonicity still holds, including N=2,3. The first-block exponent is not part of Q6.2; when the conditional conclusion holds it also gives separation against any nonnegative increasing test of the first determinant using block 1's level-set coupling (or the usual spectral association). We do not assume arbitrary positive target powers in this theorem.

## 1. Exact subset decomposition

Gaussian regression on A writes B and Z as fixed loadings of A plus jointly centered Gaussian residual rows, independent of A. Whiten B's residual covariance to I and normalize Z's residual variance to 1 (positive deterministic determinant/norm scales preserve monotonicity). Rotate B columns so the residual cross-covariance is $`\rho e_k`$`, `$`|\rho|<1`$`. Let U be the mean matrix of the first k−1 B columns, u the mean last column, z the mean of Z, all deterministic linear functions of A. Write `$`w=\|z\|^2`$. Their augmented mean Gram T is a fixed congruence of S; a rank-one increment of S induces a rank-one increment of T (possibly zero).

For each subset I of j columns of U, let $`D_I=\det(U_I^TU_I)`$`, with empty determinant one. Let `$`P_I`$ be the orthogonal projection away from their span. Terms with rank less than j vanish identically throughout the SPD conditioning cone, since the loading submatrix has fixed rank. For a nonvanishing subset define

```math
m=N-j,\quad a=\|P_Iu\|^2,\quad v=\|P_Iz\|^2,\quad z_*=u^TP_Iz,\quad c_{j+1}=(N-j-1)_{\underline{k-j-1}}.
```

Here falling factorial of order zero is one. The exact formula is

```math
F=\sum_{I\subseteq[k-1]}c_{j+1}D_I\,B_I,\qquad
B_I=(N+w)(m+a)+2\rho^2m+4\rho z_* . \qquad (1)
```


Proof: insert a scalar Laplace factor $`e^{-t\|Z\|^2}`$`. Gaussian completion of squares changes only the last B residual column: its variance becomes `$`1-2t\rho^2/(1+2t)`$`, and its mean becomes `$`u-2t\rho z/(1+2t)`$`. The other B residual columns remain independent standard and unchanged. The scalar normalization is `$`(1+2t)^{-N/2}\exp[-t w/(1+2t)]`$`. For any independent Gaussian B columns of means M and possibly unequal variances, expand each Cauchy–Binet minor along mean versus residual columns, square and average. Terms using different sets of residual columns have zero cross expectation by centered independent columns. A fixed mean subset of j columns has Gram determinant D_I, and the k−j remaining independent residual columns projected away from their span contribute falling factorial `$`(N-j)_{\underline{k-j}}`$` times the product of their variances (Gram–Schmidt). Sum over subsets; group those including and excluding the last mean column, using `$`c_j=(N-j)c_{j+1}`$. This gives the Laplace-weighted conditional moment of the unit wide determinant,

```math
(1+2t)^{-N/2}e^{-t w/(1+2t)}
\sum_I c_{j+1}D_I\left[
m\Big(1-\frac{2t\rho^2}{1+2t}\Big)
+\Big\|P_I\big(u-\frac{2t\rho}{1+2t}z\big)\Big\|^2\right].
```

The negative derivative at t=0 is exactly (1). No inverse Laplace moment-order inference is used. The result is an explicit polynomial continuous in the entire mean Gram, including zero-rank boundaries.

## 2. Each summand is monotone above a sharp small-row obstruction

Consider a rank-one increment of T in direction (q_I,q_u,q_z). For nonzero D_I put

```math
\alpha=q_I^T (U_I^T U_I)^{-1}q_I,\quad
\tilde a=q_u-u^TU_I(U_I^TU_I)^{-1}q_I,\quad
\ell=z^TU_I(U_I^TU_I)^{-1}q_I,\quad
\tilde b=q_z-\ell.
```

Use zero conventions for I empty. The Schur complement derivative gives $`\delta D_I=\alpha D_I`$`, `$`\delta a=\tilde a^2`$`, `$`\delta v=\tilde b^2`$`, `$`\delta z_*=\tilde a\tilde b`$`, `$`\delta w=q_z^2`$`. By Cauchy–Schwarz `$`\ell^2\le(w-v)\alpha`$`. Hence the derivative of the summand divided by its positive factor `$`c_{j+1}D_I`$ is

```math
\alpha B_I+(m+a)q_z^2+(N+w)\tilde a^2+4\rho\tilde a(q_z-\ell).
```

We have $`B_I>0`$ in the ranges considered below. Completing the two squares separately, the derivative is bounded below by

```math
\tilde a^2\left[N+w-\frac{4\rho^2}{m+a}-\frac{4\rho^2(w-v)}{B_I}\right]. \qquad (2)
```

This also holds when w=v (then ell=0).

Since $`z_*^2\le av`$` and `$`0\le v\le w`$`, completing the square in `$`\sqrt a`$ shows

```math
B_I\ge m(N+w)+2\rho^2m-\frac{4\rho^2 v}{N+w}. \qquad (3)
```

If m≥2 and N≥2, then (3) is at least $`m(N+w)\ge4`$`, because `$`v/(N+w)\le1`$`. Also `$`4\rho^2/(m+a)\le2\le N`$. Therefore the two penalties in (2) are at most N and w, respectively, making (2) nonnegative.

If m=1 but N≥4, (3) is at least N+w when w≤N (use v≤w), and at least N+w−2 when w>N. In either case it is at least 4. Now $`4\rho^2/(1+a)\le4\le N`$, so the same argument works. This proves all cases with N≥k+1 (except none below N=2) or N≥4.

If m=1, N≤3 and r<k (necessarily N=k and j=k−1), then either the mean subset has rank less than j and its term vanishes everywhere, or r=j and the subset spans all possible mean columns. In the latter case $`a=v=z_*=0`$` along every SPD conditioning path because u,z are in its span. The term reduces to `$`c_{j+1}D_I(N+w+2\rho^2)`$, visibly nondecreasing. All other subsets have m≥2. This is why low conditioning rank does not cause an extra exception even at N=k.

Every PSD increment of the first Gram is a sum of rank-one increments, staying within its SPD cone. The fixed ranks of its loading images do not change. The derivative argument proves Loewner monotonicity in all the asserted cases.

## 3. Explicit saturation failures, with no singular covariance

For N=r=k∈{1,2,3}, let A have standard independent Gaussian entries. Take independent standard residual columns for the first k−1 B columns and means $`L A_1,\ldots,L A_{k-1}`$, and let

```math
B_k=A_k+X,\qquad Z=-\frac95 A_k+Y,
```

where X,Y are iid rows of a centered standardized Gaussian pair with correlation 9/10, independent of A and of the first residuals. This complete row covariance is strictly SPD by the Gaussian regression Schur complement.

Condition on $`A^TA=\mathrm{diag}(1,\ldots,1,x)`$`, realize its mean coordinates as orthogonal standard row directions with final column `$`\sqrt x\,e_N`$`. Let G be the first k−1 B columns and let Lvec be its signed cofactor vector (for k=1, the empty wedge is the unit vector in dimension one). Set H=||Lvec||², J=Lvec_N². Given G, the last determinant is `$`(Lvec^TB_k)^2`$. Gaussian Wick over X,Y shows the conditional polynomial

```math
F(x)=E[H](N+2(9/10)^2)+x\left[\frac{81}{25}E[H]+\left(N-\frac{162}{25}\right)E[J]\right]+\frac{81}{25}E[J]x^2. \qquad (4)
```

As L→∞, both H/L^(2(k−1)) and J/L^(2(k−1)) tend to one in every finite moment by polynomial Gaussian domination; the normalized linear coefficient tends to $`N-81/25<0`$` for the three stated N. For k=1 this is already exact with H=J=1. Thus a sufficiently large finite L gives a negative derivative at x=0 and hence a strict decrease between two positive x values. In fact N=2 L=4 and N=3 L=10 suffice, using the exact central noncentral unit-det means `$`EH=(L^2+2)`$` and `$`EJ=(L^2+1)`$` at N=2, and `$`EH=L^4+4L^2+6`$`, `$`EJ=L^4+2L^2+2`$ at N=3. For all three examples x in [1/100,2/100] gives a strict decrease.

Both conditioning Gram matrices are interior SPD. There is a unique continuous regression conditional moment polynomial, since the first Gram has positive density on that cone. Strict decrease cannot be repaired by changing a version on a null set. This completes the exact threshold.

## 4. Relationship to prior work and next question

Compare Wang arXiv:2611.40994v1 Q6.2 (prescribed target exponents and prescribed widths) and his generic N≥total width−1 sufficient count. Our previous 2026-12-29 maximum-target-width proof gave N≥r+k for these widths for arbitrary powers; the exact unit-unit threshold here is strictly sharper in the present exponent tuple. The elementary noncentral unit determinant mixed-minor formula is the same standard expansion used in that earlier project, not a new claim of that formula. Zhao arXiv:2612.13579v1 Corollaries 3.1/3.2 and its rank-one sharpness concern grouped covariance-rescaling rather than this fixed-first conditional moment. The latter paper's scalar-first saturation obstruction is related but does not yield the present wide-first exact positive threshold, especially at N=r=k≥4. Search checked the current v1 versions and did not identify this exact threshold elsewhere; no priority guarantee. The theorem does not imply the corresponding threshold for both arbitrary positive exponents, or for unit wide target with arbitrary nonunit scalar exponent.
