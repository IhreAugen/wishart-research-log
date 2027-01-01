# Coupled-column peeling: two nonunit wide determinants at the minimal row count

2026-12-30, block 1. A restricted covariance theorem for Wang Q6.3 with two wide blocks, both arbitrary positive real powers, and any number of scalar targets. This differs from the one-unit-target theorem of December 29. Internal analytic result, pending independent human review. The condition is not satisfied by arbitrary SPD covariance.

## 1. Peeling condition and result

Let N iid centered real Gaussian rows be partitioned into A (width r), B (width k) and scalar columns Z_j, with strictly SPD joint covariance and N≥max(r,k,2). Without loss for the separation order, take r≥k. The class below admits the order A, B, then the scalar blocks.

Suppose there is a sequence of k−1 paired column removals, each after deterministic invertible within-block linear transformations of the current A and B, such that at each step $`A=[A',a], B=[B',b]`$`, with a and b single columns. The rowwise Gaussian regressions of a,b conditional on `$`(A',B',Z)`$` have means **in their own surviving spans**, respectively `$`A' u`$` and `$`B' v`$. Their joint residual pair has a fixed centered SPD 2×2 row covariance and independent rows, independent of the surviving array. The condition is checked on the *current marginal* after all earlier removals; not a conditional law already tilted by determinants. (If a width is already one, no paired peeling is required.)

Then for every nonnegative nondecreasing measurable f, powers q,h_j>0 and finite moments,

```math
E[f(D_A)D_B^q\prod_j R_j^{h_j}]
\ \ge\ E[f(D_A)]E[D_B^q\prod_j R_j^{h_j}],
```

where $`D_A=\det(A^TA)`$`, `$`D_B=\det(B^TB)`$`, `$`R_j=\|Z_j\|^2`$`. For `$`f(x)=x^p`$ with arbitrary p>0, all inequalities in the fixed wide-first order follow, since after A is removed the remaining marginal has just one wide block, covered by the previous one-wide theorem. This includes the nonunit/nonunit minimum-row case in this structural class. The same argument extends B's power to a continuous nonnegative nondecreasing geometrically convex test of polynomial growth, positive on (0,infinity), and the scalar tests to the same class. The exact geometric-convex extension uses the one-wide functional theorem from December 29. We make no claim of strictness in degenerate loading directions.

## 2. Elementary conditional pair inequality

Let X,Y be jointly centered Gaussian vectors of possibly distinct finite dimensions, with scalar identity marginal covariances after individual scaling. For increasing nonnegative tests F,G,

```math
E[F(\|X\|^2)G(\|Y\|^2)]\ge E[F(\|X\|^2)]E[G(\|Y\|^2)].
```

Indeed singular-value decomposition of the cross covariance uses orthogonal transformations of X,Y, preserves their norms, and yields matched pairs of centered correlated scalar Gaussians plus independent unpaired coordinates. Conditional on the independent coordinates X_i, squared Y coordinates are independent noncentral normal squares with noncentralities increasing in X_i², plus independent unpaired squares. The conditional expectation of G of their sum is coordinatewise nondecreasing in the independent X_i², by the Poisson mixture of the noncentral chi-square. The covariance of two increasing functions of independent scalar variables is nonnegative by successively conditioning and applying the independent-copy covariance identity. This handles all correlations in [−1,1], with degenerate endpoints by direct formula or continuity; the projected residual SPD setting below has nondegenerate marginals. This proof does not require the joint covariance of all original target blocks to be signable or MTP2.

## 3. Proof of paired removal

Given $`(A',B',Z)`$`, let P_A and P_B project orthogonally away from the two surviving column spaces. Their ranks are `$`m_A=N-r+1`$` and `$`m_B=N-k+1`$, both at least one almost surely. The Schur determinant formula gives

```math
D_A=D_{A'}\|P_A a\|^2,\qquad
D_B=D_{B'}\|P_B b\|^2 .
```

The regressions in the condition are killed exactly by these projectors. The residual pair is centered jointly Gaussian, and its projected norms in orthonormal bases have marginal laws $`\sigma_a^2\chi^2_{m_A}`$` and `$`\sigma_b^2\chi^2_{m_B}`$`, with fixed variances, independent in law of the surviving array (their *joint* correlation may depend on its geometry). Apply the conditional pair inequality with increasing functions `$`x\mapsto f(D_{A'}x)`$` and `$`y\mapsto (D_{B'}y)^q`$. With

```math
F(d)=E f(d\,\sigma_a^2\chi^2_{m_A}),\qquad
K_b=E[(\sigma_b^2\chi^2_{m_B})^q],
```

which are deterministic, F is increasing and

```math
E[f(D_A)D_B^q\prod_jR_j^{h_j}]
\ge K_b E[F(D_{A'})D_{B'}^q\prod_jR_j^{h_j}].
```

Also $`Ef(D_A)=EF(D_{A'})`$` and `$`E[D_B^q\prod_jR_j^{h_j}]=K_b E[D_{B'}^q\prod_jR_j^{h_j}]`$`. Thus lifting from the reduced first separation is exact. For B's more general geometrically convex test g, replace `$`K_b D_{B'}^q`$` by `$`G(D_{B'})=E[g(D_{B'}\sigma_b^2\chi^2_{m_B})]`$. G remains geometrically convex by Hölder and nondecreasing by coupling the positive scalar multiplier; it retains continuity, positivity and polynomial growth. The same argument applies to F without a geometric convexity assumption (first truncate f if necessary). Determinant rescalings from invertible block transforms are positive constants and can be absorbed into f,g.

After k−1 steps the B target is scalar, A has width r−k+1, and the surviving array is Gaussian SPD with N≥max(r−k+1,2). The one-wide theorem (December 29) proves the reduced comparison for arbitrary first f and positive real scalar powers and its geometric-convex functional extension. Backward induction proves the full theorem. Then remove B by the one-wide theorem and remove scalar factors successively by the radial lemma. Nothing in the proof requires positive integer p,q or spare projected rows; the elementary pair comparison is valid at m_A=m_B=1.

## 4. Concrete full-cross-rank covariance family and limitations

An explicit subclass after block whitening is independent matched pairs of coordinates (a_i,b_i) for i=1,…,k−1, each with any correlation in (−1,1), independent of the final group consisting of the remaining A columns, last B column and all scalar columns. Within the final group the SPD covariance is arbitrary. Then the paired column means are zero in the condition at every step. In particular when r=k=2, N=2, take the first pair covariance $`[[1,1/2],[1/2,1]]`$, and the final triple (a_2,b_2,Z) covariance

```math
\begin{pmatrix}1&1/3&1/4\\1/3&1&-1/5\\1/4&-1/5&1\end{pmatrix}.
```

They are SPD; the A–B cross covariance has rank two, so the earlier inactive-column reduction cannot reduce either wide block's active width. Both wide powers may be arbitrary positive real, as may the scalar power. This is not merely a shared-column singular model; all original covariance matrices in the example are nonsingular. In the canonical-correlation description, a sufficient way to find one removable pair in whitened A and B is a matched singular-vector pair of their cross matrix that is separately orthogonal to the scalar-loading directions in the two blocks. Distinct canonical modes may be strongly correlated; the scalar loads cannot arbitrarily couple to all canonical modes while retaining the condition. The same sufficient test can be repeated after deleting each pair. If all singular values are distinct and all scalar-loading projections are nonzero, the simple canonical-mode test fails. Do not confuse this structure with arbitrary rank-one pairwise covariance, or claim that independent paired removal is always possible.

## 5. Relation to literature and other results

Wang arXiv:2611.40994v1 Q6.2/Q6.3 and full-Gram subharmonic comparison require additional row count in the generic multiple-wide case. The two-vector norm comparison is elementary quadratic Gaussian regression (related to Gaussian correlation/conditional noncentral chi-square), not a novel general GPI. The specific removal criterion and exact lifting reduce two nonunit wides to the earlier one-wide saturated theorem; this extends our prior verified subclasses but still leaves arbitrary covariance with no removable modes unresolved. Compare Zhao arXiv:2612.13579v1 §3 grouped cross-covariance order and Wang §6.1 ordinary determinant product inequality: neither is this successive separation result at the critical row count. Source comparison was made after the proof; a targeted literature search for canonical paired-column determinant separation did not identify an exact match, not a priority claim.


## 6. Multiwide star extension and a stop condition

The peeling step did not use the number of the other target matrices: condition on the full surviving array (including all other targets), and the products of their determinant tests are then fixed nonnegative multipliers. Thus one can remove a scalar column of the first block paired with a scalar column of **one** surviving target wide block at a time, provided their centered projected regression residuals satisfy the same condition. Replace the first test and just that target test with their independent marginal multiplier averages, leaving all other factors unchanged. If the removals reduce every target wide block to a scalar while leaving at least one first column, the one-wide theorem closes the first separation. In particular, the first width must be at least $`1+\sum_{j>1}(r_j-1)`$ if all these reductions are paired removals (other independent inactive-column reductions can lower this requirement).

A simple full successive-separation family: start from a central first block of width r, leaves of widths $`r_j`$`, and any scalar blocks, with `$`r\ge1+\sum_j(r_j-1)`$. For every extra coordinate in each leaf, pair it with a distinct column in the first block; take these centered Gaussian pairs mutually independent and independent of the group containing all remaining first columns, the one remaining column of each leaf, and the scalar blocks. SPD covariance in the surviving group and in each pair may be arbitrary. Each paired column can be peeled in any such order. N≥max original widths is enough. Then after the first block is removed, the leaves' extra columns are independent private columns, so their determinant factors reduce by inactive-column compression to the scalar norms in the residual group. All remaining separations follow. For example widths (3,2,2), N=3, independent modes (a1,b1), (a2,c1), residual triple (a3,b2,c2), all positive real determinant powers, arbitrary SPD covariance inside all three groups. The first block can have maximal concatenated cross rank 3 and the leaves full cross rank 2; this is not the general rank-compressible nominal-width case before A is separated. No claim for arbitrary three-wide covariances.

Strictness in the first separation for positive powers follows if at least one removed pair has nonzero residual correlation: for generic SPD surviving arrays the two projector ranges are not orthogonal almost surely. Orthogonality is a proper algebraic condition after clearing the positive Gram determinants; an example of overlapping ranges is obtained by placing the surviving spans in nested coordinate spans. Thus the canonical-correlation norm proof has a nonzero paired correlation on almost every surviving array and gives strict scalar covariance for strictly increasing power tests (conditional noncentral chi-square is strictly stochastically increasing when a canonical correlation is nonzero; average the remaining independent coordinates). The remaining scalar-product factors are almost surely positive. For fixed finite positive powers, the strict gap and Gaussian moment continuity give an open neighborhood in the full SPD cone. On a compact positive exponent box the gap is continuous and strictly positive everywhere at the base, hence it has a positive minimum and one covariance neighborhood serves the box. This is not a universal radius or a covering of all covariances.

Do **not** peel three correlated columns at once using the two-vector conditional lemma. At one-dimensional projected ranks, the centered scalar residual covariance with correlations $`(\rho_{12},\rho_{13},\rho_{23})=(1/5,1/5,-9/10)`$ is SPD (determinant 19/500), but

```math
E[X_1^2X_2^2X_3^2]-E[X_1^2]E[X_2^2X_3^2]
=2(\rho_{12}^2+\rho_{13}^2)+8\rho_{12}\rho_{13}\rho_{23}=-16/125<0.
```

This is an exact obstruction to arbitrary simultaneous residual-column peeling, not to the original wide-block inequality. It is another instance of the already known one-row first-separation failure, included to make the rule precise.


## 7. Isolated residual-mode covariance monotonicity is stronger than separation

Keep the entire surviving marginal law and the regressions/marginal residual variances fixed, and vary only the correlation $`\rho`$` of the centered removed residual pair. Conditional on the survivor matrices, the projected cross covariance (after marginal variance scaling) is `$`\rho`$` times the matrix of inner products between the two orthogonal-projection frames. Its canonical correlation magnitudes are `$`|\rho|c_j`$`, `$`0\le c_j\le1`$. For two centered scalar unit normals with correlation r≥0, differentiating their symmetric rectangle probability in r gives

```math
\frac{d}{dr}\Pr(|X|\le a,|Y|\le b)
=2[\phi_r(a,b)-\phi_r(a,-b)]\ge0
```

for a,b>0. Here $`\phi_r`$` is their bivariate normal density; the derivative follows by integrating `$`\partial_r\phi_r=\partial_x\partial_y\phi_r`$`. Marginals are fixed, so the same monotonicity holds for the upper rectangle, and positive layer-cake extends it to any nonnegative increasing tests. In canonical coordinates the matched scalar pairs are independent; conditioning on all other pairs and increasing each canonical correlation magnitude in turn shows that the expectation of two norm readouts is nondecreasing in every canonical correlation magnitude. Thus the **complete product moment**, even with any number of other determinant factors (held in the survivor array), is nondecreasing in the absolute isolated residual correlation `$`\rho`$ under this peeling condition. No terminal peeling sequence is required to obtain this local covariance order.

In particular for two wide blocks alone, conditional on their surviving columns, *any* one canonical correlation of their whitened cross block can be varied while all other canonical correlations are held fixed: the peeled coordinate pair is independent of the survivors. Thus the joint product of any two increasing nonnegative determinant-only tests is monotone separately in each canonical correlation magnitude at N≥max(r,k), including saturated real rows. This does not extend to tests of arbitrary compressed principal minors on both sides (they need not respect the pair's determinants), nor to arbitrary cross-covariance variation with other scalar links held fixed. It is distinct from the broad radial-all-cross comparison in Zhao arXiv:2612.13579v1 Corollary 3.1, which requires N≥d+1 for positive-power mixed tests of observed rank one and N≥d+2 generically; his induced order Corollary 4.1 varies all compressed probes, not just whole determinant tests. Royen's Gaussian correlation interpolation (arXiv:1408.1028v2) is a more general classical antecedent for symmetric convex sets; the two-vector proof above is elementary and the conditional zero-mean projected-column structure is the actual additional hypothesis.

A negative check without the isolation condition: three scalar Gaussian columns with two iid real rows and correlations $`r=\rho_{12},s=\rho_{13},t=\rho_{23}`$`, have the exact norm product `$`E R_1 R_2 R_3=N^3+2N^2(r^2+s^2+t^2)+8N r s t`$`. Fix `$`s=3/10,t=-3/10`$`, and vary r from zero to `$`1/50`$`; both covariance matrices are SPD and the product decreases, being below its value at zero by `$`8(1/50)^2-16(1/50)(9/100)=-16/625`$. Therefore independently increasing a cross entry in the presence of other interacting links can lower even an all-unit positive moment at N=2. This is not a counterexample to ordinary successive separation; it prevents replacing the precise isolation condition with merely "one variable covariance entry."


## 8. A rigorous full-dimensional perturbation ball for a fixed nonunit fixture

For any fixed positive-power determinant product with N rows and total width m, the entire product is homogeneous of degree 2b where $`b=\sum_jr_jp_j`$`. Let `$`R_\Sigma`$` be the ratio of the product moment to the product of the two grouped moments for a specified split. Assume SPD `$`\Sigma_0`$ and

```math
(1-\epsilon)\Sigma_0\preceq\Sigma\preceq(1+\epsilon)\Sigma_0,\qquad 0<\epsilon<1 .
```

The Gaussian row densities have determinants to power −N/2. Comparing exponential quadratic forms pointwise bounds the expectation of any nonnegative homogeneous function of degree 2b between

```math
(\det\Sigma_0/\det\Sigma)^{N/2}(1-\epsilon)^{Nm/2+b} E_{\Sigma_0}H
```

and the same expression with $`1+\epsilon`$`. The scale exponents are exact by the change of variables `$`x=\sqrt{1\pm\epsilon}\,x_0`$`. Apply the lower bound to the full product and the two upper bounds to the grouped products (viewed as functions of the whole array, each with its own homogeneous degree). Using `$`\det\Sigma/\det\Sigma_0\ge(1-\epsilon)^m`$, obtain

```math
R_\Sigma\ge R_{\Sigma_0}\left(\frac{1-\epsilon}{1+\epsilon}\right)^{Nm+b}.
```

This crude but certified robustness inequality does not rely on the structural pairing condition at $`\Sigma`$. It is a general consequence of Gaussian density comparison, not a new principle.

For the rational SPD paired fixture above, N=2, widths (2,2,1), powers (2,3,2), exact raw Wick yields the full moment 418343241/500 and the first separated baseline 21510144/125; their ratio is 139447747/28680192. With m=5,b=12, epsilon=1/32, the lower ratio bound is approximately 1.22879669 and is strictly greater than one by direct rational arithmetic. Thus every covariance in this explicit positive definite **full-dimensional** relative Loewner ball has the first separation for these nonunit exponents. The remaining one-wide separation is already known at N=2 for all SPD. This ball is at one fixed exponent tuple, not a universal radius or a solution for all covariances.

Verification: the companion exact raw real Wick script verifies 27 independent conditional projected-pair moment decompositions for p,q=1,2,3 and h=0,1,2. All exact first separations and the two-stage lower bounds pass. A second script checks strictly rising moments at six isolated correlations for each of four fixed exponent tuples and the exact negative nonisolated control, and certifies this radius by fractions. The finite checks are not the proof of the real-power theorem.


The multiwide star case is separately replayed at N=3, widths (3,2,2), with row covariance scaled to integer variance 6: pair covariances 3 and −2, residual (a3,b2,c2) triple covariance off-diagonals 2,1,−1. Direct exact real Wick expansion at powers (1,1,1), (2,1,2), (2,2,2) passes both paired lower and successive comparisons. For all powers 2 the raw product is 1324962864327720960, paired lower 571408110783037440, first separated baseline 436498842569932800; the surviving two-wide product is checked independently against its scalar-active factorization. No numerical-only proof.
