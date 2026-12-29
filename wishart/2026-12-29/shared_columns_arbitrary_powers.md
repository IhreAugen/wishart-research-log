# Both wide exponents arbitrary in a shared-column boundary family

> **Third-block follow-up:** the [shared-column cofactor lemma](increasing_first_test.md#1-shared-column-comparison-a-new-proof-at-the-saturated-row-count) replaces the angular compensation by a Gaussian-radius decomposition in the saturated case, and permits arbitrary increasing first determinant tests for this family. The following power proof remains useful for strictness and for its sharp angular bound.
29 December 2026, subcase for the next missing two-wide problem. This supplements, but does not extend to all SPD covariances, the full unit-wide-target theorem.

Let N>=k>=2. Take a standard Gaussian N×(k-1) matrix G independent of three jointly Gaussian columns a,b,Z (iid centered rows with strictly positive definite 3-by-3 row covariance). The two wide blocks are A=[G,a], B=[G,b], sharing exactly G; the third is scalar Z. Let D_A,D_B be the two Gram determinants and R=||Z||². Then for arbitrary positive real exponents alpha,p,h,
```math
E[D_A^\alpha D_B^pR^h]> E[D_A^\alpha]E[D_B^pR^h].
```
The joint full covariance of (A,B,Z) is singular because columns are shared. Strictness at this boundary nevertheless gives an open neighborhood of strictly PD full row covariances for each fixed set of powers and triple covariance, by ordinary Gaussian moment continuity. No uniform neighborhood or arbitrary end-width result is asserted.

Proof: conditional on G, both wide determinants split into a common base volume V=det(G^T G) times the squared projection of a or b onto the orthogonal complement of G. The complement dimension is m=N-k+1. Using row rotation invariance of the independent triple, their projected scalar columns and the projected Z are iid m rows of the original triple covariance, independent in law of G; the Z components along the other k-1 dimensions are independent and form a nonnegative gamma squared-norm offset. Normalize Z's variance if desired. We can factor the volume moments from the remaining scalar moments.

If m>=2, use the block 1 one-wide affine scalar theorem applied to the first projected scalar column of length m and two scalar targets, with the independent offset. Thus its separation holds, and V has strictly positively correlated positive powers by the independent-copy covariance formula for a nonconstant positive variable.

If m=1, the offset has N-1>=1 Gaussian dimensions. The quantitative two-row angular lemma (Section 3 of full_unit_wide_target.md) gives lower factor
```math
K_{\alpha,p}=\Gamma(1+\alpha)\Gamma(1+p)/\Gamma(1+\alpha+p)
```
for the projected scalar separation, after using one extra Z row and introducing the independent matching a,b coordinates in that row. The common volume V is the product of independent chi-squares with degrees N,N-1,...,2. Exactly the chi-square with 2 degrees supplies
```math
\frac{E[(\chi_2^2)^{\alpha+p}]}{E[(\chi_2^2)^\alpha]E[(\chi_2^2)^p]}
=1/K_{\alpha,p}.
```
All other volume factors have ratio >=1 by monotone association. Hence the angular loss is fully compensated. If k>2 at least one additional chi-square gives strict gain. For k=N=2, the angular lower bound is strict almost surely because the two independent real Gaussian rows of the a,b pair have full-support bivariate covariance; their directions cannot be exactly perpendicular except on a null set. Thus the boundary inequality is strict at every nondegenerate triple, and continuity gives the asserted open neighborhood. The result does not imply the pointwise conditional Loewner order, nor the corresponding inequality for unrelated wide blocks with general covariance.

Compare Wang arXiv:2611.40994v1 Q6.3 and Lemma 5.2; the common volume compensation is the new local argument rather than the unconditional WPI. The exact angular minimum is also an instance of Ouimet and Greaves, *A proof of the strong Gaussian product inequality conjecture*, arXiv:2609.20234v1, Corollary 3 (spherical product moments); credit that known sharp spherical constant. The previous Dec26 Gaussian Markov/orthogonal-loading scalar-first arguments in our project concerned conditional moments and different regression subclasses. This is specifically a simultaneous shared-column two-wide-first grouping theorem, not evidence that all nonunit wide exponents are now solved.

Verification: [verify_shared_boundary.py](../../reproduce/2026-12-29-minimal-rows/block2/verify_shared_boundary.py) compares raw duplicated-column sampling against independent projected triple moments multiplied by the exact gamma volume moments. Four fixed fractional/real exponent cases with 4 scrambles × 2^17 points, ratios >1 in both estimators and in an example 0.98 shared-column correlation SPD perturbation. Largest raw/factored mean discrepancy was 17.02% (N=2 higher determinant exponents, heavy tail); refined that unchanged case at 2^19 ×8 scrambles, discrepancy 2.61%. An initial refinement hit an exact Sobol endpoint and ndtri infinity; endpoints clipped at the midpoint of the 30-bit grid for the numerical replay, then reran. All numerical comparisons are non-certified and the positive analytic argument, not simulation, establishes the result.
