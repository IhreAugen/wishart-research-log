# Stability off the unit-exponent surfaces on uniformly positive definite covariance classes

2026-12-31 third block. Analytic localization theorem for the remaining all-nonunit Q6.3 problem. Internal proof; not a global arbitrary-SPD theorem.

Let N≥max(r,k,2) and Gaussian row block widths (r,k,1), with A,B wide and Z scalar. Normalize the two wide marginal covariances to identity and the scalar variance to 1 by separate invertible block transforms, which preserve the sign of each determinant separation. For any fixed ε>0 consider the compact normalized covariance class whose smallest eigenvalue is at least ε. Let the first two powers p,q range over any fixed compact subinterval [m,M] of (0,∞). Then there exists δ=δ(N,r,k,ε,m,M)>0 such that for every covariance in that class, p,q in the interval and |h−1|<δ, h>0,
```math
E[D_A^p D_B^q\|Z\|^{2h}]
\ge E[D_A^p]E[D_B^q\|Z\|^{2h}].
\qquad (1)
```
The same holds with A,B exchanged. In particular both wide-first orders are valid in this uniformly SPD neighborhood of unit scalar exponent. There is a similar local neighborhood around the surface q=1 with p,h in any compact positive interval, by the Dec 29 unit wide-target separation. This is a genuine open three-exponent region on each covariance compactum, not just the integer exponent surface. It is **not** an assertion that δ can be chosen independently of ε, or that the whole all-real Q6.3 problem is solved.

## 1. Uniform strict positivity at the independence locus to second order

Write the normalized first A marginal I_r, complementary covariance M_0 for B,Z, and cross covariance t R with ||R||_F=1. Let H(M_0)=ordinary joint target moment E[D_B^q||Z||^{2h}] for N iid rows. Put
```math
\Delta(t)=\frac{E[D_A^p D_B^q\|Z\|^{2h}]}{E[D_A^p]}
      -H(M_0).
```
Near t=0 Gaussian regression gives complementary array with mean t A R and residual covariance M_0−t²R^TR. Under the probability tilted by D_A^p, Gram A^TA has real Wishart degrees N+2p and the Gaussian row/column orthogonal symmetry remains. Thus
```math
E_{p,\mathrm{tilt}}[A_{ia}A_{jb}]=(1+2p/N)\delta_{ij}\delta_{ab}.
```
Expand the shifted Gaussian density at t=0, rather than differentiating the determinant or noninteger power. The second-order term from the mean has precisely the same coefficient as the change of row covariance by t²(1+2p/N) R^TR (Gaussian heat equation, or direct second density derivative). Combine with the residual decrement and use symmetry t→−t:
```math
\Delta(t)=\frac{2p}{N}t^2 DH(M_0)[R^TR]+O(t^4).
\qquad (2)
```
This derivation is valid even when N<r+k+1: it uses the density of the rectangular iid Gaussian observation, not density of the full Gram on its determinant-positive cone. For M_0 with eigenvalues bounded below, p,q,h in positive compact intervals, and unit R, the remainder is uniformly O(t^4). Indeed for |t| sufficiently small the full row covariance is in a fixed SPD compactum; all order≤4 parameter derivatives of the Gaussian density are uniformly polynomially times Gaussian bounded. The target product and D_A^p have uniform polynomial upper bounds because positive powers are bounded above. The normalizing moments are continuous and bounded away from zero. Taylor with integral remainder and evenness gives the claim.

The strict two-target covariance scale result proved in block 2 (see scalar_first_two_wide_and_four_block_obstructions.md, §2) implies DH(M_0)[R^TR]>0 for every nonzero R^TR: widths k and 1 have different widths when k≥2, and when k=1 N≥2 excludes equal saturation. This statement is for true Gaussian rows even at joint-Gram-singular counts. For a fixed legal N,r,k, the set of M_0 in the normalized compact class, unit R, and exponents in their positive compact intervals is compact. The derivative exists and depends continuously on those variables by Gaussian density differentiation. Hence it has a strictly positive uniform minimum. Now (2) supplies a cross-norm threshold t_0>0, uniform in the compact class and exponents, for which (1) holds strictly when 0<||cross||_F<t_0. It gives equality at cross=0.

## 2. Strict positive gap at unit scalar exponent away from independence

The arbitrary-SPD unit-scalar separation from block 2 is strict unless the first block is independent of the other two. For clarity verify strictness in its canonical-isolation proof. Each isolated covariance has rank-one active first loading at its starting point; if that load is nonzero, the scalar-first all-real proof (block 2) is strictly increasing in scalar radius, so the first separation is strict after the independent-column central-volume factorization. If any other matched A–B correlation is nonzero, its restoration strictly increases the joint target product: conditional on other columns, the two projected residual subspaces overlap with positive probability because the survivors have a full Gaussian density; a nonzero overlap singular value produces an ordinary correlated scalar-square pair with strictly increasing simultaneous upper-threshold probabilities for positive correlation, and strictly increasing norm powers give strictly increased product expectation. The fixed scalar readout and Schur volumes are positive almost surely. That restoration leaves the right side unchanged.

Thus if the A–B block has a nonzero canonical correlation, each isolated group has a strict gap at the start or a strictly increasing restored mode. If A–B is zero but A–Z nonzero, some isolated group with positive convex weight has a strict gap from the first scalar-active comparison. Conversely if both cross blocks are zero, equality. This proves the strictness needed here without appealing to compactness alone.

On the remaining compact set ||cross||_F≥t_0 and p,q in [m,M], M_0/full covariance satisfying the ε-lower bound, the gap at h=1 is continuous and strictly positive, hence its minimum is positive. The gap is continuous jointly in h,p,q and covariance (common centered Gaussian density domination), and therefore uniformly continuous for h in, say, [1/2,3/2]. A sufficiently small δ>0 preserves the positive minimum. Combine with the uniform local proof in §1. The q=1 version of the argument instead uses the strict Dec 29 wide-target-unit proof on the compact away-from-independence set, and exactly the same local covariance derivative because q,h vary over compact positive intervals. This establishes the theorem.

## 3. A consequence for the search strategy

Fix N,r,k and a compact positive range for p,q. If universal wide-first separation fails for some h tending to 1, any corresponding counterexample sequence of normalized covariances must approach the singular boundary (its minimum eigenvalue tends to zero along a subsequence; indeed for every ε>0 eventually it must lie outside that compact subclass). Do not spend a large budget random-sampling well-conditioned covariances very near h=1. A global δ independent of covariance would require controlling the boundary uniformly; the compactness proof does not do that. The remaining target is the actual singular-limit geometry, with the local near-independence response as a strong control. Singular-limit diagnostics still need strictly SPD finite embeddings to refute universal statements.

## Attribution and reproducibility

Equation (2) is closely related to Guangqian Zhao, *Joint Responses and Induced Wishart Orders*, [arXiv:2612.13579v1](https://arxiv.org/html/2612.13579v1), Eq. (2.5), the initial cross-covariance response. The direct Gaussian density derivation above is included to justify its use at singular full Gram. The new part is the uniform compactness argument combined with the exact strict two-target scale and unit scalar/target separation results. Wang [arXiv:2611.40994v1](https://arxiv.org/html/2611.40994v1), Q6.3 asks for arbitrary strictly positive definite covariances, not a compact subclass; the result does not answer all of Q6.3. The earlier exact initial-response script in block 1 provides raw Gaussian coefficient controls for (2). No numerical approximation is used in the localization theorem. No matching compact-unit stability statement located in the targeted source check; not a claim of priority.
