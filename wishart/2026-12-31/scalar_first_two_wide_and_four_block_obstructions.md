# New sharp failures beyond the three-block scalar-first theorem

2026-12-31 second block. Internal analytic proof. This identifies why the newly proved scalar-first (1,k,1) result cannot be generalized indiscriminately, and classifies scalar-first full-Gram order at target maximum width two. Counterexamples are to fixed ordered conditioning/separation, not to the fully ungrouped product inequality.

## 1. Scalar-first with two maximal-width targets: sharp row threshold

Suppose the first block is scalar, there are at least two target blocks of largest width k≥1, all with prescribed positive real powers. Universal scalar-first conditional Loewner monotonicity holds at N≥k+1: after regression on X, fix residuals and consider variation of √x in the full physical row space of dimension N. Each regularized target determinant under a rank-one mean update reduces by Schur complement to a projected squared affine norm. Its logarithm is subharmonic because the projection onto the active N-dimensional space has effective trace at least N−k+1≥2, as in the previous affine theorem and Wang's row comparison. Products of positive powers are subharmonic; spherical averaging and residual averaging yield the stated sufficient result.

At N=k we construct an obstruction for **every pair** of positive powers p,q of the two k-wide targets. At a limiting singular row covariance, make their first k−1 columns identical standard Gaussian arrays U, with the last-column residual pair (V,W) independent of U and rowwise correlated with a strictly subunit residual correlation ρ. First X is independent of U, and its mean loads only the final columns, by scalar coefficients a,b. Then
```math
D_B^pD_C^q=D_U^{p+q}
\|P_U(V+aX)\|^{2p}\|P_U(W+bX)\|^{2q},
```
where P_U projects onto the complement of U's span, one-dimensional since N=k. Condition on X norm squared x. The orientation of U is Haar, independent of its Gram volume; P_U V and P_U W in their common unit normal direction are an ordinary scalar residual Gaussian pair (correlation ρ), independent in conditional law of U. The normal component of X is √(xT) up to sign, with T=the squared cosine of a uniform N-sphere direction, E T=1/N (T=1 if k=N=1). By the one-row scalar obstruction proved in Section 6 of scalar_first_all_real_powers.md, for any positive p,q choose a strictly SPD scalar pair residual covariance and direction (a,b) such that its conditional product ψ(s) has ψ'(0)<0. The averaged product at the above limiting covariance is a positive constant times E_T ψ(xT), with first derivative ψ'(0)/N<0. Additional other target factors may be independent, contributing positive constants.

Choose two positive x values giving a strict decrease. Replace the shared first k−1 columns of the second target by correlation √(1−ε²) with the first target plus ε times independent standard noise. For ε>0 the entire original covariance is SPD, and conditional expectations at the fixed x values converge as ε→0 by polynomial domination of Gaussian moments. The strict decrease survives. Hence scalar-first Q6.2 fails universally at N=k for at least two maximal-width targets, for any assigned positive real target powers. The exact row threshold for this class is k+1. This argument uses only the scalar-first one-row obstruction, not the previous nonunit saturation argument requiring a first wide conditioning block.

## 2. Full covariance scale order of two target determinants: an exact classification at N≥max(k,l)

Let B,C have widths k,l with N iid Gaussian rows and strictly SPD joint row covariance M. For any positive real p,q the joint moment H(M)=E[D_B^p D_C^q] is Loewner-nondecreasing as a function of the **whole covariance scale** whenever N≥max(k,l), except when N=k=l (equal saturated widths). The latter case fails universally for every positive real p,q.

For N≥max(k,l)+1 the sign follows directly by adding to the rows an independent variance-scaled scalar Gaussian times the proposed rank-one covariance direction; its radius conditional mean comparison is exactly the deterministic affine subharmonic argument above (m=N≥max width+1). For the **strict scale derivative**, the canonical-pair proof below also applies: both projection ranks are at least two. If the two pair means are changed in the common physical row variable, the logarithms of the projected squared norms have nonnegative Laplacian (projection rank≥2). The product Laplacian divided by the product includes the squared total log-gradient, strictly positive on an open residual set for any nonzero pair loading, since the jointly projected residuals have nonsingular Gaussian law on their respective subspaces. All second derivatives are locally integrable (norm powers in dimensions≥2, exponents>0, joint Gaussian tails). Thus averaging the half-Laplacian gives strictly positive scale derivative for the projected pair. When integrating surviving columns, monotone difference quotients and Fatou give a strict lower bound by this positive derivative; the overall scale derivative exists by Gaussian density smoothing. This avoids requiring a uniformly bounded conditional score near a deficient fixed minor.

It remains to handle the unequal saturated case, say N=k>l. Whiten each target block and use SVD of the cross covariance, so matched coordinate pairs have correlations ρ_i∈[0,1) and are independent of all other matched pairs and unmatched coordinates. Sign changes of each matched pair, and of each unmatched column, preserve the Gaussian law and both determinant readouts. Consequently the first covariance differential has no cross terms between distinct canonical pairs: the symmetric gradient is block diagonal in these canonical pairs and unmatched single columns. It is enough to prove positivity for a PSD rank-one covariance increment supported in a single pair. Condition on all surviving columns outside the pair, independently of the pair's Gaussian residuals. Schur determinant factors become
```math
D_{B'}^pD_{C'}^q\|P_{B'}b\|^{2p}\|P_{C'}c\|^{2q}.
```
The two projection ranks are 1 and m=N−l+1≥2. In orthonormal projection coordinates these are a scalar and an m-vector norm. The cross covariance is the canonical pair scalar correlation times a fixed overlap vector w, with ||w||≤1. After rescaling their variances, the normalized moment factor is
```math
\phi(\lambda)={}_2F_1(-p,-q;m/2;\lambda),\quad
\lambda=\rho_i^2\|w\|^2.
```
The scalar determinant-tilt derivation of the two-minor formula applies directly to the scalar projected coordinate; the m−1 uncorrelated vector components contribute independent χ²_{m−1} and give this shape m/2 (not 1/2). For varying residual pair covariance, with standardized rank-one direction (u,v), the normalized derivative quadratic has diagonal coefficients p−λr and q−λr with r=φ'/φ, and off-diagonal rρ_i||w||² in absolute value ≤r√λ. The strict scalar scale barrier proved in scalar_first_hypergeometric_scale.md (shape m/2≥1) therefore makes it positive definite for ρ_i²<1. Average with nonnegative Schur determinant weights; these are positive almost surely. Unmatched columns are independent of survivors/other target and their variance derivative is strictly positive by determinant rescaling. This proves the unequal saturated case at each SPD base scale and hence along every PSD increment.

For N=k=l, the shared-column construction above shows failure of covariance-scale monotonicity: the scalar-first conditional ψ decreases near zero, so the derivative under a small Gaussian rank-one variance increment is negative. Or compare at two small scale-increment values at the singular limit and transfer strict decrease by SPD perturbation. A mean value point along that finite SPD segment then gives an actual SPD covariance with negative directional derivative. That yields the stated necessary exception and requires no differentiation in the singular covariance. At N=k=l=2 even unit powers give explicit strict SPD examples (canonical cross correlations both 9/10, rank-one increment in one matched pair in opposite directions): the normalized derivative scores for (p,q)=(1,1),(2,1),(2,2) are −25540/45883, −2139/10801, and −467506360/877615121, checked by raw real Gaussian moments.

Consequences via Zhao's scale-calibration and initial-response identities (Eq. 2.5, 2.7–2.9 of arXiv:2612.13579v1): if target widths differ or N exceeds both, a first scalar with exponent 0<h≤1 can always be separated from the two determinant targets using the positive Bernstein/Laplace representation. Every first determinant power also has positive local first separation near independence (strict two-scale response). If N=k=l, choose the negative SPD directional derivative and make the first scalar cross covariance sufficiently small in that direction: first scalar separation actually fails for **any positive first exponent** by the initial response, not just full conditional order. The two-target scale theorem does not settle scalar-first conditional monotonicity at unequal saturated widths with both wider than one and arbitrary positive first exponent. Nor does it rule out a wide-first order for the equal saturated triple.

## 3. A single width-two target and two scalar targets: failure at two rows for every positive real exponent tuple

The one-wide/one-scalar result from this block cannot be extended to arbitrary additional scalar columns, even with all target exponents equal to 1. We show the stronger failure for *any prescribed* powers p,h_1,h_2>0 at N=k=2, using a small-obliqueness exact scale derivative.

At a limiting Gaussian covariance, B is standard N×k with N≥k and the scalar target group Z=B C with columns c_1,c_2 (linearly independent), with ξ_j=0. Add a rank-one covariance increment s corresponding to an independent standard scalar column X:
```math
B_s=B+\sqrt{s}Xu^T,\qquad Z_s=BC+\sqrt{s}Xb^T,\qquad \delta=b-C^Tu.
```
Put d=N+2p, W=C^TC. Let F_d(W) be the expectation of the product of scalar squared-norm powers h_1,h_2 for a 2×2 Wishart Gram of degrees d and scale W (d need not be integer). Tilt the B_s marginal by its determinant power, so B_s^TB_s has Wishart degrees d and scale V_s=I+suu^T, and the normalization changes by det(V_s)^p. Gaussian regression of X on B_s gives
```math
Z_s=B_s(C+s V_s^{-1}u\delta^T)
 +\sqrt{\frac{s}{1+s\|u\|^2}}G\delta^T,
```
with independent standard real N-vector G. The effective scalar Gram covariance from the deterministic loadings on the tilted B_s is W+s(bb^T−δδ^T)+O(s²).

Let f(R)=R_1^{h_1}R_2^{h_2} be the scalar diagonal Gram product, and (d_j=E_d[\partial_j f]/F_d(W)). The actual additional scalar Gaussian noise is in **N** physical row directions, whereas the tilted Gram comparator has shape **d**. For a column noise direction δ, its row Laplacian contribution is E[N∑δ_j² f_j+2∑δ_iδ_j S_ij f_ij]. The Wishart covariance differential at shape d has identical formula with d in place of N (verify on Laplace tests, or Zhao Eq. 2.9 formal marginal response; then regularize the powers). Therefore the normalized full scale derivative at s=0 is exactly
```math
\mathcal S=p\|u\|^2+DF_d(W)[bb^T]/F_d(W)
-2p\sum_{j=1}^2\delta_j^2 d_j.\qquad (1)
```
An equivalent transform check: let R_s=sδδ^T/(1+s||u||²) and W_s=C_s^TV_s C_s for C_s=C+sV_s^{-1}uδ^T. By conditional Gaussian Laplace tilt and marginal determinant-tilted Wishart law, the normalized scalar Gram Laplace transform is exactly det(I+2 R_s A)^p det(I+2(W_s+R_s)A)^(-d/2). At zero, its derivative is the covariance response of the d-row Wishart plus the factor 2p tr(δδ^T A); moving this latter multiplication to the readout yields −2p∑δ_j² f_j, the same formula (1). This derivative exists also for arbitrary positive fractional h_j: at the linearly independent c's the scalar Gram law has a bounded local Gaussian-dominated density in actual physical rows under determinant tilt. The diagonal second derivatives of norm powers are locally bounded by constant times R_j^{h_j−1}, and mixed terms by R_i^{h_i−1/2}R_j^{h_j−1/2}; these are locally integrable in N≥2. On the formal d-dimensional Gram the same integrability follows by comparison of the SPD scale to a multiple of the identity in the Wishart density (d=N+2p>2 in the case needed). Thus regularizing R_j by R_j+ε and density differentiation / heat convolution gives (1) by dominated convergence; no derivative of a singular determinant factor is taken. The Gaussian density factor normalization supplies p||u||² exactly.

Now take N=k=2, c_1=e_1, c_2=ρ e_1+√(1−ρ²)e_2 with small positive ρ, and u=(1,1). Put a=d/2=1+p, t_j=u^T c_j, and choose b_j=−p t_j/h_j. Both scalars have unit marginal variance, W_{12}=ρ. Write φ={}_2F_1(-h_1,-h_2;a;ρ²) and r=φ'/φ. Then
```math
DF_d(W)[bb^T]/F_d(W)
=h_1b_1^2+h_2b_2^2+r(2\rho b_1b_2-\rho^2(b_1^2+b_2^2)),
```
and d_j=h_j/(2p+2h_j)+O(ρ²) (decreasing a scalar power by one in the hypergeometric moment formula; the ratio is analytic near zero). Also r=h_1 h_2/(1+p)+O(ρ²). Thus the non-cross terms of (1) sum to
```math
p(\|u\|^2-t_1^2-t_2^2)+O(\rho^2)
=-2p\rho+O(\rho^2),
```
and the cross term contributes 2p²ρ/(1+p)+O(ρ²). Consequently
```math
\mathcal S=-\frac{2p}{1+p}\rho+O(\rho^2)<0
```
for sufficiently small positive ρ, for **every** prescribed p,h_1,h_2>0.

Fix such a ρ; a sufficiently small finite s>0 gives strict decrease of the joint target moment at the limiting covariance. Add independent small Gaussian noise to the two scalar target columns, making the original target residual scale strictly positive definite. The strict decrease between the finite scales persists by continuity. Equivalently there is a strictly negative derivative at some SPD point on the segment. This contradicts universal scalar-first full Gram order (otherwise averaging ψ(sχ²_N) would be increasing under the rank-one scale increment); via Zhao's initial-response Eq. 2.5 it also contradicts universal first scalar separation for any prescribed positive first exponent, by making the first scalar cross covariance small along a strictly negative scale direction. Extra independent scalar targets multiply the example by positive constants. In contrast for N≥3 with target maximum width 2, the affine-circle/sphere subharmonic argument gives scalar-first comparison with all target powers. Therefore (1,2,1,1) has the exact scalar-first threshold N≥3 at arbitrary positive real powers; the same holds for one width-two target and two or more scalar targets. This is not a counterexample to some other Q6.3 ordering.

A simple fully finite SPD control with all target powers 1: B standard width 2, Z_1=B_1+2B_2+G_1, Z_2=B_1−2B_2+G_2, independent standard scalar residuals G_j. The target covariance is
```math
M=\begin{pmatrix}
1&0&1&1\\0&1&2&-2\\1&2&6&-3\\1&-2&-3&6
\end{pmatrix}.
```
Take first scalar regression loading v=(0,−1,1,−1). Direct exact Gaussian row Wick shows a negative x coefficient of E[D_B R_{Z_1} R_{Z_2}|X²=x], for two real rows. This fixture is separately replayed below; the negative derivative is not from a singular covariance limit.

## 4. Combined classification at width two and literature

For an ordered scalar first block at N=2 and target maximum width ≤2 (all positive powers):
- all scalar targets: yes (scalar circle argument);
- one width-two target alone: yes (two-block Anderson);
- one width-two target plus exactly one scalar: yes by the new all-real proof;
- two or more width-two targets: no by Section 1;
- exactly one width-two target plus two or more scalars: no by Section 3.
At N≥3 all these have full scalar-first order via the projected log-subharmonic sufficient criterion. This classifies the ordered scalar-first problem with maximal target width 2, not arbitrary first wide blocks.

Compare Wang [arXiv:2611.40994v1](https://arxiv.org/html/2611.40994v1) Questions 6.2/6.3, Lemmas 4.9 and 5.4: the generic sufficient row count is total width−1, and neither above sharp multi-target obstructions nor the unequal-width two-scale derivative follows from that sufficient bound. Genest–Ouimet–Richards [arXiv:2409.14512v1](https://arxiv.org/html/2409.14512v1) Theorem 3.1 gives the ordinary two-minor moment, not full scale order. Zhao [arXiv:2612.13579v1](https://arxiv.org/html/2612.13579v1), Eq. 2.5 and 2.9 (initial cross response and marginal Wishart scale response), supplies derivative identities; our specific scale classification and negative direction construction are the additional arguments. The source also gives covariance scaling lower-tail/grouped comparisons, a different question. No matching ordered width-two classification identified in a targeted search; no priority claim.

Reproducible exact scripts give the full two-row unit-power covariance and conditional polynomial control and canonical-pair negative derivative checks for integer exponents. The symbolic small-ρ expansion and independent raw singular-limit covariance derivatives support the real-exponent argument, not as substitutes for its analytic proof.
