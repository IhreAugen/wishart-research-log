# What conditional spectral order does and does not imply

2026-12-30, block 1. Companion to [conditional determinant order](conditional_determinant_order.md). Exact counterexample plus affine sufficient row threshold and rank reduction. Internal proof, not human-reviewed.

## 1. Affine target functions above an effective-width threshold

Let A be an N by r standard real Gaussian matrix. Define target matrices $`T_j=AL_j+E_j`$` of widths `$`k_j`$`, with fixed arbitrary loadings and offsets and fixed PSD `$`M_j`$, and

```math
H(A)=\prod_j\det(M_j+T_j^TT_j)^{p_j},\qquad p_j>0.
```

Let d be the largest target width. If $`N\ge r+d`$`, the conditional expectation of H given all **ordered eigenvalues** of `$`A^TA`$` is coordinatewise nondecreasing. Consequently `$`E[H\mid\det(A^TA)=z]`$ is nondecreasing in z by our conditional-spectrum theorem. This includes arbitrary deterministic noncentral offsets, not merely centered residuals. Scalar/trace-norm targets with nonnegative additive constants need only N≥r+1 (including trace targets of arbitrary column width by completing the square).

Proof: fix the singular spectrum and the right singular frame, and all but one left singular vector. Under the isotropic conditional SVD law the remaining left vector is uniform on a sphere in their common orthogonal complement L of dimension $`m=N-r+1`$`. This conditional Stiefel law follows from left/right orthogonal invariance; one may choose independent Haar frames with standard sign redundancy. Vary the remaining singular value by writing its contribution as `$`u l_j^T`$`, with u ranging in L and radius equal to that singular value. A target's other row contributions are then fixed. Augment the target by the fixed rows of `$`M_j^{1/2}`$` (or a square root of `$`M_j+\epsilon I`$ to guarantee full rank). Right-rotate its columns to put its varying loading in the first column. The other k_j−1 augmented columns are fixed. The Schur formula for its Gram determinant is a nonnegative constant times

```math
q(u)=\|P_{\perp}(a u+e)\|^2
```

in the augmented array, where P_perp projects away the fixed columns and the active L is embedded in the original physical rows. Add a positive regularization to q; it is removed by dominated convergence. With $`Q=P_LP_\perp P_L|_L`$`, `$`0\preceq Q\preceq I`$` and `$`\mathrm{tr}Q\ge m-k_j+1\ge2`$`. The Laplacian of `$`\log(q+\epsilon)`$ in L satisfies

```math
\Delta\log(q+\epsilon)
=\frac{2a^2\mathrm{tr}Q}{q+\epsilon}
-\frac{4a^2\|P_LP_\perp(a u+e)\|^2}{(q+\epsilon)^2}\ge0,
```

using the bound on the projected squared norm by q. The product of positive determinant powers is subharmonic because its logarithm is subharmonic; the spherical mean is nondecreasing in the singular value. Integrate over all fixed frames, then remove regularization. For a zero varying loading the corresponding term is constant. For trace norms the quadratic is a scalar multiple of a squared distance plus a nonnegative constant on L, hence m≥2 suffices. The ordered-eigenvalue domain poses no problem: the singular-frame expectation is defined for every positive vector and symmetric under permutations; prove coordinatewise monotonicity in this larger domain. Conditioning on the ordered spectrum and taking its stochastic comparison now proves the determinant-level statement.

This uses the same subharmonic mechanism as Wang arXiv:2611.40994v1 Sections 4–5 and our 2026-12-29 maximum-width conditional proof. The new addition is the conditional determinant order and the direct handling of fixed offsets. In centered Gaussian regression the earlier full-Gram sufficient threshold also implies this determinant-level result.

**Loading rank refinement for fixed offsets.** If the joint row loading matrix $`(L_1,\ldots,L_s)`$` has rank a<r, rotate A so the inactive r−a columns do not enter H. Write its determinant as `$`D_{\rm act} Q`$`, where the active Gram determinant has width a, and the independent Q is a product of chi-squares with degrees N−a,…,N−r+1. This holds by the conditional Gram–Schmidt factorization even though the projection depends on the active block. Both `$`\log D_{\rm act}`$` and `$`\log Q`$` are sums of independent log chi-squares, hence log-concave densities (log chi-square density has log equal to a linear function minus exp; convolution preserves logconcavity). If N≥a+d, the active result makes the expectation of H given `$`D_{\rm act}`$` nondecreasing; Efron's independent-sum monotonicity applied to the two logs makes the expectation given `$`D_{\rm act}Q`$ nondecreasing. The r=1 or a=0 trivial cases are handled directly; Q=1 when a=r. In particular at saturated N=r, scalar and trace targets with any fixed offsets have conditional determinant-value monotonicity whenever a≤r−1. This does not resolve full loading rank a=r.

## 2. Exact obstruction: even the eigenvector-averaged target fails separate spectral monotonicity at 2 rows

Let A be standard 2 by 2, and define three scalar target columns $`B_j=A l_j+\eta_j`$, with

```math
l_1=(0,-1)^T,\quad l_2=(1,0)^T,\quad l_3=(-1,-1)^T.
```

There are two versions of the obstruction.

- Deterministic offsets $`e_1=(0,-2)^T`$`, `$`e_2=e_3=(0,2)^T`$`. Average `$`\prod_j\|Al_j+e_j\|^2`$ over the left and right singular frames at squared singular values x,y. The result is

```math
H_{\rm aff}(x,y)=\frac18(x^3+y^3)+\frac78 xy(x+y)+\frac92(x^2+y^2)-5xy+64.
```

Its derivative in x at x=1/4,y=1 equals −181/128. Thus the previous one-wide affine theorem cannot be upgraded to coordinatewise spectrum monotonicity at N=r, even with three unit target powers.

- **Centered SPD Gaussian regression**, with independent rows of the 3-vector eta distributed as $`N(0,C)`$, independent of A, and

```math
C=2cc^T+\frac1{100}I_3,\qquad c=(-1,1,1)^T.
```

This is strictly SPD, so the complete row covariance for (A,B) is strictly SPD by its regression Schur complement. Averaging the same product over the residuals and singular frames gives

```math
H_{\rm cent}(x,y)=\frac18(x^3+y^3)+\frac78 xy(x+y)
+\frac{1809}{400}(x^2+y^2)-\frac{989}{200}xy
+\frac{201}{1250}(x+y)+\frac{48240601}{125000}.
```

At x=1/4,y=1 its x derivative is −94961/80000 <0. This is a failure of monotonicity *after* averaging the first Gram over its eigenvector frame. It is strictly stronger than exhibiting a single unfavorable mean Gram orientation, but not a counterexample to monotonicity conditioned on the single determinant value.

**Exact derivation.** Complexify the two physical rows, set $`z_1=A_{11}+i A_{21}`$`, `$`z_2=A_{12}+iA_{22}`$`, and `$`u=(z_1+i z_2)/2`$`, `$`v=(z_1-i z_2)/2`$`. On fixed singular values s,t (x=s²,y=t²), the radii squared of u,v are (s+t)²/4 and (s−t)²/4, in either order with equal probability; their two phases are independently uniform due to the double rotation of a real 2×2 matrix. A scalar target becomes `$`(l_{1j}-i l_{2j})u+(l_{1j}+i l_{2j})v+\zeta_j`$`. The product is the squared modulus of the product of three affine linear polynomials. Average its two circle phases, then residual complex Gaussian monomials with Wick covariance `$`E\zeta_i\bar\zeta_j=2C_{ij}`$. For deterministic offsets the residual is simply the fixed complex number. For centered residuals all imaginary parts cancel in conjugate pairs. Expand the symmetric radius polynomial at s,t. An independent real replay fixes the left frame (permitted by centered residual row invariance), writes the right frame as a uniform real planar rotation, and calculates every raw polynomial term from real Gaussian Wick and circle angular moments. All four complete spectral polynomials for residual perturbations δ=0,1/100,1/10,1 match exactly. The strictly SPD δ=1/100 value is the one used here.

**Check the distinction with conditional determinant-value monotonicity.** For real N=r=2 the conditional trace is $`T=x+y=2g+E`$`, where `$`g=\sqrt{xy}`$` and `$`E\sim\mathrm{Exp}(1/2)`$` independent of g. Write `$`H_{\rm cent}`$ in T and xy=g² and integrate E to get

```math
E[H_{\rm cent}(x,y)\mid xy=g^2]
=2g^3+\frac{81}{10}g^2+\frac{53127}{1250}g+\frac{53553301}{125000}.
```

This is strictly increasing for g>0. Thus all three distinctions are visible in one exact fixture: the single determinant-value comparison survives, the separate spectrum comparison fails, and the full Gram Loewner comparison cannot hold (otherwise its common-Haar average would be increasing). It is consistent with the earlier two-row critical angular theorem; the new spectral-order theorem alone is insufficient to recover it. Do not present this as a failure of Q6.3.

The initial bounded search was for fixed affine offsets, followed by greedy factor/entry reduction, then the centered residual lift. No hidden selection for the final exact sign; the search log and additional δ controls are retained. The finding rules out the tempting route of using pointwise spectrum monotonicity to prove the complete saturated case. It does not rule out a more refined coupled spectral path, such as the exact two-dimensional fixed-difference path.

## 3. A structural covariance-rank compression (centered regression only)

For arbitrary disjoint Gaussian sample blocks A_i of widths r_i, whiten each block (determinant scales are deterministic); let a_i be the rank of the concatenation of its whitened cross-covariances with all other blocks. Rotate coordinates in each block so its first a_i columns span that image and the remaining columns have zero cross-covariance with everything outside their own block. All inactive columns are standard independent Gaussians, jointly independent of every active block and each other. Given the active matrices X_i, take the projected inactive columns onto their orthogonal complements. The determinant identity gives

```math
D_i=\det(X_i^TX_i)\,Q_i
```

up to the deterministic whitening scale. Conditional on the active matrices, Q_i has the central Bartlett law of width r_i−a_i in N−a_i dimensions, independent across i, and this conditional law is independent of the active matrices. Thus the Q_i are jointly independent of the full active array. Empty active block means determinant 1; empty inactive block means Q_i=1. N≥max r_i assumed.

This is a joint distribution factorization, not only an identity of moments. For all positive real powers, every grouped or successive separation inequality is **equivalent** to the same inequality for the active widths. For arbitrary nonnegative first determinant tests one can average independent Q_i to preserve monotonicity and transfer a sufficient comparison. If an original full Gram conditions the target, Gaussian regression only uses its active principal sub-Gram; target inactive factors give constants as above. Hence previously proved Q6.2 thresholds use active widths, N≥a_first+max target a_i (empty independent blocks irrelevant), rather than nominal widths. Together with part 1 of the companion theorem, conditional target moments given the full first determinant are increasing wherever this active-width sufficient threshold holds. For Q6.3, the ascending active-width order suffices for N≥largest active width plus third largest active width (if ≥3 nonempty), or when at most one active block has width>1 at N≥2 and N≥max r_i by the previous one-wide theorem. This can cover several wide blocks with all nonunit exponents at the original minimal row count under structurally low-rank cross-covariances. It is not arbitrary SPD cross structure; individual pairwise rank-one cross-covariances do not imply the concatenated rank is one (different directions can span the block). This is an elementary general reduction by Gaussian projection and Bartlett decomposition, not a priority claim.

## References and reproducibility

Main source Wang arXiv:2611.40994v1 Questions 6.2/6.3; his full-Gram order is stronger than the spectral frame average. Our existing 2026-12-28 and 2026-12-29 counterexamples are retained. The deterministic fixed-offset 2×2 proof in [December 29 one-wide separation](../2026-12-29/one_wide_separation.md) already implies determinant-value monotonicity there; the centered spectral counterexample is specifically a failed stronger proof route, not a contradiction. Efron's independent-sum theorem: Pellerey & Navarro, TEST 2022, DOI 10.1007/s11749-021-00789-5 Prop. 1.1 and Saumard–Wellner arXiv:1404.5886 Section 6. For grouped comparisons Zhao arXiv:2612.13579v1 §3 remains a different rescaling problem. Numerical spectral quadrature and exact phase/Wick scripts are separate; neither is the proof of the general stochastic order.
