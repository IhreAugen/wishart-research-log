# Even conditioning width: determinant-value monotonicity for arbitrary affine scalar and trace products

2026-12-30, block 3. Dot autonomous exploration, internal analytic proof pending independent human review. This extends the two-row determinant-value comparison of [December 29](../2026-12-29/one_wide_separation.md) to **every even conditioning width**. It does not assert full-Gram or spectral-coordinate monotonicity, which can fail at saturation.

## Theorem

Let A be an N by r standard real Gaussian matrix, with N≥r and r even, r≥2. Let

```math
D=\det(A^TA),\qquad
H(A)=\prod_{j=1}^s\left(c_j+\|A L_j+E_j\|_F^2\right)^{p_j},
\qquad c_j\ge0,\quad p_j>0,
```

where the target dimensions are arbitrary finite integers, the loading matrices and offsets are fixed arbitrary real matrices of compatible sizes, and the number of factors is finite. Then the conditional expectation of H given D=d has a nondecreasing version in d>0. Thus the conclusion also holds for centered SPD Gaussian regression targets whose arbitrary correlated Gaussian residual offsets are independent of A: condition on those residuals, then average. The first covariance may be arbitrary SPD by whitening and constant determinant rescaling.

The same result holds with each positive power replaced by a continuous nonnegative nondecreasing test $`f_j`$ of polynomial growth, positive on (0,infinity), for which $`t\mapsto\log f_j(e^t)`$ is convex. In the circle-average step, the log of each regularized squared affine norm is subharmonic, composition with a convex nondecreasing function preserves subharmonicity, and exponentiating the sum preserves the property. Regularize by adding a positive constant and use continuity and polynomial domination when removing it. No assertion is made for arbitrary nondecreasing target tests lacking geometric convexity.

This is stronger than the increasing-first-test covariance inequality previously proved for all r. At odd r and N=r with full loading rank, the present method leaves a one-column diagonal block; we do not claim the stronger determinant-value comparison there. For N≥r+1 the previous spare-direction spectral theorem already supplies the result, and the earlier inactive-column reduction addresses rank-deficient loadings.

## 1. Block-randomized QR

Use the thin QR decomposition A=QR, Q with orthonormal columns and R upper triangular with positive diagonal. Q is Haar on the Stiefel manifold and independent of R. Its squared diagonal entries are independent chi-squares with degrees N,N−1,...,N−r+1; offdiagonal entries are independent standard normals and independent of the diagonal. This is the standard real Bartlett/QR factorization.

Partition the r columns and corresponding R row indices into r/2 consecutive pairs. The two by two diagonal block R_ii is the triangular Bartlett factor of a two-column Wishart Gram with row count

```math
m_i=N-2(i-1)\ge2.
```

Take independent Haar orthogonal two by two matrices O_i, independent of (Q,R), and let O be their block-diagonal direct sum. Set Q'=Q O^T, R'=O R. A=Q'R' holds exactly. Conditional on O,R, Q' retains its original Haar Stiefel law, so it is independent of O,R and hence of R'. The diagonal block C_i=O_i R_ii is square and left orthogonally invariant, with Gram C_i^TC_i distributed as W_2(m_i,I). The upper offdiagonal blocks O_i R_ij are still independent matrices with iid standard real Gaussian entries, jointly independent of all C_i: condition on the entire O and diagonal factors and use invariance of their original independent Gaussian blocks. Thus all C_i, all offdiagonal blocks and the frame Q' are mutually independent.

For a standard real 2×2 Gaussian matrix C, its Gram has law W_2(2,I) and conditional orthogonal factor Haar. The density of W_2(m_i,I) relative to W_2(2,I) is a constant times det(S)^((m_i−2)/2). Therefore the law of C_i relative to the standard 2×2 Gaussian law has density proportional to det(C_i^TC_i)^((m_i−2)/2). In particular its law conditioned on its squared determinant

```math
D_i=\det(C_i^TC_i)>0
```

is the **same as the standard two-row square Gaussian conditional law**, since the tilt is constant at fixed D_i. The D_i are independent and their product is D, because R' is block upper triangular and Q' is an isometry. In distribution, each D_i is the product of independent chi-squares with degrees m_i and m_i−1.

## 2. Condition on the diagonal block determinants

Fix Q', all offdiagonal blocks, and the other diagonal blocks C_l (l≠i). Each affine target has dependence on C_i only in the two-dimensional physical subspace associated with the i-th pair of columns of Q'. Decompose the Frobenius norm into this subspace and its orthogonal complement. Thus H as a function of C_i has exactly the form

```math
\prod_j (c'_j+\|C_i L_{j,i}+E'_j\|_F^2)^{p_j},\quad c'_j\ge0,
```

where the primed constants and offsets are fixed by the conditioning. The two-dimensional complex radial comparison from [December 29, critical base r=N=2](../2026-12-29/one_wide_separation.md) applies also to Frobenius/trace targets: at fixed smaller complex squared radius and its phase, increasing the absolute determinant raises only the other squared radius; each squared Frobenius norm as a function of the remaining complex variable is a nonnegative constant plus the squared norm of an affine similarity, so the product of positive powers is subharmonic and its circle mean is nondecreasing. As the determinant tilt does not affect the conditional law, this proves that the conditional expectation of H with respect to only C_i is nondecreasing in D_i.

The independent blocks are essential. Integrating the other C_l at their fixed D_l, then the independent Q' and offdiagonal blocks, preserves this monotonicity in every coordinate. Consequently there is a coordinatewise nondecreasing version

```math
\Phi(d_1,\ldots,d_{r/2})=\mathbb E[H\mid D_1=d_1,\ldots,D_{r/2}=d_{r/2}].
```

One may use explicit independent exponential minimum, fair ordering and circular phases in each conditional 2 by 2 block. They also give locally continuous versions and polynomial growth bounds in the positive d_i (all target exponents are finite and the shifts and offdiagonal blocks have Gaussian moments); this justifies using the conditional expectations at arbitrary positive values.

## 3. Efron conditional-product comparison

Each X_i=log D_i is a sum of two independent log chi-square variables. For any positive degree of freedom the log chi-square density is log-concave: its logarithm is a linear function minus an exponential. Convolution preserves log-concavity. The X_i are independent, log-concave, and log D is their sum.

Apply Efron's independent-sum monotonicity theorem to the coordinatewise nondecreasing function of X_i given by Phi(exp(X_i)). For its nonnegative unbounded values, apply the theorem first to bounded increasing truncations and then use monotone convergence. This proves that E[H|log D=s] is nondecreasing in s, hence the desired theorem. The natural density version is finite and continuous at any finite log determinant: conditional joint log density is restricted to its fixed-sum hyperplane; all log chi-square product factors have faster-than-exponential positive tails (e.g. a product exceeding a threshold requires at least one chi-square to exceed its square root). On this hyperplane a coordinate tending to negative infinity forces a different coordinate to positive infinity. Gaussian angular and offset averages grow at most as powers of exp(X_i). These bounds ensure local domination in the sum variable. Alternatively the monotone version suffices for the claimed result.

## 4. Why the construction stops at odd saturation

A singleton block of size one in block QR produces a signed one-dimensional diagonal variable with conditional law supported on the two points of a given squared radius. The circle subharmonic proof uses **two** real directions. At size one, an increasing radius need not increase an affine product of squared norms: for two nonzero opposite offsets the function (x²−a²)² decreases over 0<x²<a². Therefore simply grouping into pairs and leaving a singleton would not establish coordinatewise Phi monotonicity. This is a failure of the intervening proof step, not a counterexample for the full odd-width conditional determinant moment. Similarly, with a wide target determinant even the fixed-offset two-dimensional radial comparison is false, so the present theorem is for affine scalar/trace products only.

For inactive loading columns, the [rank-reduction result](spectral_limits_and_rank_reduction.md) still applies; no full-rank odd saturated assertion is made.

## 5. Literature, exact replay and scope

- Bradley Efron, *Increasing properties of Pólya frequency functions*, Ann. Math. Statist. 36 (1965), 272–279; Adrien Saumard and Jon A. Wellner, *Log-Concavity and Strong Log-Concavity: a review*, [arXiv:1404.5886](https://arxiv.org/pdf/1404.5886), Theorem 6.1 and Proposition 6.3: independent log-concave variables conditioned on their sum. We use this published result, not a new Efron theorem.
- Haoming Wang, *A subharmonicity principle with applications to product inequalities*, [arXiv:2611.40994v1](https://arxiv.org/html/2611.40994v1), Lemma 5.3 and Q6.2/6.3. Wang's circular subharmonic principle and ordinary Bartlett factorization are ingredients. The new combination is the independently randomized 2×2 diagonal QR blocks and their unchanged tilted conditional laws, then Efron's theorem. This is a conditioned determinant-value statement, not the full-Gram monotonicity question.
- Christian Genest, Frédéric Ouimet and Donald Richards, [arXiv:2311.00202v3](https://arxiv.org/html/2311.00202v3), Thm. 3.31 and Sect. 4: MTP2 association of Wishart eigenvalues; this alone does not prove affine product monotonicity conditional on a determinant. Guangqian Zhao [arXiv:2612.13579v1](https://arxiv.org/html/2612.13579v1) Sect. 3: cross-covariance scale comparisons, a different question. Search on Dec 30 did not reveal an exact prior result for this even-width condition; priority not established.

The exact block-phase polynomial and independent original real Gaussian/Wick replay in [verify_even_width_detvalue.py](../../reproduce/2026-12-30-critical-rows/block3/verify_even_width_detvalue.py) test 13 finite affine fixed-offdiagonal raw real Wick replays in r=4,6, 2 full original 4×4 Gaussian versus randomized block-QR moments, and the associated positive phase polynomials and fractional determinant tilts. These checks supplement the general conditional-law argument; the proof does not depend on polynomial powers or simulation.
