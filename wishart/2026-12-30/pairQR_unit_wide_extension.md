# Even first width with one unit wide target: lifting determinant-value certificates by paired QR

2026-12-30, block 3. Dot autonomous exploration; internal analytic proof and exact finite replay, pending human review. This extends the finite *exponent* determinant-value certificate in [the two-row frontier](spectral_and_detvalue_fractional_frontier.md), not the full-Gram theorem.

## Statement

Let N iid centered real Gaussian rows have strictly SPD joint row covariance, partitioned into three blocks A (even width r≥2), B (any width k≥1) and scalar Z, with N≥max(r,k). Fix an arbitrary constant c_0≥0. For every h in the real interval [0,9] and for each additional integer h=10,…,16,

```math
d\longmapsto\mathbb E\left[\det(B^TB)(c_0+\|Z\|^2)^h\mid\det(A^TA)=d\right]
```

has a nondecreasing version for d>0. In particular the saturated four-row case r=k=N=4 now has determinant-value order for h=4,...,16, beyond its full-Gram failure at h>3. The previous spectral certificates already cover h=4,5,6, so the extension includes new noninteger powers above 3 as well as h=7,...,16. In other dimensions many cases already follow from the stronger full-Gram result. Here **h belongs to a stated continuous interval and additional finite set of integers**, but the conclusion is uniform for all strictly SPD covariances and all admissible even first widths and all wide target widths. This does not extend the full-Gram threshold; that theorem gives additional real-power results under different conditions. If k=1 the separate [even-width affine theorem](even_width_detvalue.md) covers all positive real scalar target powers.

## 1. Two-row blocks in the row frame

Whiten A to standard and regress (B,Z) on A, independently of the centered Gaussian residual array. Use the randomized paired QR of the [even-width theorem](even_width_detvalue.md):

```math
A=Q'R',\qquad D_A=\prod_i D_i,\qquad D_i=\det(C_i^TC_i).
```

The square two by two diagonal factors C_i are independent, and independent of all standard Gaussian upper offdiagonal blocks. For each i their law conditional on D_i is the ordinary standard square two by two Gaussian law at that determinant, independent of the Bartlett row degree. Complete Q' to a full orthogonal row frame. The projected residuals in this frame keep their original iid row law, independent of Q' and of all QR factors, since they are jointly centered Gaussian with row covariance equal to identity times their column covariance.

In this row frame, each active pair of rows of (B,Z), indexed by i, has the form

```math
(B_i,Z_i)=C_i(L_{B,i},L_{Z,i})+E_i^* .
```

Here the upper offdiagonal Gaussian blocks in that row pair enter linearly in E_i^*, together with the original residuals. Hence, after integrating those offdiagonal blocks, E_i^* has independent centered Gaussian rows with a strictly SPD column covariance (the original residual covariance plus a PSD loading contribution). It is independent of C_i and of all other row blocks and their diagonal factors. Row blocks below the r active rows just contain independent Gaussian residuals. This is where the centered regression assumption is used: fixed noncentral B offsets cannot be treated as centered Gaussian noise and are not covered by this extension.

Fix the other row blocks, leaving C_i and its independent two-row residual noise free to integrate at fixed D_i. Write the scalar readout as $`c_0+\|Z\|^2=c+\|Z_i\|^2`$, with fixed c≥0.

## 2. Cauchy–Binet and the three local row types

Expand the unit target determinant into the sum of squares of all k-row minors of B. Each such minor contains zero, one, or two rows from the active pair.

- **Zero active rows.** The minor square is fixed. Only a scalar squared norm (plus c) is tested on C_i, so the two-row affine radial lemma proves nondecreasing conditional expectation at D_i.
- **One active row.** For each fixed subset of k−1 other rows, group the two choices of the active row. The determinant with one additional row is a fixed linear form of that row (cofactor expansion), up to a row-order sign irrelevant after squaring. The sum of the two squares is a two-row scalar target squared norm. Its conditional product with $`(c+\|Z_i\|^2)^h`$ is an affine product of scalar squared norms. Conditional on the active residual array, the two-row radial lemma applies at fixed D_i, and averaging the residuals preserves order.
- **Two active rows.** Fix a subset of k−2 other rows. If its row rank is deficient, the minor vanishes identically. Otherwise choose an orthonormal column frame U for their orthogonal complement in R^k (dimension two). By Schur complement, the squared minor is

```math
\det(RR^T)\det[(B_i U)^T(B_i U)],
```

where R is the matrix of the k−2 fixed rows. The empty row subset has determinant 1. The factor det(RR^T) is a positive fixed constant. The two-column B_i U and scalar Z_i are now precisely a two-row/two-column-first/two-column-target/scalar centered Gaussian regression model. The residual covariance remains strictly SPD by compression of the original strictly SPD regression covariance. The loading matrices can be arbitrary real; conditioning on D_i has the same regression law as the two-row affine first matrix. Use the exact certificate in [the two-row frontier](spectral_and_detvalue_fractional_frontier.md) for target wide exponent 1 and every scalar integer exponent 1 through 16, and the [shifted Taylor remainder continuation](taylor_remainder_detvalue.md) for every scalar real exponent 0<h≤9 and c≥0. For scalar exponent zero, the conditional mean of a unit target determinant is already Loewner-monotone by the noncentral mixed-minor expansion (or the two-block result). For integer h≤16 expand $`(c+\|Z_i\|^2)^h`$ by the binomial theorem, with nonnegative weights; for real h≤9 use the proven two-row result including the shift c directly. Thus the entire conditional moment is nondecreasing in D_i for the stated exponent set.

Every row subset is accounted for exactly once (the one-row grouping uses distinct choices). Since all the constants are nonnegative, summing proves conditional monotonicity in D_i with the other rows fixed and its own Gaussian noise averaged.

## 3. Aggregate the independent block determinants

Average the other blocks at their fixed diagonal determinants $`D_l`$, l≠i. The row-block independence from step 1 ensures this averaging law does not depend on D_i. Therefore the conditional expectation given the full tuple $`(D_1,\ldots,D_{r/2})`$ is coordinatewise nondecreasing. Each log D_i is the sum of two independent log chi-squares with positive degrees of freedom, hence a log-concave variable; the log D_i are independent. Apply Efron's theorem to their sum log D_A as in the [even-width affine proof](even_width_detvalue.md). This proves the statement. Nonnegative unbounded tests may be truncated for Efron's theorem, followed by monotone convergence. The constant whitening factor on the original first determinant preserves the order.

## 4. Limits and relevance

The result lifts the two-row continuous conditional-value interval and the additional finite discrete family to unbounded admissible even first widths and arbitrary unit wide target width. It does not infer an interval of real scalar exponents or all integer h from a finite integer-power certificate. The shifted real-power theorem comes from a different Taylor-remainder argument; a general fractional-power shift cannot be replaced by the same finite positive binomial expansion. For arbitrary **fixed noncentral** offsets in wide B, the two-row centered theorem is not applicable (the critical two-variable circular radial method is not monotone for an arbitrary real 2×2 affine determinant with offsets). Odd saturated first widths and multiple nonunit wide targets remain unresolved by this argument.

The target here is a **conditional determinant-value order**, which is distinct from Wang Q6.2 (full Gram) and Q6.3 (sequential product separation). The ordinary increasing-first-test comparison for all widths and positive scalar real exponent with one unit wide target is already in [December 29](../2026-12-29/increasing_first_test.md). This stronger conditional comparison is not a new ordinary product inequality.

## Literature and replay

Haoming Wang, *A subharmonicity principle with applications to product inequalities*, [arXiv:2611.40994v1](https://arxiv.org/html/2611.40994v1), Questions 6.2/6.3 and Lemmas 5.3–5.4; his full-Gram subharmonic order and general sufficient row threshold have different hypotheses. Bradley Efron's independent log-concave sum theorem, as stated in Saumard–Wellner, *Log-Concavity and Strong Log-Concavity: a review*, [arXiv:1404.5886](https://arxiv.org/pdf/1404.5886), Theorem 6.1 and Proposition 6.3, is the independent aggregation mechanism. Genest–Ouimet–Richards [arXiv:2311.00202v3](https://arxiv.org/html/2311.00202v3) on eigenvalue MTP2 and Zhao [arXiv:2612.13579v1](https://arxiv.org/html/2612.13579v1) on covariance-path order do not themselves imply this conditioned determinant-value comparison. Standard Cauchy–Binet, Schur complement and Gaussian regression are not new; the combination with paired QR and the finite scalar-power conditional certificate is the specific extension. No priority claim.

[Exact active-row minor decomposition and two-row real/phase replay](../../reproduce/2026-12-30-critical-rows/block3/verify_pairQR_unit_wide.py) uses finite rational examples. The proof applies to all stated SPD covariances independently of those examples.
