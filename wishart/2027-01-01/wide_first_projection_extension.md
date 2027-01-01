# From scalar-first to some genuinely matrix-valued first Gram comparisons

January 1, 2027 second research block. Analytic extensions of the new differential and rank-slack results, not an assertion of every first-wide case. These reductions permit arbitrary regression rank on the first block, not merely rank-one concatenated loadings.

Let the first block have width r, larger target width k, smaller target width ell<k. Let N>=max(r,k) real Gaussian observations with SPD joint row covariance, target powers p,q>0. The conditional moment G(S)=E[D_B^p D_C^q|X^TX=S] is continuous for SPD S. We obtain:

1. For **p=1**, G is Loewner-nondecreasing whenever N>=max(k,r+ell), with arbitrary smaller q>0. In particular if k>=r+ell the entire admissible range N>=k is covered. For ell>=2 this improves the generic total-width-minus-one row threshold and the easy individual-target bound N>=r+k; earlier scalar-target (ell=1) results in December are often stronger and are not superseded.
2. At the **minimum row count N=k**, if k>=r+ell then G is Loewner-nondecreasing for every real p>=1/2 and q>0. If k>=r+ell+1, all positive real p,q are covered. This assertion at N=k is separate from the admissible-range theorem for p=1; it does not automatically prove all intermediate N when p!=1 and N<r+k. If N>=r+k, ordinary projected logarithmic subharmonicity handles every pair of powers (already implicit in Wang Lemma 5.4 via its individual-dimension condition).

## 1. Reduce a Loewner comparison to a scalar mean shift in M=N-r+1 rows

It is sufficient to compare positive definite S to S+vv^T, then add a finite sum of rank-one increments. Whiten/rotate the first block columns for this single comparison so that these two first-block Gram matrices are diag(a^2,1,...,1) and diag(b^2,1,...,1), 0<a<=b. Such invertible congruence exists by whitening S and rotating its normalized increment. This just changes deterministic regression loadings and preserves arbitrary positive definite residual row covariance. By the Gaussian conditional regression representation and row isotropy, evaluate the conditional target moment for a first sample matrix with nonvarying columns e_2,...,e_r and varying first column t e_1, t=a or b. Freeze physical rows 2,...,r of all residual target blocks (including their fixed deterministic means). These fixed rows are independent of the remaining M rows because the Gaussian residual rows are iid. The free rows have a rank-one mean shift y u^T in a width-M row space, with ||y||=t. Conditional on the fixed rows, free residuals remain centered jointly Gaussian and rotationally invariant across the M row coordinates. Thus the target conditional moment is represented by the free-sphere average with arbitrary fixed Gram additions A_B=F_B^TF_B, A_C=F_C^TF_C from the r−1 observed target rows. No assumption that first-block regression has rank one: the r−1 other directions are frozen in a single increment comparison.

## 2. Smaller shifted determinant as a log-subharmonic factor

For ell<M and any PSD matrix A_C, the function of y

```math
 \det(A_C+(F+yv^T)^T(F+yv^T))+\epsilon
```

has subharmonic logarithm. Indeed append fixed rows A_C^{1/2}, rotate columns to isolate the one shifting column, and compute determinant as the fixed squared wedge volume times the squared projection of the shifting affine column. The shift is in the M-dimensional row subspace L of the full augmented row space. Projection P away from ell−1 columns has at least M-ell+1>=2 orthogonal unit directions in L intersect range(P). The positive quadratic's Hessian restricted to L is proportional to T=P_L P P_L, a PSD contraction with trace at least 2. More explicitly for V(y)=epsilon+c||P(m+J y)||^2, with c>0, J the isometric injection into L, the logarithmic Laplacian is

```math
 \Delta\log V=\frac{2c\mathrm{tr}T}{V}-\frac{4c^2||J^T P(m+Jy)||^2}{V^2}\ge\frac{2c(\mathrm{tr} T-2)V+4c\epsilon}{V^2}\ge0.
```

The loading magnitude from rotating v is absorbed into c and the affine shift; if it is zero the determinant is constant. The inequality uses ||J^T z||<=||z|| for an isometry. The same applies to any nonsaturated proper wide subblock and no shift. If the unshifted columns are rank deficient, the full determinant is zero for every shift or follows by approximation. The Gaussian case has full rank almost surely.

When conditional on active wider residual E with M-1 free columns, the normal row of F|E is still centered independent Gaussian; the fixed Gram A_C simply adds to M(z) in the rank-one determinant lemma. Therefore the second property of `half_power_general.md`, even/nondecreasing in the normal coordinate, also holds for the shifted C determinant raised to any q>0. This extends **both** the half-power theorem and rank-slack theorem to a *shifted smaller* factor for ell<M, while the saturated wider determinant itself remains unshifted. For the rank-slack case only logarithmic subharmonicity is needed. Positive regularization and Gaussian polynomial domination are unchanged.

## 3. p=1, all row counts with M>ell

For fixed A_B rotate its eigenbasis. Its diagonal entries are nonnegative, and Cauchy–Binet / multilinearity gives

```math
 \det(A_B+B^TB)=\sum_{I\subseteq\{1,\ldots,k\}}\left(\prod_{i\notin I}a_i\right)\det(B_I^TB_I).
```

Here B is the free M-by-k target. Terms with |I|>M vanish as the free Gram is rank<=M. Terms with |I|<M give log-subharmonic determinants as functions of free y; multiply by the smaller shifted q-power (whose log is subharmonic), then spherical mean monotonicity holds by the standard projection argument. Terms with |I|=M are saturated *unshifted* determinants; by the theorem of section 2 and `half_power_general.md` they are conditionally monotone in free y's radius because their exponent is one >=1/2 and ell<M. The residual joint covariance of any such subblock and C is SPD, inherited as a principal marginal after invertible orthogonal rotation. Each coefficient is nonnegative and depends only on fixed rows, not t. Sum, integrate fixed rows independently of the comparison, and conclude. A_B may be singular; zero coefficients are harmless. This proves assertion 1 without treating a shifted saturated full factor as though its last column had the old scalar normal formula.

## 4. N=k, arbitrary p in stated range via row-complement determinant identity

When N=k, the wide target is square. Its r−1 fixed rows F_B have full row rank almost surely when r-1<=k, even with their fixed mean shifts; when r=1 use empty determinant one. Rotate columns orthogonally to put these rows in the first r−1 coordinates. Then by block triangular determinant expansion of the square matrix,

```math
 \det(B_{\rm full}^TB_{\rm full})=\det(F_B F_B^T)\det((B_{\rm free}Q)^T(B_{\rm free}Q)),
```

where Q is the k-by-M orthonormal basis of the null space of F_B. The reduced free B is **unshifted saturated M-by-M** with projected regression loading, arbitrary SPD joint residual covariance with C (columns retained through a full column rank transformation). Its Gaussian residual is independent of frozen rows and row-isotropic in M dimensions. The factor det(F_B F_B^T)^p is positive and independent of t. When M>ell, the half-power theorem with shifted smaller factor proves assertion 2 for p>=1/2. When M>=ell+2, the cross-null complement of the reduced wide block has dimension at least two, and rank-slack log-subharmonicity proves it for all p>0. This uses the exact saturated-row factorization, not a claim that it persists when N>k. Integrate frozen rows and sum rank-one comparisons to obtain the stated Loewner result.

As in Wang Lemma 2.4, Loewner monotonicity plus first Wishart spectral association gives first successive separation for every positive first-block exponent; ordinary remaining two-block comparison then gives Q6.3 in this family. The use of association is distinct from asserting conditional first determinant-value monotonicity. First block width r<=N and strictly SPD first covariance ensure the spectral association hypothesis of Wang. If r+ell>k, the minimum-row guarantee above does not follow; the full-width arbitrary-load problem is still open there.

## 5. Literature comparison and audit

Wang [arXiv:2611.40994v1](https://arxiv.org/html/2611.40994v1), Lemmas 3.1/3.2 (conditional regression and comparison by rows), 4.9 / 5.4 (ordinary log-subharmonic criterion), 2.4 (spectral association), Questions 6.2–6.3. Reading actual Lemma 5.4 reveals its individual-target condition implies the simple sufficient N>=r+k without requiring the generic total width minus one. That elementary observation is credited to Wang and not presented as our result. The new unit determinant expansion plus today's saturated scalar comparison uses N>=r+ell instead; the exact N=k rectangular-first factorization gives partial positive real powers. Previous December 30 full-Gram arbitrary scalar-target proof (`unit_wide_arbitrary_scalar_q62.md`) has stronger ell=1 classification; new result is principally interesting ell>=2 and general regression rank. This is independent of the central-moment formulas of Genest–Ouimet–Richards and Zhao's full-shape comparisons. Exact rational independent fixed-row determinant / PSD-shift expansion replays accompany the analysis. The shifted *wider* determinant with noninteger exponent remains an obstruction for intermediate N; do not omit that distinction in release wording.
