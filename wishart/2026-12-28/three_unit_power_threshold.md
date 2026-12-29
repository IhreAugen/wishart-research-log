# Three scalar unit powers: an exact conditional comparison for every real row count at least three

2026-12-28, block 2. Independent follow-up to the two-row three-target counterexample and binary-form positive result.

## Result and calibration

Let C be an arbitrary real SPD 3-by-3 residual covariance, let M be a deterministic real n-by-3 mean matrix, and let G have n independent centered Gaussian rows with covariance C. Write U=M^T M and

```math
F_n(U)=\mathbb E\prod_{i=1}^3 \|(M+G)_{:i}\|^2.
```

For every integer n>=3, this moment has a polynomial extension to all PSD U and is strictly Loewner-increasing in U for any nonzero PSD increment. In fact, after normalizing C to have unit diagonal, every rank-one directional derivative is at least 2||w||^2, uniformly over C and U, for an increment ww^T. No restriction on correlations or rank of U. This is not proved for three arbitrary noninteger powers or four interacting target columns.

The two-row counterexample of block 1 shows the binary-split positivity argument cannot extend unchanged. Rather than search higher-degree root factorizations, the relevant exact object here is a three-by-three derivative matrix. A falsifier is a negative eigenvalue for some C,U at n=3. The independent search was negative, while reproducing the n=2 family; the proof below is analytic and does not depend on that search.

## Proof

Rescale the target columns by their residual standard deviations, a positive factor in the moment and congruence of U, so assume C_ii=1. Define mu_i=n+U_ii. If R_i is the squared norm of target column i, the Gaussian quadratic-form cumulants are

```math
\mathbb E R_i=\mu_i,\qquad
\mathrm{Cov}(R_i,R_j)=2n C_{ij}^2+4C_{ij}U_{ij},
```

```math
\kappa(R_1,R_2,R_3)=8nC_{12}C_{23}C_{31}
+8(C_{12}C_{23}U_{13}+C_{12}C_{13}U_{23}+C_{13}C_{23}U_{12}).
```

These follow by expanding the joint moment-generating function (matrices near zero)
```math
\log\mathbb E e^{\sum_i t_iR_i}
=-\frac n2\log\det(I-2CT)
+\mathrm{tr}[T(I-2CT)^{-1}U],\qquad T=\mathrm{diag}(t_i).
```

Taking the coefficient of t_i, t_i t_j, and t_1 t_2 t_3 gives the formulas. Thus F_n is mu_1 mu_2 mu_3 plus the sum of each mu_i times the covariance of the other two variables, plus their third mixed cumulant.

Differentiate in the rank-one direction ww^T, writing dF=w^T D w. For distinct i,j,k,
```math
D_{ii}=\mu_j\mu_k+2n C_{jk}^2+4C_{jk}U_{jk},\qquad
D_{ij}=2C_{ij}\mu_k+4C_{ik}C_{jk}.
```

Decompose D=D_0+D_1+D_2 by degree in U. With v=(C_23,C_13,C_12)^T,
```math
D_0=2nC+4vv^T+\mathrm{diag}_i[n(n-2)+(2n-4)v_i^2]\succeq n(n-2)I.
```

Here the crucial observation is that all off-diagonal quadratic-covariance terms form the single PSD outer product 4vv^T.

For D_1, rearrange the terms by the remaining index k:
```math
w^TD_1w=\sum_k U_{kk}\{n(w_i^2+w_j^2)+4C_{ij}w_iw_j\}
+4\sum_i w_i^2 C_{jk}U_{jk},
```

where each pair i,j denotes the complement of k in the first sum, and j,k the complement of i in the second. Since |C_ij|<=1 and n>=3, the coefficient inside braces is at least (n-2)(w_i^2+w_j^2)>=(w_i^2+w_j^2). Hence with a_i=sqrt(U_ii), using |U_jk|<=a_j a_k,
```math
w^TD_1w\ge \sum_i w_i^2(a_j^2+a_k^2-4a_ja_k)
\ge -2\sum_i w_i^2 a_j a_k.
```

The second-degree piece has diagonal D_{2,ii}=U_jj U_kk=(a_j a_k)^2 and zero off-diagonal. Completing a square gives
```math
w^T(D_1+D_2)w\ge\sum_i w_i^2[(a_ja_k)^2-2a_ja_k]\ge-\|w\|^2.
```

Thus D>= [n(n-2)-1] I>=2I. This proves monotonicity and strictness on the entire PSD cone by integrating along rank-one increments. Polynomiality makes the boundary unproblematic. The exact bound here is deliberately not optimized.

## Consequence for Q6.2 (ordered block widths (r,1,1,1), last three exponents one)

Gaussian regression produces mean Gram U=L^T S L from the first block Gram S and residual C>0. Row count n must be at least r; strict when L^T Delta L is nonzero. The exact universal thresholds for this fixed ordering and target powers are:

- r=1: n=2 by Wang's circular two-real-row comparison (as explained in block 1), while n=1 fails already in Wang's Discussion one-row two-target example, appending an independent third scalar target.
- r=2: n=3. The exact two-row counterexample from block 1 proves necessity.
- r>=3: n=r. The above derivative proof covers every allowed n>=r>=3, including the previously unresolved saturated r=3 case.

This does not establish or exclude alternative separation orders in Q6.3. It does not claim a new ordinary product inequality. Independent additional scalar target blocks may be appended to the counterexample but the present positive proof does not cover correlated fourth and later targets. Arbitrary real positive powers at n=3 remain a separate question.

## Literature and attribution

Wang, *A subharmonicity principle with applications to product inequalities*, arXiv:2611.40994v1, [Discussion including Questions 6.2 and 6.3](https://arxiv.org/html/2611.40994v1#S6) and [Lemmas 5.3–5.4](https://arxiv.org/html/2611.40994v1#S5). His general sufficient condition uses n>=r+2 for total width r+3; the specialized two-real-row argument reduces n to r+1. The elementary moment-based certificate here goes further for r>=3, unit target powers, allowing n=r. Wang already gives the one-row scalar counterexample and general product inequality. The noncentral Wishart raw moment machinery is classical; Letac and Massam, J. Multivar. Anal. 99 (2008) 1393–1417, DOI 10.1016/j.jmva.2008.04.006, compute general trace-product moments (abstract checked). Not a claim that the cumulant formulas themselves are new. The new candidate result is the explicit derivative positivity and exact threshold in this ordered family. Compare primary text and continue targeted literature checks before asserting priority.

## Exact replay

verify_three_unit_power_threshold.py performs separate real-row Wick expansion and four-point polynomial interpolation for the mean-Gram directional derivative. It passed 80 raw moment comparisons and 80 independently interpolated derivative comparisons, plus 48 exact certificate-bound checks for n>=3. search_three_gradient.py screens 90,000 random inputs per n and local optimization, reproduces a negative derivative at n=2, and did not find one at n=3 or 4. The proof supersedes the numeric screen.
