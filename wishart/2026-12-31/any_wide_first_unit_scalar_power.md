# Q6.3: arbitrary SPD covariance, two wide targets with arbitrary positive real powers and a unit scalar power

2026-12-31 second block. Dot autonomous exploration; analytic comparison plus exact polynomial audits, pending independent human review. This is an actual **global integrated separation** theorem, not a claim about full-Gram conditional monotonicity. It uses the newly completed scalar-first (1,k,1) theorem in a decisive way.

## Theorem

Let A,B,Z be N iid centered real Gaussian rows with widths r,k,1, arbitrary strictly positive definite joint covariance, N≥max(r,k,2). For every real p,q>0,
```math
E[D_A^pD_B^q\|Z\|^2]\ge E[D_A^p]E[D_B^q\|Z\|^2].
\qquad (1)
```
The same inequality with any nonnegative additive shift c+||Z||² follows by adding c times the ordinary two-block separation. Interchanging A and B gives the other wide-first order. Since the remaining pair inequality is known at every admissible row count (Wang Lemma 5.2), this proves Question 6.3 at the **minimum row count N=max(r,k)** whenever max(r,k)≥2 and the scalar power is 1. It covers arbitrary noninteger both-wide powers and arbitrary full-rank cross covariances. With the earlier lifetime results for unit wide target, whenever any one of the three prescribed exponents is 1 there exists an admissible fixed order at this row count. It does not yet cover arbitrary triples of nonunit exponents. For all three scalar widths and N=1 the earlier failure of universal fixed-order first separation for each tuple remains; N=2 suffices.

## 1. Canonical modes and an exact convex mixing of the scalar covariance

Whiten A and B separately (determinants scale by positive constants) and perform their two independent orthogonal column transformations so the cross covariance is rectangular diagonal with entries ρ_i∈[0,1). This is a singular value decomposition; number the resulting 2×2 matched column pairs and any unmatched scalar columns as canonical groups. The combined A,B scale M is a block direct sum across those groups; the whole joint covariance has form
```math
\begin{pmatrix} M&c\\c^T&z\end{pmatrix}\succ0.
```
The scalar covariance vector c has components c_i in the canonical groups. Write the first-separation difference in (1) as Δ(c), keeping M,z fixed.

Regress Z on the joint A,B array W. Then
```math
E[\|Z\|^2\mid W]=N(z-c^TM^{-1}c)+c^T M^{-1} W^TW M^{-1} c.
```
Therefore Δ(c) is an affine constant plus a homogeneous quadratic form in c (the separated right-hand factor is also quadratic simply by taking its same conditional expectation). Independently flip the signs of both columns in any matched canonical pair, or of one unmatched column. Such a transformation leaves M and the determinant readouts invariant, so Δ(c) is invariant under flipping each c_i. Its quadratic form has no cross terms between distinct groups:
```math
\Delta(c)=\Delta(0)+\sum_i Q_i(c_i).
```

Set t_i=c_i^T M_i^{-1}c_i/z. Joint SPD implies T=∑ t_i<1. If T=0, then scalar independent and the claim is ordinary two-block separation. Otherwise use weights ω_i=t_i/T for nonzero c_i and define c^{(i)} supported in only group i, with its value c_i/√ω_i. These isolated vectors have identical Schur norm zT<z, hence define strictly SPD row covariances. Homogeneity gives the **exact** mixing formula
```math
\Delta(c)=\sum_{i:\omega_i>0}\omega_i\Delta(c^{(i)}).
\qquad (2)
```
The key is that for a unit scalar power the quadratic groups do not interact in this gap. We did not assume that the conditional determinant moments are monotone in a first sample Gram.

## 2. Isolated group: start with a rank-one first loading, then turn on independent canonical modes

Fix c^{(i)}. Keep the scalar covariance and its links in that group, and start with all matched A–B cross correlations outside i set to zero. The covariance remains SPD, because groups outside i are independent and the Schur norm of c^{(i)} is unchanged. At this starting covariance the concatenated cross covariance from first block A to (B,Z) has rank at most one: in group i only one A coordinate can interact with B or Z, or none if the selected unmatched group is in B. Thus the new scalar-first all-real proof (scalar_first_all_real_powers.md) applies after first active-column reduction. To see this reduction directly, rotate the whitened first block so that only its first column has nonzero target cross covariance. Its remaining columns are independent of that column and all targets; projecting them onto the orthogonal complement gives an independent central Bartlett determinant multiplier with fixed law. Their positive power preserves the scalar-first separation. Hence (1) holds at this start, in fact for any positive scalar exponent.

Now increase each other matched correlation ρ_j from zero to its actual value. Such a pair is independent of all other columns *including Z* along this covariance path. Condition on all surviving columns. By Schur complement,
```math
D_A^pD_B^q=D_{A'}^pD_{B'}^q\|P_{A'}U_j\|^{2p}\|P_{B'}V_j\|^{2q}.
```
The two projected centered Gaussian residual vectors have fixed identity marginal covariances in their orthonormal projection frames, of ranks N−r+1,N−k+1≥1. Their cross-covariance singular values are ρ_j times the fixed singular values of the overlap of the two projection frames. Canonical diagonalization of these two residual vectors gives independent matched scalar Gaussian pairs and any unpaired coordinates. For a matched centered scalar pair, symmetric rectangle probability is nondecreasing in the absolute correlation (e.g. integrate the derivative of the bivariate normal density, or the two-vector norm comparison proved in the Dec 30 paired-column peeling note). Since the marginals are fixed, simultaneous upper threshold probability for the squared coordinates also increases; layer cake gives increase of the product of any two nonnegative increasing functions of the squared variables. Condition on all other independent canonical residual pairs and apply this to the increasing power tests of the projected norm sums. Hence their product expectation increases when the canonical correlation grows, for arbitrary positive real exponents. The factors D_{A'}^p,D_{B'}^q and the fixed scalar readout are nonnegative, so the **left** target product expectation cannot decrease. The right side of (1) is unchanged because the marginal A scale and the marginal (B,Z) scale are unchanged. This proves nonnegative Δ(c^(i)) along the entire path up to actual M.

Combine all groupwise inequalities by (2). No finite-domain search, positive polynomial coefficient assumption, or all-Gram monotonicity is involved. The isolated-mode argument already yields global first separation for arbitrary scalar power when c is supported in a single canonical group; the convex mixing step is exact specifically for the unit power.

## 3. Independent verification and limits

There is an equivalent exact derivative matrix criterion for the (2,2,1) subclass. Let f(x,y) be the two determinant product moment normalized by the product of its marginals, with x,y squared canonical correlations. Put d=f−1 and r_x=∂_x f. The single-mode Schur condition for correlation √x at N=2 is the PSD of
```math
\begin{pmatrix}
d+(1-x)(p f-xr_x)&\sqrt x[(1-x)r_x-d]\\
\sqrt x[(1-x)r_x-d]&d+(1-x)(q d-xr_x)
\end{pmatrix}.
```
This follows by applying Gaussian scale derivative covariance with the trace readout; the factor f(1−x) has been cleared. The raw Gaussian polynomial engine probe_two_wide_unit_scalar_certificate.py independently verifies its Bernstein coefficients nonnegative on [0,1]^2 for all 36 pairs p,q=1,…,6. This finite symbolic control is **not** the proof of (1); the canonical-group mixing above establishes all real exponents and widths. Other exact raw controls in this block compare the covariance score formula and the group mixing itself.

For scalar exponents h≠1, the constant-plus-canonical-quadratic structure need not hold, and the proof of (2) does not extend. Residual-pair isolation during a change in an arbitrary scalar-coupled canonical mode may also fail. Preserve the distinction: the saturated full-Gram nonunit counterexamples from block 1 (including N=2,r=k=2) are consistent with this actual product-separation theorem. A full answer to Q6.3 for all nonunit p,q,h and arbitrary SPD at N=max(r,k) is still open in this research.

## Attribution / comparison

Haoming Wang, [arXiv:2611.40994v1](https://arxiv.org/html/2611.40994v1), Q6.2 and Q6.3 and Lemma 5.2: generic real row criterion total width−1, two-block result throughout admissible rows. Our new scalar-first theorem, the known canonical correlation comparison for scalar squared Gaussian pairs, and the Dec 30 isolated residual-pair column peeling are ingredients. The new step is the exact quadratic scalar covariance-group mixture that reduces universal wide-first selection with a unit scalar power to the now-proven rank-one starting comparison.

Guangqian Zhao, [arXiv:2612.13579v1](https://arxiv.org/html/2612.13579v1), Eq. 2.5 and 2.7–2.9 gives Gaussian scale response identities and Corollary 3.1 specific covariance comparisons (not this scalar-covariance mixing); Genest–Ouimet–Richards, [arXiv:2409.14512v1](https://arxiv.org/html/2409.14512v1), Thm 3.1 gives the two-minor f for full-admissible shapes. The proof here uses finite Gaussian rows even at combined-Gram-singular N=max(r,k). We checked current sources; no exact corresponding arbitrary-SPD two-wide-first/unit-scalar theorem found, no priority guarantee.

## 4. Third-block functional first-test strengthening

The same argument gives a strictly stronger first-separation statement: replace D_A^p in (1) by **any nonnegative nondecreasing Borel test f(D_A)** for which the final integrals are finite. This includes upper-threshold indicators and bounded monotone tests. First work with bounded f (then use monotone truncation and convergence). The quadratic form and isolated covariance mixture are unchanged, because the scalar readout has unit exponent and sign changes preserve f(D_A). At the rank-one starting covariance, write D_A=R D_ind with independent positive central Gram factor. The conditional test F(R)=E[f(R D_ind)] is nondecreasing in R. Apply the same scalar covariance inequality to F(R) and the scalar-first conditional target moment. During restoration of independent canonical modes the Schur volume of A inside f is a positive fixed factor times the projected squared norm; thus the same squared-pair correlation comparison applies to f of that norm sum instead of a positive power. The right side still depends only on fixed marginal blocks. This proves
```math
E[f(D_A)D_B^q\|Z\|^2]
\ge E[f(D_A)]E[D_B^q\|Z\|^2].
```
For a nonnegative shift of the unit scalar test, add the ordinary functional two-block inequality (by two-block conditional stochastic determinant comparison). For strictly increasing f and nonzero first cross covariance the strictness proof in the block 3 stability note applies, with finite expectations. The statement is a covariance comparison with increasing first tests, **not** full conditional monotonicity in D_A or its Gram.

This complements the Dec 29 [unit-wide target functional theorem](../2026-12-29/increasing_first_test.md), which allowed arbitrary positive scalar exponent but required a unit wide target. Here both wide powers can be nonunit (or first test can be a threshold) while the scalar exponent is one. Finite Bernstein tests do not establish or limit this extension; it follows from the same analytic canonical mixture, rank-one reduction and squared-pair oracle.
