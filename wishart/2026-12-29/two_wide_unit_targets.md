# One additional nonscalar target: exact first separation with a width-two unit determinant and a unit scalar power

> **Later result on the same date:** See [the full unit-wide-target theorem](full_unit_wide_target.md) for arbitrary positive real first and scalar exponents, including saturated rows. The restricted results below and the failed stronger criteria are retained as derivation history.

2026-12-29, candidate theorem with internal proof and exact audits. It covers a new mixed-width subset of Q6.3; the proof does not handle nonunit powers of the two target blocks.

Let the conditioning block have arbitrary width r, and let the remaining blocks consist exactly of one width-two and one scalar. With N independent real Gaussian rows, a strictly positive definite full row covariance, N>=max(r,2), and any real alpha>0 on the first determinant, the first separation holds when both remaining determinant powers are one:
```math
E[D_A^\alpha D_B R]\ge E[D_A^\alpha] E[D_B R].
```
It is strict if the cross covariance of A with the two remaining blocks is nonzero. Since the remaining two-block separation holds at every admissible row count, the fixed ordering (r,2,1) satisfies all successive separations at the exact minimum N=max(r,2) for these exponents. This includes r=2 and r=3; it does not prove Q6.2, arbitrary powers of the two targets, or arbitrary numbers of other target blocks.

## Tilt moment identity and determinant-times-scalar cumulants

Whiten the first block, regress the three target columns, and denote the residual covariance by C>0, the loading covariance by K=L^T L>=0, and the marginal B=C+K. In the following B denotes a 3-by-3 covariance, not the target sample matrix. Put d=2alpha. Normalizing the first determinant power tilt changes the first central Gram degrees of freedom from N to N+d, by the standard real Wishart density. Conditional Gaussian MGF and the matrix determinant lemma give the target Gram MGF after tilt, for symmetric T near zero:
```math
\Phi_d(T)=\det(I-2BT)^{-(N+d)/2}\det(I-2CT)^{d/2}.
```
This is the same tilt identity used December 28; it is a genuine probability transform as a whole, not a positive-convolution factorization of the ratio. Write B2,C2,K2 for the leading two-dimensional submatrices, b,c,k for the cross columns to the scalar, and B33,C33,K33 for the scalar variances. Let mu=N B2+d K2. Expanding the logarithm at zero (including the symmetric test for the off-diagonal Gram entry) gives
```math
M_d=E_d D_B=\det\mu-N\det B_2-d(\det B_2-\det C_2),
```
```math
E_d R=N B_{33}+d K_{33},
```
```math
\mathrm{Cov}_d(D_B,R)
=2\mathrm{tr}\!\left[\mathrm{adj}(\mu)\{Nbb^T+d(bb^T-cc^T)\}\right]
-2\{N b^T\mathrm{adj}(B_2)b+d[b^T\mathrm{adj}(B_2)b-c^T\mathrm{adj}(C_2)c]\}.
```
To check the last line, D_B=W11 W22-W12^2. The covariance of this expression with W33 consists of three products of first and second cumulants plus the difference of cubic cumulants. For a single real centered Gaussian row of covariance V the second cumulants of W_ii with W33 are 2 V_i3^2 and of W12 with W33 are 2 V13 V23; the difference of third cumulants is
```math
8V_{12}V_{13}V_{23}-2(V_{22}V_{13}^2+2V_{12}V_{13}V_{23}+V_{11}V_{23}^2)
=-2v^T\mathrm{adj}(V_2)v.
```
The tilted logarithm is the linear combination (N+d) times the single-row log-MGF of B minus d times that of C. Thus these cumulant identities apply by linearity. They are not new moment formulas.

## Congruence reduction and a 2-by-2 positive quadratic certificate

First take K2>0. A change of target block basis multiplies D_B by a positive constant; it does not alter the inequality. Whiten K2 to I2 and rotate its coordinates so C2=diag(a1,a2), with each ai>0. The two cross columns c=(s1,s2) and k=(u1,u2) satisfy
```math
C_{33}\ge s_1^2/a_1+s_2^2/a_2,\qquad K_{33}\ge u_1^2+u_2^2.
```
The difference Delta=E_d[D_B R]-E_0[D_B R] is linear in the scalar marginal variances and quadratic in the cross columns. Let
```math
M_0=N(N-1)(a_1+1)(a_2+1),\quad
L=(N-1)(a_1+a_2)+2N-1+d,\quad
M_d=M_0+dL.
```
Use the cumulants above and the linearity of the adjugate for 2-by-2 matrices. For i=1,2 and j the other coordinate put J_i=(N-1)a_j+2N-1+d, so L=J_i+(N-1)a_i. Then
```math
\frac{\Delta}{d}
=N L C_{33}+[M_0+(N+d)L]K_{33}
+2\sum_{i=1}^2[(N-1)s_i^2+2J_i s_i u_i+J_i u_i^2].
```
Both coefficients of scalar variances are positive. Substitute their Schur lower bounds to obtain a sum over i of quadratic forms with matrix
```math
Q_i=\begin{pmatrix}
N L/a_i+2(N-1)&2J_i\\
2J_i&M_0+(N+d)L+2J_i
\end{pmatrix}.
```
The diagonals are positive. To bound the determinant, use
```math
Q_{11}=N J_i/a_i+(N-1)(N+2),\qquad
Q_{22}\ge M_0+(N+d+2)J_i.
```
Dropping two nonnegative products gives
```math
Q_{11}Q_{22}
\ge J_i\left[N^2(N-1)(a_j+1)+(N-1)(N+2)(N+d+2)\right]>4J_i^2.
```
For the last inequality compare the a_j coefficients, the d coefficients and the constants separately: N^2>=4; (N-1)(N+2)>=4; and N^2(N-1)+(N-1)(N+2)^2>8N-4 for N>=2. Thus Q_i is positive definite for all d>0 in the admissible row range. The desired difference is nonnegative and in fact positive since C>0 gives a strictly positive Schur remainder in C33.

For singular K2, approximate K by PSD matrices with K2>0 and use continuity of the polynomial identities (the algebraic proof allowed all PSD K, with no rank bound, so an approximation need not preserve a fixed loading rank). The lower bound before the substitution includes the strictly positive C33 Schur remainder multiplied by N(M_d-M_0), in the original target basis. Now
```math
M_d-M_0=d[(N-1)\mathrm{tr}(\mathrm{adj}(C_2)K_2)+(2N-1)\det K_2]+d^2\det K_2.
```
It is strictly positive for any nonzero K2>=0 because C2>0 and N>=2. So strictness persists if K2 has rank one. If K2=0 the PSD K has zero cross column, and the covariance term is unchanged, leaving exactly Delta=d K33 M0; this is positive iff K33>0. Equality is equivalent to K=0.

## Failures and comparison

The proof uses one unit wide determinant and one unit scalar factor. Positive coefficients as a polynomial in alpha are *not* required, and may fail. A deliberately adversarial rank-two fixture C2 almost rank-one, k and c opposite, is replayed in the attached exact tests. Do not infer an arbitrary scalar-power theorem from this cubic positivity. For many scalar targets and one wide total block, the previous theorem covers arbitrary powers by a different determinant gap argument. For many wide blocks the pair-gap proof cannot be reused with a wide target because its fixed-offset log determinant need not be subharmonic.

Haoming Wang, *A subharmonicity principle with applications to product inequalities*, arXiv:2611.40994v1, Discussion Q6.2/Q6.3, Lemmas 5.4 and 5.6: the generic sufficient row threshold for ordered (r,2,1) is r+2; two-block comparison for the tail holds through the admissible range (Lemma 5.2, Discussion). Our result concerns weighted separation at N=max(r,2), not conditional monotonicity. December 25 internal work had narrower special cases; verify the exact overlap against that record before novelty statements. Guangqian Zhao, *Joint Responses and Induced Wishart Orders*, arXiv:2612.13579v1 Corollary 3.1, groups with smooth determinant tests and larger shape thresholds; the saturated mixed-width first separation is not a direct consequence of his stated bounds. Standard Gaussian trace cumulant formulas derive from the Gaussian quadratic-form determinant MGF, also see Letac–Massam, *The noncentral Wishart as an exponential family, and its moments*, J. Multivar. Anal. 99 (2008) 1393–1417, DOI 10.1016/j.jmva.2008.04.006. No priority claim.

### Internal overlap check (read pinned public Dec 24/25 logs)

[December 24, section 1 and Bernstein first separation](https://github.com/IhreAugen/wishart-research-log/blob/3554f3f91308c1192f3b5ee71e4aff7715731f92/wishart/2026-12-24-scale-gradient.md) already gives scalar-first separation for unequal widths (k,l,1) at the minimum k with scalar exponent 0<h<=1 and arbitrary positive wide powers. Thus for r>2, scalar exponent one and widths (r,2,1), the new result does **not** newly settle existence of an order in Q6.3. It supplies another, wide-first order. [December 25](https://github.com/IhreAugen/wishart-research-log/blob/3554f3f91308c1192f3b5ee71e4aff7715731f92/wishart/2026-12-25-gram-tilt-lift.md) also proved scalar-first conditional monotonicity for unequal block widths and integer wide exponent. For r=1 the Dec 27 scalar-first theorem already applies to (1,2,1) for all real powers. The most interesting threshold contribution here is the **equal-width (2,2,1)** case with one wide exponent arbitrary positive and the other wide and scalar exponents one. No claim about Q6.3 novelty at r>2.

### Exact replay

Run `python verify_two_wide_units.py` in this folder. Seven independent raw centered real-row Wick evaluations (including r=3, N=3; singular loading rank; and determinant tilt exponent two) matched the formula exactly. 256 rational congruence fixtures checked the two quadratic matrices and the Schur-remainder lower bound. A strong opposing covariance with C11=40.1,C22=0.1,C33=10.1,C13=20 and all other residual cross entries zero, K from rows (1,0,-1),(0,1,0), N=2, gives the exact cubic
```math
E_d[D_B R]=\frac{898931}{250}+\frac{80383}{50}d-\frac{63}{5}d^2+d^3.
```
Its quadratic coefficient is negative; the cubic increment is strictly positive for all d>0 by the negative discriminant after factoring out d. This is an actual counterexample to coefficientwise nonnegative shape-tilt increments, **not** to the inequality. It justifies the quadratic certificate approach rather than wider positivity-coefficient screens.
