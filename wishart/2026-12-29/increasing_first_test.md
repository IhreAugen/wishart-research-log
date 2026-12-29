# Arbitrary increasing first determinant tests at the minimum row count

2026-12-29, third research block. A stronger functional theorem and a structural simplification of the two-wide/unit-target proof. Internal exploratory mathematics; no claim of external peer review or absolute priority.

## Theorem

Let A and B be centered real Gaussian sample blocks of widths r and k, and Z a scalar column; the N rows are iid with strictly positive definite joint row covariance, N>=max(r,k,2). Write D_A=det(A^T A), D_B=det(B^T B), R=||Z||². Let f be nonnegative measurable and nondecreasing on [0,infinity). Let psi be a nonnegative continuous nondecreasing function of polynomial growth on [0,infinity), positive on (0,infinity), such that log psi(exp(t)) is convex in t. Assuming relevant expectations finite,

```math
E[f(D_A)D_B\psi(R)]\ge E[f(D_A)]E[D_B\psi(R)].\qquad (1)
```

This includes an arbitrary positive scalar power, and extends the first determinant test to all increasing functions (including discontinuous upper threshold indicators), not just a determinant power. The target wide determinant must still occur with exponent one. This is a first-factor functional comparison, not an arbitrary increasing scalar target test, not conditional Loewner monotonicity, and not the general two-nonunit-wide theorem. For powers it recovers the complete critically sampled Q6.3 family (r,k,1) with one unit wide exponent, without the shape-specific angular loss calculation. The older proof remains an independent check. For the one-wide theorem with only scalar targets we retain the prior stronger affine result and its functional extension.

It suffices to prove (1) for bounded f, then truncate and use monotone convergence. Whiten A and normalize the marginal scalar variance to one; the deterministic positive scale in each test preserves its assumed class.

## 1. Shared-column comparison: a new proof at the saturated row count

Let G be N by j standard Gaussian, independent of a standard N by (r-j) block H, and let b,Z be two scalar columns obtained by centered Gaussian regression on H (for the unit-target reduction below, only one column of H is loaded). Residual columns are independent of G,H and may be correlated with each other. Set A=[G,H], B'=[G,b] and V=det(G^T G) (V=1 for j=0). Suppose N>=r, j<=r-1, and N>=2. Then for p>0,

```math
E[f(D_A)D_{B'}^p\psi(R)]\ge E[f(D_A)]E[D_{B'}^p\psi(R)].\qquad (2)
```

For N-j>=2, condition on G and project the remaining columns onto its orthogonal complement. The projected standard first block H_perp, b_perp, Z_perp have the same joint row law independent of G; the extra parallel Z squared norm is independent of them, and its law does not depend on G. Both determinants factor as V times the respective projected Gram determinant and scalar squared length. The affine one-wide theorem and its functional extension apply to x -> f(V x), the scalar power of b_perp, and the scalar function evaluated at the Z_perp squared norm plus the independent nonnegative offset. Thus, conditional on G, the target product with V^p factors after the first separation. The remaining covariance is nonnegative because V^p and E[f(V D_{H_perp})] are both nondecreasing functions of V. This proves (2) for N-j>=2, with correlation between b,Z and H unrestricted.

The delicate case N-j=1 forces N=r=j+1 and H=a a single standard column. Let L be the cofactor vector of G (the oriented Hodge dual of the wedge of its N-1 columns). For fixed a,b,

```math
D_A=(L^T a)^2,\qquad D_{B'}=(L^T b)^2,\qquad \|L\|^2=\det(G^T G).
```

By rotational invariance its direction is uniform on the sphere independently of length. Bartlett factorization shows that the last quantity is the product of independent chi-squares with degrees N,N-1,...,2. Consequently, as a full vector, L has the law sqrt(W) g, with g standard N-dimensional real Gaussian, and W an independent product of chi-squares with degrees N-1,...,2 (W=1 if N=2). This factorization is independent of a,b,Z, since G is independent of them. This uses the entire cofactor direction law, not a pointwise identification of G's individual rows with g.

For each fixed a,b and W, the two projections g^T a, g^T b are a centered bivariate Gaussian. Their squared absolute values are positively associated for two increasing nonnegative tests: condition on the first projection, use regression, and the fact that the absolute noncentral normal has a stochastically increasing square with mean magnitude. This fact follows directly from the Poisson mixture of its noncentral chi-square law (or differentiating the probability of lying in a symmetric interval). The degenerate correlation case follows by continuity or a direct one-variable comparison. Thus the conditional association holds for f(W(g^Ta)^2) and W^p|g^Tb|^{2p}. The two conditional expectations are nondecreasing in W. A second independent-copy scalar covariance argument yields

```math
E_G[f(D_A)D_{B'}^p\mid a,b,Z]\ge E_G[f(D_A)\mid a]E_G[D_{B'}^p\mid b].
```

The first factor on the right is a nondecreasing function F(||a||²) and the second is a positive constant times ||b||^{2p}, by spherical invariance (including all W moments). Multiply by the nonnegative psi(R), integrate over the original independent-of-G centered Gaussian triple a,b,Z, and apply the r=1, N>=2 affine scalar theorem for the first test F, unit/more general scalar power of b and scalar test psi. It gives exactly (2), because E F(||a||²)=E f(D_A), and E[D_{B'}^p psi(R)] equals the same constant times E[||b||^{2p}psi(R)].

This also improves the earlier shared-column result for equal wide widths, replacing the quantitative angular factor by a cofactor Gaussian-radius decomposition. Crucially, arbitrary f need not factor across the independent Bartlett variables. If two wide target powers are both nonunit, (2) is still only a shared-column boundary family, not all covariances. The original strict all-power boundary result and its open SPD neighborhood remain recorded separately.

## 2. Mixed determinant identity for an arbitrary first weight

Regress the joint target rows (B,Z) on the whitened A: write the loading covariance K=L_load^T L_load and the SPD residual covariance C, and let B_m=C+K be the marginal. Set rho=C_{**} in (0,1], tau=1-rho; the star refers to Z. For s>=0 put u=(1+2s)^(-1), v=(1+2rho s)^(-1), g=rho+tau u=u/v. The joint density after multiplication by exp(-sR), normalized by u^(N/2), is again centered Gaussian. Its first A block covariance is I minus a rank-one precision correction; its determinant equals g (since the marginal scalar variance is one and the residual scalar variance is rho). Relative to posterior variance, whiten A again; the first test becomes f(g D_A). The posterior target residual and marginal leading k by k covariances are C_0(s), B_0(s) as in the earlier mixed-determinant calculation; their difference K_0(s)>=0, of rank at most r, is the posterior loading covariance. For clarity, these follow from standard one-scalar Gaussian integration: the posterior C_0(s) subtracts 2s C_{0*}C_{*0}/(1+2rho s) from the residual C_0, and B_0(s) subtracts 2s B_{m,0*}B_{m,*0}/(1+2s) from the marginal leading block. The whitened first covariance determinant follows either from the matrix determinant lemma or scalar block Schur complement. No assumption that the original nonlinear f preserves Gaussianity is made: whiten the *Gaussian factor* before applying f.

For j=0,...,r define the unnormalized weighted Gram minor

```math
M_j(g)=E[f(gD_A)\det(A_{[:,1:j]}^T A_{[:,1:j]})],\qquad M_0(g)=E[f(gD_A)],
```

and let c_j=(N-j)_{falling k-j}, for 0<=j<=k; set b_j(s)=c_j M_j(g(s)) for j<=r and b_j=0 when j>r. These conventions use c_j only for j<=k. Define a linear map on polynomials of degree at most k by Lambda_s(z^j)=b_j(s). The Gaussian mixed-determinant argument gives the exact scalar Laplace transform of the positive weighted measure:

```math
E[f(D_A)D_Be^{-sR}]=u^{N/2}\Lambda_s\det(C_0(s)+zK_0(s)).\qquad (3)
```

To check (3), condition on the newly whitened A. The unit target determinant Cauchy–Binet expansion after integrating its independent residual is the sum of the mixed mean-Gram minors with coefficients (N-j) falling (k-j). The proof is the squared-minor expansion with independent centered columns, as before. Whiten the target residual and use a singular-value decomposition of the posterior loading matrix. The transformed mean columns are scalar multiples of distinct standard columns of A for the nonzero singular values. Under f(gD_A) the distribution is still column-orthogonally invariant, because f depends only on the determinant. Thus weighted expectations of the j-column principal minors are exactly M_j(g) times the corresponding products of squared singular values. Undo the whitening and sum. In particular M_j(g) under a power f is the old central Wishart shape-shift expression times g^alpha, but the identity does not require a power first test.

## 3. Rank-two decomposition and positive auxiliary comparisons

Let 0<rho<1. In the notation of the earlier scalar Schur reduction write

```math
\eta=B_{m,0*},\quad \xi=C_{0*}/\sqrt\rho,\quad S=C_0-\xi\xi^T>0,\quad w=(\xi-\sqrt\rho\eta)/\sqrt\tau,
\qquad V_0=K_0-K_{0*}K_{*0}/\tau\succeq0.
```

In particular rank V_0<=r-1, because K=L_load^T L_load, and removing the scalar loading direction from the loading row space costs one dimension. Set P=det(S+zV_0), A_poly=eta^T adj(S+zV_0)eta, C_poly=w^T adj(S+zV_0)w, E_poly=eta^T adj(S+zV_0)w, and W_poly the other two-direction mixed determinant coefficient. P,A_poly,C_poly,W_poly have nonnegative coefficients, and |E_j|²<=A_j C_j for each j; whiten S and diagonalize V_0 to see the adjugate/wedge products as in the earlier proof. Their degrees are at most rank V_0; P has degree<=k, the three adjugate forms <=k-1, W_poly<=k-2. The rank-two determinant identity is unchanged:

```math
\det(C_0(s)+zK_0(s))=P+zuW_{\rm poly}+(\rho v+\tau zuv)A_{\rm poly}+(z+\tau(1-z)v)C_{\rm poly}+2\sqrt{\rho\tau}(1-z)vE_{\rm poly}.\qquad (4)
```

Here the two-direction update coefficient determinant is zu, using u=rho v+tau uv. All formulas in (3)–(4) are unnormalized; the baseline for the desired inequality is the same formula with f=1, multiplied by E[f(D_A)]. Let Delta denote taking this signed difference and then integrating the resulting scalar measure against psi. The expressions below are finite signed measure identities, not inequalities of their Laplace transforms. Their finite measures and finite psi moments are explicitly supplied by the auxiliary Gaussian models, their products with independent gamma offsets and linear combinations (polarization). Laplace uniqueness therefore allows exactly these test integrations without any claim that pointwise transform dominance alone orders powers.

### A. The three forms at each degree j

For any relevant j<=min(k-1,r-1), let m=N-j and c=c_{j+1}, so c_j=m c. For arbitrary real numbers eta_0,w_0 and epsilon>0 use a scalar regression pair (b,Z) on just one standard column a of the first block outside its first j shared columns G. Give its residual and marginal covariance the 2-by-2 matrices

```math
C'=\begin{pmatrix}\varepsilon+\xi_0^2&\sqrt\rho\xi_0\\\sqrt\rho\xi_0&\rho\end{pmatrix},\quad
B'=\begin{pmatrix}\varepsilon+w_0^2+\eta_0^2&\eta_0\\\eta_0&1\end{pmatrix},\quad \xi_0=\sqrt\rho\eta_0+\sqrt\tau w_0.
```

Their difference is PSD rank one, by the zero Schur complement of its positive scalar entry; C' is SPD. Therefore this centered Gaussian auxiliary pair exists in the stated regression with G independent. The target determinant is of [G,b], and its scalar Laplace transform weighted by f is exactly

```math
u^{N/2}\big[m M_j(g)(\varepsilon+v\xi_0^2)+M_{j+1}(g)((w_0^2+u\eta_0^2)-v\xi_0^2)\big].\qquad (5)
```

To see this, apply the scalar Laplace tilt first. G remains standard and independent of the rest, and the regression target b has residual variance epsilon+v xi_0², with the other variance difference arising along a. Conditional on A, the determinant of [G,b] is V times the squared projected scalar length, and residual expectation is m times its variance; the mean part contributes precisely the Gram determinant of [G,a]. The first f test scales by the same g. Multiplying (5) by c, its terms exactly match (4) with A_j=eta_0², C_j=w_0², E_j=eta_0 w_0, W_j=0 and constant P_j=epsilon. Identity (2), for p=1 and the given f and psi, says the baseline-subtracted, psi-integrated (5) is nonnegative for every eta_0,w_0,epsilon. The difference is linear in epsilon; the finite parameters eta_0,w_0 can be varied freely. Pass to epsilon down to zero to conclude that the symmetric 2-by-2 coefficient matrix of the three forms after applying Delta is PSD. Each coefficient transform can be defined independently by polarization of (5) at fixed positive epsilon, so the limiting assertion is simply finite algebra. Since [[C_j,E_j],[E_j,A_j]] is PSD, contraction with this matrix is nonnegative. This proves the combined three-form contribution at every degree, including m=1. No separate angular constant and falling-factorial compensation are necessary for arbitrary f.

### B. P terms and W terms with j+1<r

For 0<=l<r, realize u^(N/2) M_l(g) as the transform of E[f(D_A)D_G e^{-sR}] for G the first l columns, a scalar Z regressed on a column of A not shared in G, with loading variance tau and residual variance rho. Indeed under the scalar Laplace tilt the shared columns G have unchanged covariance, so whitening the posterior A does not scale D_G. Condition on G and project as in (2); the projected first determinant is V times the determinant of the remaining standard columns. Its comparison to the *one scalar target* psi(R) holds at m=N-l>=2 by the one-wide theorem with independent parallel offset. If m=1, the first projected block is a single scalar and there is just one target scalar, so stochastic monotonicity of the square of a noncentral normal given the first scalar squared norm suffices, even without the two-row subharmonic lemma. Averaging V with E[f(V D_rest)] proves the nonnegative baseline-subtracted psi moment with the factor D_G. The same argument permits an additional independent nonnegative scalar offset in psi. Consequently every P coefficient has nonnegative contribution (with l=j, degree<=r-1), and every W coefficient for which l=j+1<r has nonnegative contribution (multiply by u, which adds an independent mean-two exponential offset). The c_l factors remain positive throughout.

### C. The last W term, l=r

This coefficient may exist and cannot use a further first column outside G. Use a scalar Z regressed on just one column a of A with marginal variance one and residual variance rho. Then

```math
E[f(D_A)D_Ae^{-sR}]=u^{N/2}gM_r(g).
```

The extra g factor scales the whole determinant under posterior whitening. Multiply by v, the transform of an independent exponential with mean 2rho, to obtain exactly u^(N/2) u M_r(g) of the W term (since gv=u). Under the normalized D_A-weighted Gaussian law, write D_A=||a||² D_rest with D_rest independent of (a,Z), by Gaussian projection of the other columns. The weighting tilts the two factors independently. Under this tilted law, the conditional average of f(D_A) given a is nondecreasing in ||a||², and the conditional average of psi(R+independent exponential) given a is also nondecreasing in ||a||² by the noncentral chi-square order. Their conditional covariance is zero given a, since D_rest independent of Z and the offset. The independent-copy covariance identity proves association under the D_A tilt. Also E[D_A f(D_A)]/E D_A>=E f(D_A). Multiplying the two comparisons yields exactly

```math
E[f(D_A)D_A\psi(R+Y)]\ge E[f(D_A)]E[D_A\psi(R+Y)],\quad Y\sim {\rm Exp}(\text{mean }2\rho),
```

as needed. This is not inferred from a Laplace transform inequality. Thus the last W coefficient is nonnegative as well.

### D. Zero scalar loading

If rho=1 then K_{**}=0 and K_{0*}=0. The scalar Laplace tilt leaves A unchanged, so g=1, K_0(s)=K_0 and C_0(s)=S+u eta eta^T. The determinant polynomial is det(S+zK_0)+u eta^T adj(S+zK_0)eta, with nonnegative coefficients. For each j<=r, D_A factors as D_{A[:,1:j]} times an independent determinant of the projected remaining columns. Thus M_j(1)>=E[f(D_A)]E[D_{A[:,1:j]}] by ordinary scalar association. The base gamma transform u^(N/2) and its independent exponential convolution u^(N/2+1) yield nonnegative psi moments. This gives the inequality without dividing by tau. All terms with j>r vanish by rank.

Steps A–D prove (1) for bounded f and then for all stated f by truncation. The proof is a transfer from exact shared-column comparisons to the general coefficient matrix; unlike the power proof, the posterior weight f(gD_A) is allowed to vary with s, and the mixed coefficient changes are not replaced by constant shape shifts. No numerical assumption or sign assumption on covariance entries was used.

## Relation to earlier work and next limit

Wang, arXiv:2611.40994v1, [Theorem 3 and section 6.2](https://arxiv.org/html/2611.40994v1#S6.SS2) gives functional WPI (one arbitrary nondecreasing test and other geometrically convex tests) at the full-cone row condition N>=total width minus one, and the conditional/spectral machinery underlies our scalar comparison. The present comparison concerns the grouped first inequality at the minimal marginal row count, including singular full sample Gram matrices. His Question 6.3 is for powers; this is a stronger first-test comparison for the specific already solved family (r,k,1) with one target exponent equal to one. Zhao arXiv:2612.13579v1 [Corollary 3.1](https://arxiv.org/html/2612.13579v1#S3) compares grouped threshold events and other smooth tests along a covariance path at different conditions. Neither quoted result supplies the above mixed determinant transfer at the minimal rows as stated. These are targeted comparisons, not proof of absolute novelty. The sharp spherical moment bound of Ouimet–Greaves arXiv:2609.20234v1 Corollary 3 was used in the earlier angle-based proof, not required by this cofactor argument.

The key remaining obstruction to multiple wide targets or a second nonunit wide exponent is the lack of a linear mixed-determinant expansion of the target power. The exact shared-column lemma (2) for any p and any increasing first f does not by itself solve that obstruction. Stronger arbitrary increasing tests on the scalar target are also not proved: geometric convexity is used in the scalar product theorem. The new proof does not assume Q6.2 and does not claim all conditional determinant-value moments are pointwise monotone; threshold-integrated comparison is the precise statement.

## Corollary: a shifted unit target determinant

In (1) replace D_B by det(M+B^T B) with any deterministic positive semidefinite k-by-k matrix M. Diagonalize M orthogonally (a rotation of B preserves Gaussian nondegeneracy). The shifted determinant expands as a nonnegative linear combination of ordinary principal Gram minors of B in the rotated basis, including the constant term. Apply (1) to each retained target subblock (the empty minor uses the one-wide comparison with just the scalar Z). All subblock widths are at most k, so the row count is still sufficient. Add the inequalities with their nonnegative coefficients. The same argument permits a nonnegative sum of unit determinants of fixed compressions, with nondegenerate compressed columns; rank-deficient compressions follow by deleting identically zero minors or continuity. This extends the unit target, not the first determinant test to shifted Grams or the second wide exponent to nonunit values.

## Internal numerical and exact checks

The direct raw two-complex-column conditional expansion in [verify_increasing_first.py](../../reproduce/2026-12-29-minimal-rows/block3/verify_increasing_first.py) keeps the gap G=|U−V| symbolic, includes the complex residual Wick contractions and phase integrations, and evaluates the real target determinant squared via the difference of two complex quadratic products. For nine fixed strictly PD covariance fixtures, scalar exponents h=0,1,2,3,5 and five rational shape shifts, it agrees exactly with the independent posterior shape-moment formula (225 comparisons). By the memoryless gap law, the upper-threshold conditional distribution is G=t+Exp(1); 225 exact upper-tail differences at five rational thresholds are nonnegative. These checks use a genuine non-power test rather than interpolating only positive first powers and assuming the stronger statement. They do not replace the general proof.

[verify_general_functional_qmc.py](../../reproduce/2026-12-29-minimal-rows/block3/verify_general_functional_qmc.py) directly compares the raw Gaussian moment with the posterior weighted Gram-minor expression at s=.2 with an indicator first test, using six fixed covariance models (r,k from 2 to 4, sizes including r<k and r>k, a zero scalar loading case, and saturated rows). The scalar target function is (1+R^1.5)^.6. Four independent scrambled Sobol panels of 2^16 points per case give positive first-separation ratios and agreement within approximately 1.92% between raw and posterior Laplace means; this is numerical only. The largest error was the zero-scalar-loading case and is refined unchanged, rather than replacing it.

Exploratory symbolic calculations in critical_gap_tail.py and gap_tail_h.py first examined the saturated h-specific gap tail matrices. This approach is superseded by the auxiliary shared-column proof for arbitrary f and real exponents. A related exact finite range conditional-value result (not needed for (1)) is recorded separately in [gap_derivative_finite.md](gap_derivative_finite.md).

The unchanged zero-scalar-loading case was refined using six new 2^19-point scrambles: relative raw/posterior mean discrepancy fell to 0.5611%, with mean first-separation ratio 1.4747. Frozen input and error records are retained. It remains a numerical cross-check, particularly since an indicator test has a discontinuity.
