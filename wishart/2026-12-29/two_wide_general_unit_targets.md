# Two arbitrary wide blocks and a scalar: unit target powers, arbitrary first power

> **Later result on the same date:** See [the full unit-wide-target theorem](full_unit_wide_target.md) for arbitrary positive real first and scalar exponents, including saturated rows. The restricted results below and the failed stronger criteria are retained as derivation history.

2026-12-29, first block extension of the width-two explicit certificate.

For ordered widths (r,k,1), with N>=max(r,k,2) independent identically distributed centered real Gaussian rows, strictly positive definite full row covariance, any positive real first determinant exponent alpha, and both target exponents equal to one, the first weighted separation holds:
```math
\mathbb E[D_A^\alpha D_B R]\ge\mathbb E[D_A^\alpha]\mathbb E[D_B R].
```
Equality holds precisely when the first block has zero cross covariance with both targets. The remaining two-block separation is classical; therefore the prescribed wide-first order satisfies every inequality in Q6.3 at all admissible N>=max(r,k) provided max(r,k)>=2. In particular this now handles the **equal-width family (k,k,1), k>=2, one arbitrary positive first exponent, unit other determinant and scalar exponents**, not merely width two. The unequal-width existence-of-order overlap with Dec 24 is explicitly acknowledged. This still does not assert Q6.2 or arbitrary nonunit target exponents.

## 1. A determinant moment after the first determinant tilt

Use regression as in the width-two note. Let C be the residual covariance of the k+1 target columns, K=L^T L>=0 the loading covariance, B=C+K the marginal, and d=2alpha>0. The normalized determinant tilt gives target Gram MGF
```math
\Phi_d(T)=\det(I-2BT)^{-(N+d)/2}\det(I-2CT)^{d/2}.
```
For the first k target columns, denote by C0,K0 their leading k-by-k submatrices, and by c,u the cross columns of C,K to the scalar target. Define mixed determinant coefficients by
```math
\det(C_0+zK_0)=\sum_{j=0}^k e_j(C_0,K_0)z^j,
\qquad
a_j(d)=(N-j)_{\underline{k-j}}(N+d)_{\underline j}.
```
Here the falling factorial with index zero is one. Then the normalized tilted expectation of the unit target determinant is
```math
M_d(C_0,K_0)=\mathbb E_d D_B=\sum_{j=0}^k a_j(d)e_j(C_0,K_0).\qquad (1)
```
Proof: after whitening the residual covariance C0, condition on the regression mean M. For an N-by-k iid standard real Gaussian G, Cauchy–Binet and a determinant expansion in subsets of deterministic mean columns give
```math
\mathbb E_G\det((G+M)^T(G+M))
=\sum_{j=0}^k (N-j)_{\underline{k-j}} e_j(I,M^TM).
```
Indeed, each k-row minor squared has mixed terms of distinct subsets of random columns with zero expectation because some independent centered Gaussian column appears exactly once. For fixed deterministic column subset of cardinality j, project the other k-j independent Gaussian columns onto its orthogonal complement: its expectation is (k-j)! times the chosen j-column Gram determinant inside that k-row submatrix. In the sum over k-row subsets, each j-row minor appears binomial(N-j,k-j) times. This gives the claimed falling factorial. The determinant first-block tilt changes the conditioning Gram to a central Wishart with real row-shape N+d. Every j-column principal minor of the mean Gram has expectation (N+d)_{falling j} times the corresponding j-column minor of K0, including zero if its loading rank is deficient. This follows from the standard central Wishart determinant moment, e.g. its triangular/Bartlett independent chi-square factorization. Undo the residual whitening to get (1). Equivalently, (1) is a polynomial identity of the stated MGF, valid for all PSD K0, with no restriction on its rank (one can choose a width-k first block N>=k for any such K0).

## 2. Scalar Laplace derivative

Write c for C's leading/scalar cross column and u for K's, and c_* = C_scalar, k_* = K_scalar for the two scalar variances. Let b=c+u. Insert a scalar Laplace variable s>=0; the target MGF for the leading block acquires marginal prefactor
```math
F_d(s)=(1+2(c_*+k_*)s)^{-(N+d)/2}(1+2c_*s)^{d/2}.
```
The leading covariance pair becomes
```math
B_0(s)=B_0-\frac{2s}{1+2(c_*+k_*)s}bb^T,
\qquad C_0(s)=C_0-\frac{2s}{1+2c_*s}cc^T,\qquad K_0(s)=B_0(s)-C_0(s).
```
This follows by the block determinant formula. They are posterior covariances under common noisy scalar observation, hence B0(s)>=C0(s)>0 (order monotonicity of matrix inverse with a common positive semidefinite precision addition, with the scalar Schur form as above). Applying (1) and differentiating at s=0 yields
```math
\mathbb E_d[D_B R]=[Nc_*+(N+d)k_*]M_d
+2c^T\nabla_C M_d c+2[b^T\nabla_K M_d b-c^T\nabla_K M_d c].\qquad (2)
```
All differentiations are local moment identities; no inverse determinant moments or singular conditional kernels needed.

## 3. A dimension-uniform certificate

Assume first K0>0. Congruence of the wide target block allows K0=I and C0=diag(x1,...,xk), with each xi>0; these changes multiply the target determinant by a positive constant. By independent coordinate sign flips both gradients in (2) are diagonal. For each coordinate i let
```math
P_i(d)=\sum_{S\subseteq[k]\setminus\{i\}}a_{|S|}(d)\prod_{j\notin S,\ j\ne i}x_j,
\qquad
Q_i(d)=\sum_{S\subseteq[k]\setminus\{i\}}a_{|S|+1}(d)\prod_{j\notin S,\ j\ne i}x_j.
```
These are exactly the diagonal derivatives in C0 and K0 respectively, and M_d=x_i P_i(d)+Q_i(d). At d=0 all a_j(0) equal a0=N_{falling k}; P_i(0)=Q_i(0)=R_i=a0 prod_{j ne i}(x_j+1), and M_0=(x_i+1)R_i. Write Delta P_i=P_i(d)-R_i, Delta Q_i=Q_i(d)-R_i, Delta M=M_d-M_0. They are nonnegative because all falling-factorial ratios below are nondecreasing in d>0.

Subtract (2) at d=0. The difference is
```math
\mathcal{D}=N\Delta M c_*+[(N+d)\Delta M+dM_0]k_*
+2\sum_i[\Delta P_i c_i^2+2\Delta Q_i c_i u_i+\Delta Q_i u_i^2].
```
The positive scalar-variance coefficients let us use the Schur lower bounds c_*>=sum c_i^2/x_i, k_*>=sum u_i^2. For each i the remaining quadratic form in (c_i,u_i) has matrix
```math
H_i=\begin{pmatrix}
(N+2)\Delta P_i+N\Delta Q_i/x_i & 2\Delta Q_i\\
2\Delta Q_i &(N+d)x_i\Delta P_i+(N+d+2)\Delta Q_i+dM_0
\end{pmatrix}.
```
To prove positivity uniformly, observe
```math
a_j(d)=a_0\prod_{\ell=0}^{j-1}\left(1+\frac{d}{N-\ell}\right),\qquad
\Delta a_{j+1}=\Delta a_j+\frac{d}{N-j}(a_0+\Delta a_j).
```
For j=0, Delta a1=d a0/N<=N d a0/4 since N>=2. For j>=1, Delta a_j>=d a0/N and N-j>=1, so
```math
\Delta a_{j+1}\le(1+N+d)\Delta a_j
\le\frac{(N+2)(N+d+2)}4\Delta a_j.
```
Multiplying by the nonnegative complementary products of x_j and summing over subsets gives
```math
4\Delta Q_i\le (N+2)(N+d+2)\Delta P_i+N d R_i.
```
Now, using M0/x_i>=R_i and retaining only two nonnegative products of the diagonal terms,
```math
(H_i)_{11}(H_i)_{22}\ge
\Delta Q_i[(N+2)(N+d+2)\Delta P_i+N d R_i]
\ge4(\Delta Q_i)^2.
```
(In fact the omitted product N(N+d+2)(Delta Q_i)^2/x_i is strictly positive.) Both diagonals are positive for d>0, so H_i is positive definite. The original difference is at least the sum of these nonnegative forms plus the positive scalar Schur-remainder contributions.

For singular K0 approximate by K with positive definite leading block, use polynomial continuity, and follow the extra Schur remainder term in the original basis. It is N Delta M times c_*-c^T C0^{-1}c, strictly positive if K0 is nonzero because the mixed coefficient e1(C0,K0)>0 and Delta a1>0. If K0=0 then PSD forces u=0, and the formula reduces to D=d k_* M0, strictly positive iff k_*>0. This proves the theorem and equality characterization. The proof includes N=k, where the conditional Loewner monotonicity of product target moments is not assumed.

## Internal and external overlap

The main width-two certificate in two_wide_unit_targets.md is a special direct cumulant proof and explicit negative-coefficient test; the uniform argument above replaces its dimension-specific bound. The earlier Dec 24 [scale-gradient work](https://github.com/IhreAugen/wishart-research-log/blob/3554f3f91308c1192f3b5ee71e4aff7715731f92/wishart/2026-12-24-scale-gradient.md) already solved the existence-of-order question for *unequal* widths with scalar exponent one and arbitrary positive wide powers, by scalar-first separation. No duplicate novelty claim there. The present fixed wide-first order and equal-width family are the added statement, and the equal-width case does not follow from that earlier covariance-order proof. Compare Haoming Wang arXiv:2611.40994v1 Q6.3 and Lemmas 5.4, 5.6 (general sufficient row count total width minus one; tail two-block valid at all nondegenerate rows), and Guangqian Zhao arXiv:2612.13579v1 Corollary 3.1 (grouped covariance interpolation at larger row thresholds). The standard determinant moment machinery is classical; new candidate result is the dimension-uniform quadratic bound for this specific low-row first separation. No priority opinion beyond targeted searches.

The [December 14 equal-width lower bound](https://github.com/IhreAugen/wishart-research-log/blob/3554f3f91308c1192f3b5ee71e4aff7715731f92/wishart/2026-12-14-width-threshold.md) gives failure of fixed scalar-first separation at N=k for arbitrary prescribed positive powers of two equal-width determinants, including the unit target powers under discussion. It also excludes every preselected order for three equal-wide blocks after independent-column augmentation. The present equal-two-wide-plus-scalar theorem therefore genuinely selects a different universal ordering, not a disguised revival of the scalar-first argument. It does not contradict the three-equal-wide obstruction because one target here must be scalar.

Replay: `python verify_two_wide_general.py` matches six independently expanded raw centered Gaussian row Wick moments (including N=r=k=3 and k=4 with rank-deficient regression) against a separate mixed determinant expansion using exact rational dual numbers to differentiate the scalar Laplace tilt. It also checks 320 exact quadratic certificates for target widths 1–8 and the complete determinant-mixed derivative identity for 160 of those (widths 1–4), plus an explicit independent width-two formula check at a fractional shift. Raw Wick normalizers and tilted moments are exact integers/rationals. These tests complement, not replace, the dimension-uniform proof.

### Same-covariance exact order demonstration

A small reader's example connects Dec 14's scalar-first obstruction to the new wide-first result. With N=r=k=2 and all exponents one, take standard scalar Z, conditionally independent across real rows, with the two width-two conditional residual blocks each covariance I2 and cross covariance (99/100)I2. Load the first column of A by +(1/100)Z and the first column of B by −(1/100)Z; both second-column loadings are zero. This covariance is strictly PD (conditional residual eigenvalues 1±99/100; scalar variance one). Exact real-row Wick calculation gives **on that same covariance**
```math
\begin{aligned}
\mathrm{Cov}(R,D_A D_B)&=-12001281/3906250000,\\
\mathrm{Cov}(D_A,D_B R)&=1210229967203/31250000000,\\
\mathrm{Cov}(D_B,R)&=1/2500.
\end{aligned}
```
The corresponding B-first difference equals the A-first one by symmetry. Independent normalized determinant-tilt MGF evaluation verifies the large positive wide-first value. The scalar-first step fails, but the wide-first step and the remaining B/scalar step work. This is not a proof of the universal ordering; it is an exact illustrative instance. Replay `python order_example_exact.py`. The user may prefer to try the two-row first-column projection or direct Gaussian fourth moments before seeing these values.
