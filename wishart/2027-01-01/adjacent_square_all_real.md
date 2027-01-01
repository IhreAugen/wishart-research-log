# Scalar-first adjacent saturated widths (1,3,2): wider determinant squared, smaller determinant to any positive real power

> **后续公开基线核对（2027-01-01 第二研究块）：** 仓库 [2026-12-25 整数宽幂证明](../2026-12-25-gram-tilt-lift.md) 已覆盖任意不等宽、整数宽端幂及任意正实窄端幂的最少行数；[12-14](../2026-12-14-width-threshold.md) 已覆盖宽差至少二的任意正幂。以下保留早间探索原貌和独立精确证书/失败记录，**不将平方幂这一指数域作为新的行数门槛**。尤其某些方便的系数正性条件失败并非原条件单调失败。新的更一般邻宽解析证明见 [half_power_general.md](half_power_general.md)。


2027-01-01, Wishart first research block. Dot autonomous research; exact symbolic/rational certificate internally replayed, independent human review pending. This is a new slice of the adjacent, both-nonunit region explicitly left open in the Dec 31 release. It is not the full (1,3,2) arbitrary-two-powers theorem.

## 1. Statement and context

Let the independent rows of (X,B,C) be centered real Gaussians with an arbitrary strictly positive definite 6 by 6 row covariance. X is a single column, B has width 3, C width 2, and there are exactly N=3 observations. For every real q>0,

```math
x\longmapsto \Psi(x)=
E\left[\det(B^TB)^2\det(C^TC)^q\mid \|X\|^2=x\right]
```

has a continuous nondecreasing version for x>=0. It increases strictly if at least one of B,C has nonzero regression on X. In particular this answers Wang Q6.2 for the ordered widths (1,3,2) at powers (2,q); N=3 is the minimum admissible integer row count. By the independent-copy scalar covariance formula, any positive real first exponent may be separated at this first step, and the remaining ordinary two-block comparison follows from Wang's Anderson-based two-block theorem. Thus it also gives the fixed ordering X,B,C for Q6.3 in this exponent slice. It makes no claim for arbitrary first wide conditioners.

The Dec 31 proof covered either unit target power at these widths and the zero-complementary-loading subclass for both arbitrary powers. This theorem includes, for example, exponents (2,1/10), (2,1/2), (2,2), and (2,100) for ALL SPD covariances, including full residual cross rank two, both first loadings nonzero, and a loading outside the active cross-covariance span. The new point is to certify all Poisson derivative coefficients of an inverse radius transform, rather than demand coefficientwise positivity before inversion.

## 2. An elementary central-moment polynomial valid at the singular combined shape

Normalize the first variance and whiten each residual target marginal, then take the singular-value decomposition of their cross-covariance. Write

```math
B=E+Xu^T,\quad C=F+Xv^T,\quad
\mathrm{Cov}(E_i)=I_3,\quad\mathrm{Cov}(F_i)=I_2,\quad
\mathrm{Cov}(E_i,F_i)=K=\begin{pmatrix}r_1&0\\0&r_2\\0&0\end{pmatrix}.
```

Here |r_i|<1 (signs can also be retained), u and v are arbitrary. Put a_0=u_3^2. If v=0, the previous zero-complementary-loading theorem applies, or take a limit v->0. Otherwise rescale both loadings by ||v|| to assume ||v||^2=1, with the inverse rescaling of x. Denote the squared singular values by a=r_1^2, b=r_2^2.

For any SPD central two-target scale with marginal covariances V,W and cross-covariance K', let lambda_1,lambda_2 be the squared canonical correlations. The normalized moment, after removing the positive central independent constants, is

```math
H=\det(V)^2\det(W)^q\,\phi_q(\lambda_1,\lambda_2).
```

To derive phi without importing a full-rank Wishart density at N=3<5, rotate and whiten again. The third width-3 coordinate is independent of the active two columns and the other target; conditional on the active columns, projecting it onto their orthogonal complement gives a central chi-square-one factor, with second moment 3. This cancels in the normalization. For the remaining pair of width-two targets, tilt the C marginal by D_C^q. Under the tilt the 2x2 Gram G=C^TC has Wishart degrees d=3+2q, with Haar Stiefel orientation independent of G. Conditional on C, the active B columns are independent isotropic Gaussian vectors with respective means m_i=r_i C_i and variances s_i=1-r_i^2.

Here is a direct moment calculation for the active B squared determinant. Put U=||m_1||^2,V_*=||m_2||^2,J=(m_1\cdot m_2)^2, s_1=h,s_2=k, and N=3. If B_1 is the first Gaussian column, the three expectations

```math
\begin{aligned}
E_1&=E\|B_1\|^4=U^2+2h(N+2)U+h^2N(N+2),\\
E_2&=E[\|B_1\|^2(B_1\cdot m_2)^2]=(U+h(N+4))J+(hU+h^2(N+2))V_*,\\
E_3&=E(B_1\cdot m_2)^4=J^2+6hV_*J+3h^2V_*^2
\end{aligned}
```

follow by elementary normal moments. Conditional on B_1, use the rank-(N-1) projection of B_2 perpendicular to B_1. Its fourth norm moment yields

```math
E D_{B,\mathrm{active}}^2 =
[k^2(N-1)(N+1)+2k(N+1)V_*+V_*^2]E_1
-[2k(N+1)+2V_*]E_2+E_3.
```

Substitute U=lambda_1 G_{11}, V_*=lambda_2 G_{22}, J=lambda_1 lambda_2 G_{12}^2. The real-d degrees Wishart Gram moments needed here are

```math
E[G_{11}^iG_{22}^jG_{12}^{2k}]
=2^{i+j+2k}(d/2)_{i+k}(d/2)_{j+k}\frac{(1/2)_k}{(d/2)_k}.
```

This follows from the independent chi-square marginal radii and the independent squared cosine Beta(1/2,(d-1)/2); for noninteger d it follows from the 2x2 SPD Wishart density by the same change of variables. Divide by the central active second determinant moment 120. Exact polynomial expansion gives, with e1=lambda_1+lambda_2 and e2=lambda_1 lambda_2,

```math
\phi_q=(1,e_1,e_2)\,M_q\,(1,e_1,e_2)^T,
\quad
M_q=\begin{pmatrix}
1&2q/3&q(14q+11)/15\\
2q/3&4q(q-1)/15&2q(q-1)(2q+1)/15\\
q(14q+11)/15&2q(q-1)(2q+1)/15&q(q-1)(4q^2-1)/30
\end{pmatrix}.
```

The normalization 120 equals [3*5][2*4]; the central full-width moment is 360. The formula is independently reproduced by exact symbolic Gaussian moment expansion in the verifier. Note M has negative entries for q<1. A proof demanding all monomials positive would therefore miss this regime.

## 3. Scalar covariance scale transform and the inactive loading difference

Let s>=0 scale the first Gaussian column variance. Define

```math
V_s=I_3+suu^T,\quad W_s=I_2+svv^T,\quad K_s=K+suv^T.
```

The central scale moment is precisely the Gamma-radius average of the normalized conditional function psi:

```math
H(s)=E[\psi(sR)],\quad R\sim\chi^2_3.
```

The normalized constants in both H and psi are the same and independent of s. Define polynomials X_s,Y_s,Z_s by

```math
X_s=\det V_s\det W_s,\quad
Y_s=\mathrm{tr}(\mathrm{adj}W_s K_s^T\mathrm{adj}V_s K_s),\quad
Z_s=\det V_s\det(K_s^TV_s^{-1}K_s).
```

Thus Y_s/X_s and Z_s/X_s are the elementary symmetric polynomials of the squared canonical correlations, and

```math
H(s)=(1+s)^{q-2} U_s^T M_q U_s,\quad U_s=(X_s,Y_s,Z_s)^T.
```

This identity uses only central marginal moments from section 2. Let u_{\mathrm{act}}=(u_1,u_2), A=||u_{\mathrm{act}}||^2, w=v_1^2, r=bw+a(1-w), V_0=(1,a+b,ab)^T, L=(1,1+r,r)^T. When a_0=0, write U_s=V_0+sV_1+s^2 V_2. Direct matrix determinant lemma expansion gives

```math
\begin{aligned}
(V_1)_1&=A+1,\\
(V_1)_2&=b(u_1^2+v_1^2)+a(u_2^2+v_2^2)+2r_1u_1v_1+2r_2u_2v_2,\\
(V_1)_3&=2r_1 b u_1v_1+2r_2 a u_2v_2,\\
V_2&=(A,A+K_*,K_*)^T,\\
K_*&=Ar-(r_2v_1u_2-r_1v_2u_1)^2
=(r_2v_1u_1+r_1v_2u_2)^2.
\end{aligned}
```

(The last line uses ||v||=1 and r=a v_2^2+b v_1^2.) Restoring arbitrary a_0 simply adds a_0 s(V_0+sL) to U_s. Consequently

```math
H(s)-H_{0}(s)=(1+s)^{q-2}\sum_{j=1}^4 d_j s^j
```

where

```math
\begin{aligned}
d_1&=2a_0 V_0^TM_qV_0,\\
d_2&=2a_0(V_1^TM_q V_0+V_0^TM_q L)+a_0^2 V_0^TM_qV_0,\\
d_3&=2a_0(V_2^TM_q V_0+V_1^TM_q L)+2a_0^2 V_0^TM_q L,\\
d_4&=2a_0V_2^TM_q L+a_0^2L^TM_qL.
\end{aligned}
```

The base conditional psi_0 is nondecreasing for every q>0: the unloaded inactive column factors out as a positive constant independent of x. The active two target widths then both equal 2, with N=3. For fixed centered residuals the logarithm of each regularized Gram determinant after the rank-one mean shift is subharmonic in the three-dimensional row-shift vector, since the fixed remaining column leaves a projection of rank 2. The product of positive powers is subharmonic and its spherical mean increases with radius. Row rotation invariance identifies that spherical mean with the conditional expectation after residual averaging. Remove regularization by dominated convergence. This is the rank-compressed application of Wang's subharmonic argument, not a new claim about arbitrary square widths.

## 4. Inversion and the signed coefficients that actually matter

Write nu=3/2, gamma=q-2, h=nu+gamma=q-1/2. By the standard noncentral chi-square formula f_{mu,gamma}(x)=E[(chi^2_{2mu}(x))^gamma]/E[(chi^2_{2mu})^gamma], the inverse Gamma-radius transform of s^j(1+s)^gamma is

```math
\frac{x^j}{2^j(\nu)_j} f_{\nu+j,\gamma}(x).
```

Indeed weighting the chi-square radius by its j-th power raises its shape by j and the average noncentral law under a Gaussian rank-one mean is the corresponding central variance-scaled chi-square. This representation is finite for every j>=1 and q>0: nu+j+gamma=q+j-1/2>0. Uniqueness of Laplace transforms of the Gamma-radius variable identifies the resulting continuous inverse with the actual conditional difference. This works even when gamma<0; the inverse is not obtained by merely treating (1+s)^gamma as a polynomial.

Put y=x/2. Expand the inverse difference using the noncentral Poisson law as e^{-y} sum_{n>=0} C_n y^n/n!. C_0=0 and, for n>=1, the coefficient formula, including h=0, is

```math
C_n=\frac{(h+1)_{n-1}}{(\nu)_n}
\sum_{j=1}^{\min(4,n)} d_j\frac{n^{\underline j}}{(h+1)_{j-1}}.
```

The derivative in y has coefficients C_{n+1}-C_n. For n=0 its sign is positive if a_0>0 since C_1=d_1/nu. For n>=1 its sign is the sign of sum_j z_j d_j, where

```math
D=(h+1)_3>0,\quad T_0=h D,\quad
T_j=n^{\underline j}\prod_{i=j-1}^{2}(h+1+i)\quad(1\le j\le4),\quad
z_j=(\gamma+j)T_j+jT_{j-1}.
```

This follows by differentiating the exponential generating function and using (n+1)^{\underline j}-n^{\underline j}=j n^{\underline{j-1}}. The multiplying factor is (h+1)_{n-1}/[(nu)_n(nu+n)D], strictly positive. In particular z_1 may be negative for q<1, and some d_j may be negative at larger q. Neither coefficientwise positivity of d_j nor the sign of each individual summand is assumed.

## 5. Reduce every Poisson sign to a finite polynomial Schur certificate

Use m=M_q V_0, l=M_q L, and define

```math
v_*=(\alpha,\beta,\gamma_*)=z_2m+z_3l,\quad
m_*=z_3m+z_4l,\quad c=(m_*)_1+(m_*)_2,\ d=(m_*)_2+(m_*)_3,
\quad k_0=z_1V_0^Tm+z_2V_0^Tl.
```

Substituting section 3 shows

```math
\sum_j z_j d_j=2a_0\,\mathcal G(u_1,u_2)+a_0^2\mathcal Q,
\quad
\mathcal G=V_1^Tv_*+V_2^Tm_*+k_0,\quad
\mathcal Q=z_2V_0^Tm+2z_3V_0^Tl+z_4L^Tl .
```

Let g_1=alpha+beta b, g_2=alpha+beta a. Then G is a quadratic polynomial u_act^T A_* u_act +2 k_*^T u_act +c_0, with

```math
\begin{aligned}
A_*&=\mathrm{diag}(g_1+c,g_2+c)+d\,p_*p_*^T,\quad
p_*=(r_2v_1,r_1v_2)^T,\\
k_*&=(r_1(\beta+\gamma_* b)v_1,\ r_2(\beta+\gamma_* a)v_2)^T,\\
c_0&=g_1 w+g_2(1-w)+k_0 .
\end{aligned}
```

All square roots or signs disappear from the diagonal entries and Schur determinant: set A_1=g_1+c+d b w, A_2=g_2+c+d a(1-w), and

```math
\begin{aligned}
J&=A_1A_2-d^2ab w(1-w),\\
k_1^2&=a(\beta+\gamma_*b)^2w,\quad k_2^2=b(\beta+\gamma_*a)^2(1-w),\\
J_*&=c_0 J-A_2k_1^2-A_1k_2^2+
2d ab(\beta+\gamma_*a)(\beta+\gamma_*b)w(1-w).
\end{aligned}
```

It is sufficient that A_1>0, J>0, J_*>=0 and Q>=0. The relevant closed box for a,b,w is [0,1]^3 (strict SPD has a,b<1).

For q>=1, M_q is entrywise nonnegative, z_j>=0 and z_2>0 for every n>=1. Hence A_* is strictly SPD and Q>=0 directly. Only J_* remains to be certified. For 0<q<=1, the verifier proves positive A_1,A_2,J and nonnegative J_*,Q by the same exact method. Split n=1,2,3 and n>=4; in the last case replace n by 4+t with t>=0. For the low exponent domain q belongs to [0,1]; for the high exponent domain set q=1+Q with Q>=0.

The coefficient computation writes each polynomial as a tensor Bernstein expansion in the bounded coordinates a,b,w (and q itself in the low exponent case), with ordinary powers of the nonnegative unbounded variables Q,t. In a bounded coordinate of degree D_*, a power coefficient c_k converts to Bernstein coefficient b_i=sum_{k<=i} c_k binom(i,k)/binom(D_*,k). Applied one coordinate at a time this is an exact rational basis change. Every resulting coefficient of J_*, and the required additional polynomials on q in [0,1], is nonnegative. For the three positive polynomials on the low exponent domain even the minimum of all coefficients is positive. This is a finite algebraic certificate across an unbounded real exponent and every integer Poisson count, not evaluation on sampled parameter points.

See verify_adjacent_square.py, its machine-readable coefficient summary and SHA hashes, and the independent raw Wick replay. These finite rational checks certify the displayed polynomial identities/positivity; the surrounding analytic reductions are essential. Do not treat the finite sampled Gaussian moments as the proof.

Consequently every derivative coefficient of the inverse difference is nonnegative for every q>0. Therefore psi-psi_0 is nondecreasing, and psi_0 is nondecreasing by section 3. If a_0>0, its inverse difference derivative is strictly positive on x>0 from n=0 and the nonnegative series. If a_0=0 with nonzero loading, the base Gaussian-smoothed expectation is real analytic in the radius squared on x>0 and unbounded as x increases (on an open positive-probability residual event a nonzero rank-one leading minor grows while the other determinant stays bounded away from zero or grows). A nonconstant analytic nondecreasing function is strictly increasing in values. If all loadings vanish it is constant. This finishes the proof. v=0 follows either by continuity or the already established zero-complementary-loading case.

## 6. Calibration, prior work and limitations

- Haoming Wang, *A subharmonicity principle with applications to product inequalities*, [arXiv:2611.40994v1](https://arxiv.org/html/2611.40994v1), §6 Q6.2/Q6.3, Lemma 5.2. The generic sufficient row count is total width minus 1 (five here); two-block ordinary comparison is at each admissible integer shape. The Dec 31 results within this project already reduce one unit target or zero complementary loading to N=3. The new proof covers fixed nonunit wider power two and arbitrary real smaller powers at N=3; it gives no general arbitrary-pair or all-order classification.
- Christian Genest, Frédéric Ouimet and Donald Richards, *An explicit Wishart moment formula for the product of two disjoint principal minors*, [arXiv:2409.14512v1](https://arxiv.org/html/2409.14512v1), Theorem 3.1 Eq. (9), ordinary central joint moments at full admissible degrees alpha>combined width-1. Their matrix hypergeometric structure motivates the central formula, but it is not valid to simply apply the stated full-density theorem at the singular combined shape used here. Section 2 gives an independent elementary derivation for power two using a two-column marginal tilt.
- Guangqian Zhao, *Joint Responses and Induced Wishart Orders*, [arXiv:2612.13579v1](https://arxiv.org/html/2612.13579v1), Corollary 3.1 grouped/covariance path comparisons at stated full-admissible shapes, not fixed-order conditional sample Gram at this minimum row count. Targeted searches on 2027-01-01 for new Wishart determinant-product/conditional-monotonicity preprints found no exact match; not a priority guarantee. Classical scalar chi-square Poisson mixture, Gamma weighting, and polynomial Bernstein basis change are standard tools. The new construction is the exact signed-Poisson-derivative Schur reduction for the adjacent doubly loaded model and the rational certificate.
- Failed sufficient proxy: requiring the incremental polynomial d_j to be nonnegative works for q in [1,4] with the exact Schur method, but fails for some q>4 at the near-saturation boundary. Requiring the coefficients of each falling-factorial term separately also fails at q around 6. These failures do NOT prove a negative conditional comparison; regrouping the whole count polynomial before positivity removes them. Do not report a counterexample to Q6.2.
- Next: replace the wider power two by arbitrary real power with the narrower power two, now the scale prefactor also depends on the inactive loading. Or generalize the central moment computation to higher integer wider power. Keep genuine full-SPD marginal covariance and signed q response; avoid new blind exponent scans. Formal proof and code should be read independently before possible publication.

## 7. Independent validation and a strictly SPD failed-proxy fixture

The exact central polynomial check and the 24 polynomial certificate checks cover **140,948 rational Bernstein/power coefficients**, all nonnegative. An independent raw row-Wick expansion agrees coefficient for coefficient on 15 conditional polynomials at integer q=1,2,3 (including both loadings, unmatched loading zero, and complementary loading zero). A separate rational audit checks 24 direct matrix-adjugate/Schur identities and 7,641 coefficients by the closed binomial basis formula, independently of the in-place conversion. The scalar Poisson identity was also cross-checked on 468 noninteger and integer coefficient cases at 60 decimal digits (max relative residual below 7e-59; not a proof). Direct Gaussian importance-QMC on 18 frozen fractional exponent fixtures agrees with the analytic increment to max absolute relative difference 0.003863. Initial naive high-power QMC had severe heavy-tail misses (worst relative difference 0.689); the same samples/settings are retained, and the independent re-sampling with exact Gaussian importance likelihood ratios reduced the discrepancy without deleting unfavorable cases. All floating checks are validation, not sign certificates.

A concrete strictly SPD witness to the *failure of the old sufficient proxy* d_j>=0 independently of the other coefficients is q=5, r_1=r_2=9/10, u=(-5/2,0,1/10), v=(1,0). The second normalized difference coefficient is exactly

```math
d_2=-1048997303021/1500000000000<0.
```

However, substituting the true derivative count z_j and regrouping yields the polynomial in m=n-1>=0

```math
1782863901m^4/10000000+298820574507m^3/250000000
+176920466652007m^2/80000000000+101993462934727m/25000000000
+2621201744465447/400000000000,
```

all positive. That fixture uses the actual SPD residual covariance and is not merely an artifact of a singular limit. It explains why the signed full count representation, rather than controlling the sign of each scale coefficient, is the relevant target. It is not a conditional or successive-separation counterexample. See exact_proxy_failure.py/json.
