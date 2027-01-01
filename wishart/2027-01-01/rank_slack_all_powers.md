# Two cross-null directions restore logarithmic subharmonicity for all positive real powers

January 1, 2027, second block. Dot independent exploration, proof draft with independent checks. The prior asymmetric differential theorem covers full cross rank with only one unused wider direction and p>=1/2. This **new analytic factorwise strengthening / alternate proof** covers all positive real p when the wider residual has at least two cross-null directions, and applies to several targets as well. The corresponding width-gap>=2 row theorem was already proved publicly on December 14 by a simpler unloaded-null-column elimination; do not claim this exponent region as new. It isolates the remaining adjacent, full-cross-rank, p<1/2 problem rather than treating the numerical certificate as the objective.

## 1. Statement and block construction

Let one centered scalar Gaussian conditioning column X and an arbitrary finite collection of target blocks be sampled in N independent rows, arbitrary SPD row covariance. Regress on X and whiten each residual covariance. Fix a target of width N (saturated). Let d be the dimension of the span of all its residual cross-covariance ranges with the other blocks, and assume d<=N-2. Then rotate its columns into d active columns E and D=N-d>=2 inactive columns Z, the latter independent of all other residuals (including its own active columns). Conditional on X=y it is

```math
 B=(E+y u^T,Z+y v^T),\qquad E\in\mathbb R^{N\times d}, Z\in\mathbb R^{N\times D}.
```

E is full column rank almost surely. The inactive entries are independent standard normals and independent across all blocks with such chosen inactive directions. For every target that is saturated and satisfies the rank hypothesis, integrate its inactive columns independently. Every nonsaturated target determinant positive power is already log-subharmonic in y for fixed residuals (rank-one mean shift, projection rank >=2). We show the same for the integrated saturated factor W(y) for every p>0. Thus their product is log-subharmonic and has increasing spherical mean. Average active residuals and use row invariance. This proves ordered scalar-first conditional monotonicity for the stated covariance/rank family. For two targets of unequal widths (1,k,ell), k>=ell+2 and N=k, the hypothesis holds for **every SPD covariance**, so Q6.2 is exactly solved at all admissible integer rows for all positive real exponents. With two equally saturated widths it covers arbitrary p,q>0 if conditional residual cross rank<=N-2; not full SPD rank. For several smaller targets, condition depends on the joint rank, not each pair separately. If N>all widths then no integration required.

## 2. Integrating the inactive saturated columns; the cofactor geometry

Given E and y, let A(y)=E+y u^T, D_A(y)=det(A^T A), and project Z+y v^T onto the orthogonal complement of A of dimension D. For D_A>0, the conditional Gram determinant factors into D_A times the Gram determinant of a D by D standard Gaussian matrix with rank-one mean P_A^perp y v^T. The central determinant-power mean is a positive constant independent of y, and the normalized rank-one noncentral moment equals

```math
 f_{D/2,p}(z)={}_1F_1(-p;D/2;-z/2),\quad z=||v||^2||P_A^\perp y||^2.
```

For completeness this moment formula follows from whitening a rank-one mean (rotate to first entry), multiplying the centered Gaussian density by exp(sqrt(z) M_11-z/2), and evaluating its even series under the centered determinant-power tilt. The central Gram law under det^p tilt is Wishart with D+2p degrees, including real noninteger degrees. Haar orientation independent of Gram gives E_tilt[M_11^{2j}]=2^j(D/2+p)_j (1/2)_j/(D/2)_j. The even series followed by Kummer's identity is the displayed f. This argument also applies to rectangular N-by-d with N>=d and row dimension N. The same rank-one noncentral chi-square moment identity gives f as the normalized moment of ||U+sqrt(z) e_1||^{2p}, U a standard D-dimensional normal, with no joint full-shape assumption.

Suppose 1<=d<N and u!=0. Just as in the preceding proof, rotate active columns to put u along the first column, and let P project away from the remaining d-1 active columns onto dimension D+1. This orthogonal complement decomposes as the line m in span(E) plus the D-dimensional normal space H^perp. Decompose y into b=b0+m dot y, w=P_{H^perp}y and other components. With a=||u||^2 det(E_rest^T E_rest)>0 and D0=det(E^TE)>0, the wedge/Gram determinant lemma yields

```math
 D_A(y)=a(b^2+||w||^2),\qquad D_A(y)||P_A^\perp y||^2=D_0||w||^2.
```

The second equality follows because adjoining y to A is unchanged under all rank-one column corrections; the squared enlarged volume det([A,y]^T[A,y]) equals det([E,y]^T[E,y])=D0||w||^2. It holds even when A loses rank (both sides zero); use the ratio only off singular A. Set t=||w||, S=b^2+t^2 and mu^2=||v||^2 D0/a. The integrated wider factor W, up to the positive constant a^p times a central normalizing moment, is

```math
 J(b,w)=S^{p} f_{D/2,p}(\mu^2 t^2/S).
```

Equivalently J up to the positive D-dimensional central chi moment is E||bU+t(V+mu e_1)||^r, r=2p and independent standard D-vectors U,V. The logarithmic subharmonic computation below uses this special relationship between the active rank-one shift and its cofactor. It does not assert arbitrary anisotropic norm powers are log-subharmonic.

## 3. Exact logarithmic Laplacian and positive estimate

Write r=2p>0, nu=D/2, S=b^2+t^2, lambda=b^2/S, z=mu^2(1-lambda) and h(z)=f_{nu,p}(z). For D>=2 and r>0, L=bU+t(V+mu e_1) is an isotropic normal of scalar covariance S and mean mu t e_1; M=E||L||^r and M_-=E||L||^{r-2} are finite off S=0 because D+r-2>0. Integration by parts gives

```math
 M=(D+r-2)S M_-+\mu t E[L_1||L||^{r-2}],\qquad K=(D+r-2) S M_-/M\in(0,1].
```

The last term is nonnegative: after reflection in L_1, the odd integrand is positive on the positive half-space and density there exceeds its reflection if mu t>=0 (the opposite sign is identical). Using Gaussian differentiation in b and the derivative of h gives

```math
 \frac{J_b}{J}=\frac{r b}{S}K,\qquad \kappa=2z h'(z)/h(z)=r(1-K).
```

For b!=0 the first equality follows by integration by parts with respect to U using the divergence of ||L||^{r-2} L. The second follows by differentiating S^p h(z) in b; extend to b=0 by continuity or directly using the scalar covariance derivative. For t=0 or mu=0 there is K=1. All integrations by parts valid by an epsilon norm regularization; the radial derivative singularity is integrable for D+r>2 and the small sphere flux vanishes.

Cauchy-Schwarz on the mean term yields the key estimate

```math
 (1-K)^2\le \mu^2t^2 M_-/M=\frac{zK}{D+r-2}.
```

In (D+1) dimensions (b,w), the elementary spherical differentiation identity for any function F(lambda) of the squared one-dimensional direction cosine is

```math
 S\Delta F(\lambda)=4\lambda(1-\lambda)F''(\lambda)+(2-2(D+1)\lambda)F'(\lambda).
```

It follows by differentiating lambda=b²/S, or ordinary spherical Laplacian. The hypergeometric ODE is 2 z h''+(D+z)h'−p h=0. Substitute log J=(r/2)log S+log h(z) in the identity, using z=mu²(1-lambda). For 0<=lambda<1, after exact algebra this yields

```math
 S\Delta\log J=r(D-1)-\kappa+\frac{\lambda}{1-\lambda}(r z-z\kappa-\kappa^2)
 =r(D-2+K)+\frac{r\lambda}{1-\lambda}[zK-r(1-K)^2].
```

Both terms are nonnegative: the first is positive for D>=2 and K>0; the second is nonnegative by zK>=(D+r-2)(1-K)^2 and D>=2. This proves log-subharmonicity for all real r>0. At t=0 the formula extends smoothly by using the angular derivative expression without the division by (1-lambda) and h analytic at zero; the limit is nonnegative. The proof also works in the extra row coordinates ignored by J (derivatives there vanish). Note why D=1 is the hard case: the first term then becomes r(K-1), negative unless K=1, and the CS constant fails to give the same sign in the second term. That is not merely a numerical issue.

At S=0 the factor vanishes continuously like S^p, since h is positive and bounded on [0,mu²]. To obtain subharmonicity of its product with other factors, either view log J as subharmonic with its usual -infinity value on the affine codimension-(D+1) zero set, or directly apply the vanishing-flux extension of the product: J is O(rho^{2p}) and its gradient O(rho^{2p-1}) for distance rho to the set, so the small tube boundary error is O(rho^{D+2p-1}) and vanishes (D>=2). Products/averages are controlled by Gaussian polynomial domination. For u=0, D_A is constant and the integrated moment depends only on ||P_Hperp y||. Here f(z)=E||U+mu w||^r/moment directly, and log subharmonicity follows by averaging powers of the D-dimensional logarithmically subharmonic norm of an affine vector (D>=2). If d=0, all wider residual columns are independent of remaining targets, and the same noncentral chi moment depends on the full N-dimensional y and is log-subharmonic for N>=2. Thus no exceptional conditional active configuration invalidates the theorem.

## 4. Stronger interpretations and checks

The theorem independently rederives the already published all-positive-real, minimum-row unequal-width gap>=2 region (December 14) with a dimension-free analytical factorwise result. The stronger technical statement is that after integrating all cross-null columns, the *actual conditional saturated determinant factor* is itself log-subharmonic, even with a loaded independent direction. A simpler selection among two cross-null directions always finds one unloaded independent column, and the December 14 elimination proof gives the same final row comparison, also in the indicated multi-target rank setting; no new row threshold is claimed for it. Together with yesterday's scalar-smaller theorem (N>=2, ell=1, all p,q>0), today's half-power theorem for any ell<N, and the unit-power/zero-complementary-load results, the only remaining fully general two-target unequal-width region has adjacent widths k=ell+1>=3 and p<1/2, nonunit q with general competing loadings. In that adjacent case rank-deficient residual cross covariance is now covered too. Multi-target scalar-first: if each saturated targeted block has joint cross-covariance rank <=N-2, while all others have width<N, the first conditional comparison is now proved for arbitrary positive exponents. Further separations require checking their own ordered conditions (do not assume every arbitrary order or whole product). For multi-target nonsaturated case Wang's scalar-specific subharmonic argument was already sufficient. Nondegeneracy/integrability and continuity justify all averaging. No novel claim for ordinary Wishart product inequality.

Convolution transfer from block1 supplies an additional adjacent subset: when p<1/2 and q>=1/2, exchange powers and apply the half-power theorem to the wider block with power q. If the wider whitened regression squared norm A is no larger than the smaller B, then (p-q)(A-B)>=0 and the positive Laplace ratio transfers the known swapped-place monotonicity to the original (p,q). No inference for q<1/2 from this argument.

## 5. Literature and calibration

Wang arXiv:2611.40994v1, Q6.2/Q6.3, Lemma 5.3 and Lemma 5.4: the usual real logarithmic projection argument requires at least two residual dimensions per target. Here inactive cross-null column integration restores the *logarithmic* subharmonic property of the saturated block after averaging, because the Cauchy-Schwarz estimate contains D+r-2 with D>=2. The rank-one noncentral determinant moment itself is classical (one-rank matrix-argument hypergeometric reduces to ordinary confluent hypergeometric; derive by orientation above) and the logarithmic potential/spherical mean method is Wang's. The exact differential comparison is a new method-level contribution within this project, not a new gap>=2 row threshold. Genest–Ouimet–Richards arXiv:2409.14512v1 Thm 3.1 full-admissible-shape central two-minor product formula is different; Zhao 2612.13579v1 Cor 3.1 grouped/covariance comparisons likewise. See primary-source audit in `half_power_general.md`; further targeted searches required before priority claims. Proof is analytic with independent exact checks of the geometry, ODE algebra and angular identities, and numerical moments only as cross-checks. No human independent review yet.
