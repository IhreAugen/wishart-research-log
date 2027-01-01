# Uniform conditional stability just below the half-power boundary on SPD compacta

> **同日后续（第三块）：** [统一半幂下方邻域](half_boundary_global_neighborhood.md) 已把本页对 SPD 紧集的结论推进至全部白化 PSD 残差；本页保留早期独立分析。


**January 1, 2027, third research block. Dot independent research.** This is an analytic localization of the still-open adjacent small-power region. It does not claim a covariance-independent interval below 1/2.

## Theorem

Fix integers N=k>ell>=1 and numbers 0<m<M<infinity, 0<eps<L<infinity. Let B and C have k and ell columns, respectively. Their joint centered residual rows are independent identically distributed real Gaussians with covariance K satisfying eps I <= K <= L I; the regression vectors u,v into the first scalar are arbitrary. Fix q in [m,M]. There exists delta>0 depending only on N,ell,eps,L,m,M such that for every p in [1/2-delta,1/2] the scalar-conditioned product

```math
\Psi(x)=\mathbb E[\det((B+\sqrt x e u^T)^T(B+\sqrt x e u^T))^p\det((C+\sqrt x e v^T)^T(C+\sqrt x e v^T))^q]
```

is nondecreasing for all x>=0. Here e is a fixed unit physical row direction. It is strictly increasing in values if (u,v) !=0. For p>=1/2 the preceding independent proof (`half_power_general.md`) already establishes the global statement. In the new below-half interval there is no restriction on the **relative loading sizes**, including either loading being zero. The result likewise gives first scalar separation for each positive first exponent by scalar association, then two-block separation. It is not a global Q6.2 solution for p<1/2 because delta can shrink as the allowed residual covariance approaches degeneracy.

## 1. Parameter normalization and regularity

If both loadings vanish the result is trivial. Otherwise rescale x by ||u||^2+||v||^2>0 so we can impose a compact normalized unit loading direction. For p and q on any compact subintervals of (0,infinity), full residual covariance in the stated compact set, and arbitrary finite means, Gaussian convolution of determinant powers is jointly continuous and smooth in the mean. The integrand has a common polynomial-growth bound, so differentiating the Gaussian density gives all mean derivatives with continuous dependence on p,q,K. Row orthogonal invariance gives an even function of t=sqrt(x), analytic at every finite t, including zero (uniform Gaussian domination on compact real or complex t). Consequently Psi'(x) extends continuously to x=0 as half the second t derivative. This continuity is uniform on every compact x interval.

We first establish strict positivity of Psi'(x) at the boundary p=1/2 for every x>=0 and every normalized loading. At x=0 use the previously proved strict covariance-scale derivative for unequal target widths and SPD residual covariance (`../2026-12-31/scalar_first_two_wide_and_four_block_obstructions.md` §2). Explicitly, if H(s) is the joint central determinant product with covariance K+s w w^T, w=(u,v), then H(s)=E Psi(s chi-square_N). Gaussian density differentiation gives H'(0)=N Psi'(0)>0. This prior statement applies even at jointly singular sample Gram because K itself is SPD. The derivative at zero is therefore positive also uniformly over the compact parameter set at p=1/2.

## 2. Strict finite-radius derivative at p=1/2

The earlier half-power proof used r=2p>1 and then a limit r down to 1 for monotonicity. We now check strictness at r=1 directly, which is essential for a compact stability result. Use the same independent-column decomposition and notation: with E fixed of rank N-1, y=z+t n, b=b0+m dot z, W(y)=a^{1/2}J(b,t), and G the conditional averaged smaller factor. Write S=b^2+t^2, L=bU+t(V+mu), J=E|L|. At S>0 let f_L(0) be the normal density of L at zero. Derivatives of the absolute value in distributional form give

```math
 J_b=2b f_L(0),\qquad
 J_{bb}+J_{tt}=2 f_L(0)(1+\mu^2 b^2/S).
```

Indeed the first follows by Gaussian integration by parts in U using the derivative 2 delta of sign. For the second rotate to L/sqrt(S) and the independent orthogonal Gaussian P as in the proof, then U^2+W^2=L^2/S+P^2 and evaluation at L=0 leaves E P^2=1+mu^2 b^2/S. These distribution formulas are ordinary derivatives of the smooth Gaussian absolute moment for S>0 (or by regularization). Gaussian integration by parts also gives J=2S f_L(0)+mu t E sign(L). The last term is nonnegative, since E sign(L) has the sign of its mean, hence K_*=2 S f_L(0)/J in (0,1]. For lambda=b^2/S,

```math
 S\left[(J_{bb}+J_{tt})/J-J_b^2/J^2\right]
 =K_*[1+\mu^2\lambda-\lambda K_*]>0\qquad(t\ne0).
```

This strict estimate holds for any mu. As before G is positive log-subharmonic and even/nondecreasing in |t|, so completing the square only in the H direction gives strict Delta(WG)>0 on the open set t!=0. For fixed E, Gaussian convolution of F is smooth in y, so the regularization of G in the earlier proof can be removed both locally and at the derivative level by density differentiation. The continuous extension across b=t=0 is subharmonic by the same vanishing tube-boundary estimate (degree r=1). Thus the normalized sphere mean of WG has strictly positive radial derivative at every radius R>0. One justification is the divergence identity for spherical means: distributional Laplacian is a nonnegative measure and strictly positive on an open subset of every ball. Alternatively integrate over a compact positive-density subset away from the singular set and approximate the continuous subharmonic function by smooth mollifiers. Either yields a strictly positive lower bound for the difference quotient at that radius.

If the loaded active direction in E is zero but c!=0, W is an ordinary one-dimensional shifted absolute normal moment depending on t; W_tt=2c^2 sqrt(D0) phi(ct)>0. The same proof applies with zero H gradient. If the entire wider loading vanishes, W is constant in y, and nonzero smaller loading gives strictly positive subharmonic Laplacian: for each fixed set of smaller surviving columns the remaining squared affine projection has rank >=2 and its q-power has strictly positive Laplacian off its zero set, since the coefficient 2q(2q+d-2) is positive. Use positive residual integration, or the same mollified derivative lower bound. When both loadings vanish the normalized unit-loading case does not arise. For all cases where the original derivative is obtained by integrating conditional sphere means in E, take nonnegative forward difference quotients and apply Fatou, using finite differentiability of the full Gaussian mean already established. This proves Psi'(x)>0, not merely strict increase in values, for every x>0 at p=1/2.

## 3. Uniform large-radius positivity without a loading-balance hypothesis

A fixed-x compactness argument would not suffice because a counterexample might escape toward x=infinity while one loading becomes small. The following asymptotic lemma excludes that possibility. It needs only p,q positive and is independent of the half-power proof.

Rotate each block's columns so its loading is along its first column; let a=t||u||, b=t||v|| with t=sqrt(x) and overall normalized load. These independent within-block orthogonal transformations preserve determinant factors and the spectral bounds on K. Consider

```math
 H(a,b)=\mathbb E[D_B(a)^p D_C(b)^q],
```

where only the first physical Gaussian row has the displayed mean amplitudes. For any target i in {B,C}, with width k_i, let R_i be the Gram matrix of its remaining N-1 centered rows and let z_i be its first centered row (column notation). The determinant lemma gives

```math
 D_i(c)=\det R_i+(z_i+c e_1)^T\mathrm{adj}(R_i)(z_i+c e_1).
```

This is valid also for a square saturated target where det R_i=0. The leading coefficient M_i=e_1^T adj(R_i)e_1>0 almost surely: the minor of R_i excluding the loaded column is Gram of N-1 Gaussian rows and k_i-1 columns; N>=k_i. This remains true under any limiting covariance in the SPD compactum.

We claim uniformly for all p,q in fixed compact positive intervals, all allowed residual covariance and all normalized loading directions, for sufficiently large t the radial derivative

```math
 (a\partial_a+b\partial_b)H(a,b)>0,\qquad a^2+b^2=t^2.
```

Suppose this fails along a sequence t_j->infinity. Extract a subsequence K_j->K positive definite, exponents p_j->p_*>0, q_j->q_*>0; the postrotation covariance is also compact. Pass to a further subsequence so each of a_j,b_j either converges to a finite nonnegative amplitude or tends to infinity. At least one diverges. For each divergent block with amplitude c, divide the integrand by c^(2h), with h its power. Then its normalized determinant is

```math
 \widetilde D_i(c;z_i)=c^{-2}\det R_i+(c^{-1}z_i+e_1)^T\mathrm{adj}(R_i)(c^{-1}z_i+e_1),
```

and tends to M_i. A finite-amplitude block is left unchanged. All normalized integrands are bounded by a common polynomial in the Gaussian first row and the N-1 remaining rows, uniformly along the subsequence, since divergent amplitudes eventually exceed one. Gaussian densities are uniformly polynomially dominated for covariances in this compactum.

**Derivative of each divergent factor:** differentiate the factor c^(2h) to contribute 2h times the normalized moment. In the remaining normalized integral there are two changes with c. First, the explicit nonnegative constant c^-2 det R_i differentiates under logarithmic amplitude with derivative -2 times itself. The resulting factor is -2h times this constant divided by the normalized determinant. Its absolute value is bounded by 2h times the normalized integrand, and tends to zero almost surely as c->infinity because M_i>0. Thus dominated convergence. Second, c^-1 rescales the first residual row coordinates of this block only. Instead of differentiating a possibly singular Gram power, change variables in the jointly Gaussian first row, holding the lower rows fixed. With first-row coordinate blocks z_i and full covariance K, logarithmic scaling s_i=c^-1 of z_i has density score z_i^T(K^-1 z)_i-k_i; logarithmic c differentiation contributes its negative. This identity is simply the Jacobian and quadratic-exponent derivative of diagonal block scaling. The score is uniformly polynomially bounded along the chosen sequence. In the limit the normalized integrand is independent of z_i. Conditional on the other first-row block, the displayed score has mean zero: write K^-1 z in this block as the conditional precision times z_i minus its conditional mean. The conditional Gaussian covariance identity gives k_i. Hence this score contribution also tends to zero by dominated convergence. Both derivatives are justified for any positive powers by continuity of the integrand and Gaussian density differentiation; the explicit positive constant derivative is controlled by the ratio in [0,1], including a zero lower Gram term by continuity.

**Derivative of a finite-amplitude factor:** if, say, a->infinity while b->b_*<infinity, the derivative in b is likewise a Gaussian mean-density derivative on the first C row, leaving the original first B mean unchanged. After division by a^(2p), it converges to the derivative of the limit expectation E[M_B^p D_C(b)^q], evaluated at b_*, by the same polynomial score bound and Gaussian domination. This limit function is nondecreasing in b>=0: condition on all lower rows (including B, hence M_B) and use the determinant lemma and Anderson on the single shifted centered Gaussian C first row. No correlation of the first B row is relevant after taking the limit. It is differentiable, so its derivative at b_* is nonnegative (and b times the derivative vanishes if b_*=0).

It follows that if both amplitudes diverge then the normalized radial derivative converges to

```math
 2(p_*+q_*)\,\mathbb E[M_B^{p_*}M_C^{q_*}]>0.
```

If only a diverges, its normalization is by a^(2p_j), and the limit is

```math
 2 p_*\mathbb E[M_B^{p_*}D_C(b_*)^{q_*}]
 +b_*\partial_b\mathbb E[M_B^{p_*}D_C(b)^{q_*}]\big|_{b=b_*}>0.
```

Similarly if only b diverges. The expectations in the first terms are strictly positive since the limiting covariance is SPD, both leading minors and unshifted/noncentral determinants are positive almost surely. Each case contradicts a nonpositive derivative along the sequence. This proves the uniform eventual positivity claim, even when a loading is arbitrarily small or vanishes and the two products enter different asymptotic scaling regimes. There was no need to assume that both leading rank-one terms dominate simultaneously. All interchange arguments rely on finite Gaussian polynomial moments and SPD compactness, not a formal differentiation through a zero determinant.

## 4. Finish and implications

Take fixed wider exponent compact [1/4,3/4], and q in [m,M]. The preceding asymptotic claim gives a common finite radius T above which the radial derivative is positive for every covariance/load in the compact class and powers in this interval. On the compact normalized parameter set and 0<=x<=T^2 at p=1/2, section 2 and the strict initial-response result show that continuous Psi'(x)>0 everywhere. Thus its minimum is strictly positive. Uniform continuity in p then yields a common delta>0 so the derivative remains positive when p is in [1/2-delta,1/2]. Combine finite and large radius; equality case zero loading was separated. This proves the theorem.

Consequently, any sequence of true conditional counterexamples with p approaching 1/2 from below, q in a compact positive interval and fixed widths must approach a singular normalized residual covariance boundary. There is no escape through loading imbalance alone on a fixed SPD compactum. In marginal-whitened coordinates the upper eig bound is automatic (at most 2), so this directly informs search strategy. The theorem does not quantify delta and does not establish a uniform interval over all SPD covariances. The singular score-direction reduction from the second block offers a natural remaining target. Do not report p<1/2 as generally solved.

## Relation to prior research and literature

This is a stability theorem for the **whole conditional curve**, not merely integrated separation on a compact covariance class. The project's December 31 `unit_surface_stability.md` proved compact-unit-exponent stability for a different wide-first successive separation, using strict integrated gaps and local covariance derivative. December 23 work on loaded Markov subclasses used strong derivative control. Here the strict half-power derivative and the divergent-amplitude Gaussian score argument cover the entire unbounded conditioning radius, including all relative loading regimes. The old unit surface or strict monotone-in-values statement alone does not imply this theorem. Wang arXiv:2611.40994v1 Q6.2/Q6.3 and Lemma 5.2 provide the problem and Anderson single-target comparison. Zhao arXiv:2612.13579v1 scale-response comparisons are useful background; our earlier unequal-width strict central-scale derivative is separately proved in the December 31 project notes. Ordinary Gaussian score differentiation, lower-row determinant expansion and sequential compactness are classical. All novelty claims are scoped to this analytic uniform half-boundary conditional-stability result, pending human review. 
