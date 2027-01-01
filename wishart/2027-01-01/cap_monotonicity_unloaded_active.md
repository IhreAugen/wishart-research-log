# Weighted cap monotonicity: adjacent widths with all wider loading in the cross-null space

January 1, 2027, second block. This is a separate partial result in the remaining p<1/2 regime, valid for all positive exponents with both target regressions nonzero when the saturated block's first regression vector is orthogonal to its residual cross-covariance range. It uses spherical cap flux, rather than demanding pointwise subharmonicity of the saturated determinant factor.

## Lemma (nonnegative cap weights)

Let G(z,t)>=0 be smooth subharmonic on R^{N-1} x R, even and nondecreasing in |t| at fixed z. Let H(t)>=0 be even, continuous and nondecreasing for t>=0. Then the normalized spherical mean

```math
 R\longmapsto\mathrm{Avg}_{\theta\in S^{N-1}} H(R\theta_N)G(R\theta)
```

is nondecreasing. No subharmonicity of H is required.

For every a>=0 define C_a(R)=normalized sphere integral of 1_{|R theta_N|>=a} G(R theta). For R>a and a>0, the angular cap set expands with R. For its radial derivative, the divergence theorem on the two solid spherical caps B_R intersect {|t|>=a} gives

```math
 \int_{\partial B_R\cap\{|t|\ge a\}} \partial_r G\,d\sigma
 =\int_{B_R\cap\{|t|\ge a\}}\Delta G\,dy
   +\int_{B_R\cap\{t=a\}}G_t\,dz
   -\int_{B_R\cap\{t=-a\}}G_t\,dz\ \ge0.
```

On both plane faces the outward normal points toward the removed slab: at t=a the normal is minus e_t; at t=-a it is plus e_t. This gives the displayed signs, since G_t>=0 for t>=0 and <=0 for t<=0. Hence the radial contribution C_a'(R) is nonnegative (divide by R^{N-1}|S^{N-1}|), and the moving angular boundary contribution is also nonnegative because G>=0 and the angular domains are nested. More rigorously, parameterize a normalized sphere by θ_N=s, whose density is positive on (-1,1), and differentiate the integration bounds ±a/R; the endpoint integrals have the asserted signs. For R<=a the cap has zero surface measure except the degenerate point at R=a (N>=2). At a=0 this is ordinary subharmonic spherical mean monotonicity. The layer-cake/stieltjes representation H(t)=H(0)+∫_{0}^{∞} 1_{|t|>=a} dH(a) with a positive measure then proves the displayed statement. The same holds by monotone/locally dominated smooth approximations for continuous subharmonic G whose regularizations preserve the t monotonicity. No need to assume H differentiable.

## Application to arbitrary positive powers with u=0

After canonical rotation and residual whitening as in `half_power_general.md`, suppose the wide block B has width N, smaller C width ell<N, and the wider loading lies entirely in the null space of the residual cross-covariance with C. Rotate its inactive columns to choose one column aligned with that loading. Then B=(E,Z+c y) with E the other N-1 fixed Gaussian residual columns, Z independent of (E,F). Both c and the smaller loading v may be arbitrary, including nonzero. Given E, the integrated wider determinant power equals

```math
 D_0^p\, E|U+c t|^{2p},\quad D_0=\det(E^TE),\quad t=n(E)\cdot y,
```

with U standard scalar normal and n the unit normal to E. For every p>0 this H(t) is even and nondecreasing in |t| by Anderson's centered interval comparison. In particular it may fail convexity or ordinary/logarithmic subharmonicity for p<1/2. The smaller determinant moment G_eps(y) after conditioning E and regularization is log-subharmonic and even/nondecreasing in |t| by the actual Gaussian normal-row argument in section 2 of `half_power_general.md`, for any q>0. Apply the cap lemma conditionally for each fixed E, average and remove regularization. Thus Q6.2 minimum N=k for all p,q>0 in this entire covariance/loading subclass, including full residual cross rank N-1 when ell=N-1. This is complementary to the Dec 31 zero-complementary-loading theorem, which permits arbitrary wider loading but assumes the smaller target loading is zero; it is also distinct from simply rank-compressing the wide block when its independent-coordinate loading is zero. Here the independent coordinate can carry *all* wider loading and the smaller block can load arbitrarily.

## Calibration

The cap lemma is sufficient for weights that depend on |t| alone. It cannot simply be applied to J(b,t) of the general u!=0 problem, because the cap weight then depends on the horizontal coordinate b and the moving boundary is a translated cone rather than nested fixed-threshold cap. The mean-direction coupling is the open part. The failure of pointwise subharmonicity for p<1/2, documented in `verify_half_power_general.py`, motivated replacing it by a flux criterion that controls the actual sphere mean. The new cap proof is analytic; exact/numerical cap integration checks are diagnostic only. The standard underlying tools are spherical means and divergence theorem, and Anderson 1955 (also Wang arXiv:2611.40994v1 Lemma 5.2). Compare Wang Q6.2 & 6.3: arbitrary SPD covariance includes both competing active and inactive loads; this theorem only the specified loading alignment, not full arbitrary SPD.


Actual public baseline: Dec26 `wishart/2026-12-26-markov-angular-loading.md`, §3 proved the two-row orthogonal-loading subclass by angle reweighting. December27 subsequently solves every scalar-smaller exponent/loading, including it. The cap-flux proof extends orthogonal loading to general adjacent widths k>=3; separate zero complementary mean case was covered December31. Credit prior special cases explicitly.
