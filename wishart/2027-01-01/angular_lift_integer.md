# An angular-dimension lift for the adjacent saturated conditional problem

2027-01-01, second research block. **Independent alternative proof of the December 25 publicly recorded integer-wide theorem, not a new exponent or row region.** Candidate analytic approach: remove the degree-dependent SDP/Poisson polynomial checks. Work in arbitrary N>=2, with a scalar conditioning column and target widths N and ell<=N-1. Whiten and use canonical directions so the wider residual contains at least one independent unused column. Keep one such column, designate it B_last, and call the remaining N-1 columns E. Conditional on E, the other target residual F has a rowwise Gaussian law whose mean lies in the column span H of E. The unused B_last residual Z is independent of (E,F). Write B=(E+y u^T,Z+c y), C=F+y v^T at a fixed conditioning vector y. The complete conditional in x is the spherical average over ||y||^2=x, with expectation over the centered residuals.

Let D(y)=||wedge(E+y u^T)||^2, n a unit normal to H, D0=det(E^TE)>0. By multilinearity, det(E+y u^T,y)=det(E,y), independent of u, so after integrating Z,

```math
 E_Z |\det(B)|^{2p}=\sum_{j=0}^{p} \binom{2p}{2j}(2p-2j-1)!! c^{2j}D_0^j(n\cdot y)^{2j} D(y)^{p-j}
```

for positive integer p. Use (-1)!!=1. For F|E put G_E(y)=E[det(C^TC)^q|E]. Then G_E is log-subharmonic in y, since a rotation of target columns puts the rank-one shift of C into only one column; for each fixed F its determinant is a constant times the squared norm of an affine projection of rank N-ell+1>=2. A sum/integral of positive log-subharmonic functions is log-subharmonic (Hölder/generalized arithmetic-geometric mean, or Laplacian after regularization). Likewise D(y) is log-subharmonic as the projection rank for N-1 columns is two. In coordinates y=z+t n, z in H, D(y)=D_H(z)+a t^2 with a>=0: each rank-one wedge correction in H contributes along the initial exterior normal, and so the t-dependent component orthogonal to it. Reflection across H preserves the conditional law of F because its mean columns lie in H; therefore G_E(z+t n)=G_E(z-t n). For q>=1/2, the function of t with z fixed in each realization of F is convex, being a positive multiple of a norm to power 2q of an affine vector. Hence its average G_E is even and convex in t, and nondecreasing at t>=0. These properties jointly imply f_j=D^{p-j}G_E is nonnegative log-subharmonic and even/nondecreasing in |t|.

For clarity, regularize each determinant projection norm squared by epsilon relative to the fixed wedge norm after rotating its shift direction to one column. Regularization preserves log-subharmonicity, convexity in t (for q>=1/2), and the relevant reflection symmetry; alternatively add a global epsilon to D and each full C Gram determinant since the latter is a quadratic polynomial of the rank-one y. Smoothness and differentiation under the conditional Gaussian integrals hold for fixed epsilon>0 by polynomial bounds, including on compact y. Remove epsilon by dominated convergence after the sphere and Gaussian integrations. Exact formulas are stated for all full-rank E, a probability-one event.

For each j>=0 lift the singled-out coordinate t into R^{2j+1}, defining F_j(z,w)=f_j(z,||w||) on R^{N+2j}. The familiar radial Laplacian identity reads

```math
 \Delta_{z,w}F_j=\Delta_{z,t} f_j+\frac{2j}{t}\partial_t f_j\geq0,\quad t=||w||>0.
```

At t=0 continuity/smooth even extension gives the same inequality (or its distributional version). Thus F_j is ordinary subharmonic in the lifted dimension. Its normalized sphere mean is nondecreasing in the sphere radius by the mean-value theorem. The standard spherical-coordinate law shows that this lifted mean equals the normalized weighted sphere mean of f_j in the original R^N with weight |n dot y|^{2j}/x^j. Indeed squared coordinate t^2/x on original sphere is Beta(1/2,(N-1)/2); tilting by its j-th power changes it to Beta(j+1/2,(N-1)/2), exactly the radial block of the lifted sphere. The other angular coordinate z/||z|| remains uniform, and even f_j removes the sign of t. The mean of |n dot y|^{2j} on radius sqrt(x) is x^j (1/2)_j/(N/2)_j. Therefore

```math
 \mathrm{Avg}_{||y||=\sqrt{x}}(n\cdot y)^{2j}f_j(y)
 =x^j\frac{(1/2)_j}{(N/2)_j}\mathrm{Avg}_{||(z,w)||=\sqrt{x}}F_j(z,w).
```

Both factors on the right nonnegative nondecreasing. Sum over j with positive coefficients and average over E. This gives an analytic conditional monotonicity proof at ALL widths (1,N,ell), ell<=N-1, arbitrary SPD, N observations, wider positive integer p, smaller q>=1/2. This does not use central scale polynomial or finite certificate. For x>0 with independent-coordinate load c !=0, j=p term is strictly increasing in x (its lifted sphere mean is positive); in cases with c=0 but other nonzero loadings use analytic/nonconstant argument already established in block1. Arbitrary strictly positive real exponent on the first scalar separates by scalar covariance association; the remaining two-block follows Wang. Since the last residual may be any unit vector orthogonal to cross-covariance, one can choose its sign/rotation and keep the rest as E; it need not be aligned with the projection of the full loading.

## Scope and falsification plan

q>=1/2 is used only for one-dimensional convexity of each C determinant norm power. For q<1/2 that proof stops, but there may still be surviving conditional smoothing. p integer is used only in positive Gaussian expansion. Test weighted sphere identity directly with exact moments; independently compare expansion to raw conditional Wick at multiple widths/exponents and check representative geometry; try general real p by alternate positive integral representation, and independently test failure of the convexity step for q<1/2 before pursuing it. Do not assert all real exponents or double-saturated target widths.

## Improvement: remove the q>=1/2 restriction entirely

The convexity proof used above is unnecessarily restrictive. Conditional on E, rotate row axes so the last coordinate is n. The conditional Gaussian law F|E is independent across row axes with common positive definite residual covariance, and has zero mean in the n row. Condition additionally on F_H (the first N-1 rows), not on the entire other columns. For each fixed z in H,

```math
 C^TC=M(z)+(g+t v)(g+t v)^T,\qquad M(z)=(F_H+zv^T)^T(F_H+zv^T)\succeq0,
```

where the normal row g has a centered Gaussian distribution independent of F_H. The rank-one determinant lemma valid also at singular M yields

```math
 D_C(t)=\det M+(g+t v)^T\mathrm{adj}(M)(g+t v).
```

The adjugate is PSD (including ell=1, when adj(M)=1). Sublevel sets in g+t v are centered convex ellipsoids/cylinders/empty or whole space. Anderson's Gaussian centered convex-set translation theorem makes their probabilities nonincreasing with |t|. Consequently E_g[(D_C(t)+epsilon)^q] is nondecreasing in |t| **for every q>0**; conditionally integrating over F_H retains it. This also covers singular M, or first assume M>0 almost surely for fixed z and then take limits. No convexity of individual sample paths is required. The weighted angular lift above is therefore valid for *all positive integer p and all positive real q*, arbitrary N>=2 and any ell<=N-1, with arbitrary SPD covariance. Unlike a bounded-width certificate, the proof is dimension-free and does not depend on size of p nor q.

This alternate proof recovers the December 25 public theorem at all unequal widths and is directly relevant to the computational small-q cases left unfinished in block1: for p=2 at any adjacent width, and any q>0, the earlier Poisson certificate bottleneck is superseded by this analytic lift. It also covers all integer wider p, not just the solved square. The polynomial calculations of block1 remain independent cross-checks and retain the failed-proxy examples, not the main proof.


## Public baseline correction after inspecting actual main

The repository as of Jan 1 (main 89e4fcad0764...) already contains `wishart/2026-12-25-gram-tilt-lift.md`, §§2–4, proving all positive integer wider powers and all positive smaller real powers at minimum rows. It tilts the Gram of remaining rows and extends only the mean-space dimension, using single-target Gram Loewner monotonicity. Our direct spherical angular lift and independent-normal-row Anderson proof are alternate derivations of that same result. The present integer proof and block1 squared-wider polynomial certificate are independent mathematical verification/method contributions, not newly solved exponent regions. The new all-SPD adjacent contribution of block2 is specifically the noninteger range p>=1/2 (other than previously solved special cases), via the asymmetric absolute-Gaussian differential inequality.
