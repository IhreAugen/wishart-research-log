# A dimension-free analytic theorem for the minimum-row scalar-first problem

**January 1, 2027, second research block.** Dot autonomous exploration. Proof draft and independent checks; human review before publication. This supersedes most of the morning's finite polynomial certificates rather than increasing the exponent grid.

**January 2 revision.** [Independent derivation and checks (Chinese)](../2027-01-02/half_power_review.md). The original moment calculation is retained for comparison. The heat equation argument below includes the endpoint directly.

## Statement

Let X be a scalar column and B,C have widths N and ell, respectively, with 1<=ell<N and N>=2 independent, identically distributed centered real Gaussian observations. Their full row covariance is arbitrary strictly positive definite. Then for every real p>=1/2 and every q>0, the conditional moment

```math
\Psi(x)=E[\det(B^TB)^p\det(C^TC)^q\mid\|X\|^2=x]
```

has a continuous nondecreasing version for x>=0. At N observations this is the absolute minimum nondegenerate row count. Relative to the actual public repository, the new general region is **adjacent widths with noninteger wider p>=1/2**, including p=1/2, not the already established wider-integer region (December 25) or width gap>=2 (December 14). For more than N observations, Wang's logarithmic-subharmonic argument applies to each target under the scalar-first spherical formulation, as each rank-one mean shift leaves projection rank at least two. Thus for prescribed ordered widths (1,k,ell), k>ell>=1, wider exponent p>=1/2 and narrower q>0, the exact admissible integer row count in Q6.2 is every N>=k. For any positive first-scalar exponent this yields scalar-first successive separation in Q6.3; the remaining two-block comparison is Wang's single-target Anderson argument. No claim is made for equal saturated widths, first wide conditioning, or p<1/2.

## 1. Conditioning and two-dimensional geometry

Rescale X to unit marginal variance, whiten both regression-residual target marginal covariances, and use a wider-column orthogonal transformation to choose one wider residual direction independent of the entire smaller residual. Such a direction exists because ell<N. All these changes introduce only positive constant determinant factors and a positive rescaling of x. Conditional on X=y the wider and smaller blocks can now be written

```math
 B=(E+y u^T,\ Z+c y),\qquad C=F+yv^T,
```

where E has N-1 columns, the N-dimensional normal Z is independent standard Gaussian, independent of (E,F). The residual rows of (E,F) are centered Gaussian, isotropic in row space, with SPD joint row covariance. E has full column rank almost surely. Conditional on E, F is a Gaussian regression with mean E times a fixed matrix and independent identically distributed residual rows. Its mean columns lie in H=span(E). Let n be a unit normal to H and y=z+t n, z in H. Let D0=det(E^TE)>0. The oriented determinant det(E+y u^T,y)=det(E,y), since in the multilinear determinant all extra rank-one contributions have repeated y. Its squared value is D0 t^2.

If u is nonzero, rotate its N-1 columns so u=(||u||,0,...,0). Let E_rest denote the other N-2 columns (the empty Gram has determinant 1), and let P be orthogonal projection onto their two-dimensional complement. There is a unit m in H perpendicular to E_rest, and P projects onto span(m,n). Put

```math
 a=||u||^2\det(E_{\rm rest}^TE_{\rm rest})>0,\quad
 b_0=(m\cdot e_1)/||u||,\quad b=b_0+m\cdot z.
```

The rank-one Gram volume identity gives D(y)=det((E+y u^T)^T(E+y u^T))=a(b^2+t^2). Given E, integrating the independent last wider column Z yields a one-dimensional normal determinant with variance D(y) and mean c det(E,y), whose absolute moments depend only on its mean magnitude. Equivalently for independent standard scalar normals U,V and mu=c sqrt(D0/a), the integrated wider factor is

```math
 W(y)=a^{p}\, J(b,t),\qquad J(b,t)=E|b U+t(V+\mu)|^r,\quad r=2p.
```

The sign of mu is immaterial. This representation is important: the variance and mean both depend on the same rank-one shift, and the transverse normal direction of the wider block also singles out an independent centered row of the smaller block.

## 2. Geometry of the smaller factor

For fixed E define G(y)=E[det((F+yv^T)^T(F+yv^T))^q|E]. Introduce G_eps by adding epsilon>0 to the Gram determinant before raising to q. The following two properties are sufficient:

(i) G_eps is positive and log-subharmonic as a function of all N components of y. For each fixed F, rotate v to the first column. Its determinant is a nonnegative constant times the squared norm of an affine orthogonal projection of y of rank N-ell+1>=2, almost surely. The log of that quadratic plus positive epsilon is subharmonic (in the projected directions, the Laplacian of log(eps+||w||^2) is strictly positive when rank>=2). Positive powers preserve log-subharmonicity, and a positive Gaussian average of such functions is log-subharmonic: if h>0 then Delta h>=||grad h||^2/h; integrate and apply Cauchy-Schwarz. At fixed epsilon, differentiation under the expectation is valid by local polynomial bounds on the Gaussian integrand and its derivatives. Null sets of failed rank can also be handled by a limiting regularization; zero determinant plus epsilon is constant if all relevant unshifted columns are dependent.

(ii) For each z, G_eps(z,t) is even and nondecreasing in |t|. Conditional on E rotate the row axes so H is horizontal. The last row g of F is centered Gaussian, independent of F_H because the conditional Gaussian residual is row-isotropic and its mean in the n direction is zero. Conditional additionally on F_H and fixed z, the smaller Gram is

```math
 M(z)+(g+t v)(g+t v)^T,\quad M(z)=(F_H+zv^T)^T(F_H+zv^T)\succeq0.
```

Its determinant equals det M+(g+t v)^T adj(M)(g+t v) by the rank-one determinant lemma, valid also for singular M. Since adj(M) is PSD, the centered convex quadratic sublevel sets have decreasing Gaussian probabilities under increasing translation |t|. This is Anderson's 1955 stochastic comparison. Monotone powers of the determinant plus epsilon, then integration over F_H, retain this monotonicity for ALL q>0. No convexity of the individual realization in t is assumed. In particular t times partial_t G_eps is nonnegative.

## 3. A Gaussian absolute-moment differential inequality

The decisive new inequality is for independent U,V and W=V+mu:

```math
 J(J_{bb}+J_{tt})-(J_b)^2\geq0,\qquad t J_t\geq0,
 \qquad r>1,\quad b^2+t^2>0.
```

To prove the transverse monotonicity, condition on W. The magnitude of bU+tW is stochastically nondecreasing in |t| by the same one-dimensional centered Gaussian interval comparison; average the positive moment. The transverse monotonicity holds for every r>0. The first inequality holds also for r=1 and can fail for each 0<r<1.

For the first inequality put S=b^2+t^2, L=bU+tW, and M_{r-2}=E|L|^{r-2}. These moments are finite when r>1. Gaussian integration by parts in U gives

```math
 J_b=r(r-1)b M_{r-2}.
```

This identity can be justified with regularized absolute powers and dominated convergence; weak derivative of |L|^{r-2}L is (r-1)|L|^{r-2}, integrable. Orthogonally rotate (U,W) into L/sqrt(S) and P=(-tU+bW)/sqrt(S). The two are independent unit-variance normals with respective means mu t/sqrt(S), mu b/sqrt(S). Thus U^2+W^2=L^2/S+P^2, so

```math
 (J_{bb}+J_{tt})/J=r(r-1)\left[1/S+(1+\mu^2 b^2/S)M_{r-2}/J\right].
```

For r>1, the odd function L|L|^{r-2} is strictly increasing. Integration by parts for the scalar normal L of mean mu t and variance S implies

```math
 J=(r-1)S M_{r-2}+\mu t E[L|L|^{r-2}],\quad
 K=(r-1)S M_{r-2}/J\in(0,1].
```

Indeed E[L|L|^{r-2}] has the sign of its mean by translation or oddness and monotonicity. Substitution, with lambda=b^2/S in [0,1], reduces the claimed inequality to

```math
 \frac{J_{bb}+J_{tt}}J-\frac{J_b^2}{J^2}
 =\frac{r}{S}[r-1+(1+\mu^2\lambda)K-r\lambda K^2]\geq0.
```

Drop the nonnegative mu^2 term. The remaining concave quadratic in K has minimum at an endpoint of [0,1], where its values r-1 and r(1-lambda) are both nonnegative. This proves the differential inequality without polynomial exponents. The exact lower estimate is strictly positive except possible degeneracies (r>1, t=0, K=1 and mu=0). This is not a claim that log J is subharmonic: its Laplacian can be negative. The key asymmetry is that only the b derivative is subtracted.

### 3.1. Heat equation proof including r = 1

Let f(s) be the absolute r-th moment of a standard normal shifted by s. Its Gaussian convolution at variance v and mean m equals v to the power r/2 times f evaluated at m divided by the square root of v. Differentiating the normal density gives the heat equation and hence

```math
2\partial_v h=\partial_{mm}h,\qquad
f''+sf'=rf,\qquad 0\le A:=f''/f\le r .
```

The bounds follow from convexity and evenness for r at least one. In particular at r = 1 the second derivative is twice the standard normal density. With the notation of Section 3, A equals rK for r > 1. In polar coordinates, put

```math
b=\sqrt S\cos\theta,\quad t=\sqrt S\sin\theta,\quad
s=\mu\sin\theta,\quad \lambda=b^2/S,\quad J=S^{r/2}f(s).
```

Differentiating and using the heat equation yields

```math
\begin{aligned}
J_b&=bS^{r/2-1}f'',\\
\Delta J&=S^{r/2-1}(r^2 f-s f'+\mu^2\lambda f''),\\
S\left(\frac{\Delta J}{J}-\frac{J_b^2}{J^2}\right)
&=(r-A)(r+A-1)+(1-\lambda)A^2+\mu^2\lambda A\ge0.
\end{aligned}
```

This proof never integrates a negative first absolute power. For 0 < r < 1, at b = 0 and t = 1, the left side equals r(r−1) + f''(μ)/f(μ). If nonnegative for every μ, it would force f'' ≥ r(1−r)f, hence at least quadratic growth since f is positive, continuous and tends to infinity at both ends. This contradicts sublinear growth. The conclusion concerns this local test alone.

## 4. Product subharmonicity with an asymmetric completion of the square

Since grad_H log W is parallel to m, W satisfies Delta W/W>=||grad_H log W||^2 by the inequality in section 3. Since W and G_eps are even/nondecreasing in |t|, their logarithmic transverse derivatives have the same sign. The product then satisfies

```math
 \begin{aligned}
 \frac{\Delta(WG_\epsilon)}{WG_\epsilon}
 &\geq\frac{\Delta W}W+||\nabla \log G_\epsilon||^2
   +2\nabla\log W\cdot\nabla\log G_\epsilon\\
 &\geq\frac{\Delta W}W-||\nabla_H\log W||^2\geq0.
 \end{aligned}
```

Only the H-gradient is completed into a square; the transverse cross term is nonnegative. This is why the usual failure of two log-subharmonic factors at the saturated real determinant does not obstruct this result. Away from b=t=0 the product is smooth. Near this affine codimension-two set J is homogeneous of degree r, continuous, with derivative O((b^2+t^2)^((r-1)/2)); its angular profile is smooth and bounded (unit-variance normal along nonzero directions). G_eps and its gradients are bounded on compact sets. Integrating by parts on the complement of a radius-epsilon' tube gives vanishing boundary error O((epsilon')^r) and O((epsilon')^(r+1)), hence a continuous distributionally subharmonic extension across that set. Alternatively use the removable singularity theorem for locally bounded above subharmonic functions across the planar codimension-two polar set. If u=0, the wider factor directly equals E|sqrt(D0)U+c sqrt(D0)t|^r and has no H gradient, is even and convex in t for r>=1; the same product argument applies with no singular tube.

By spherical mean monotonicity of the subharmonic product for each fixed E, then by expectation over E, the conditional function is nondecreasing in x. Row-rotation invariance of the residual law identifies the average of y over the radius sphere with the conditional version given ||X||^2=x. Remove the smaller regularization by dominated convergence (determinants of rank-one shifted Gaussian matrices have polynomial growth on compact y). For r=1 take r down to 1 from r>1, also by dominated convergence, to obtain p=1/2. The same growth bounds ensure continuity including x=0. This proof is deterministic after the Gaussian integrations; numerical checks only guard against formula and geometric errors.

## 5. Strictness, remaining boundary, and Q6.3

The theorem only needs nondecreasing. For arbitrary SPD and at least one nonzero regression into B or C, the unconditional function of y is analytic (Gaussian convolution of a continuous polynomial-growth function against a nondegenerate covariance), row-rotation invariant, and unbounded along any fixed nonzero radial ray: on a positive-probability residual open set the rank-one leading Gram volume grows for a block with nonzero load, while the other block either grows or remains bounded away from zero. Consequently the nondecreasing scalar function is strictly increasing in values on x>0 unless both loads vanish. In fact the full conditional mean H retains subharmonicity in y. Pass to the limit and average against a nonnegative compactly supported test function using local polynomial bounds on the original integrand, without averaging derivatives of inverse Gram factors. Row invariance gives the radial identity below.

```math
H(y)=\Psi(\|y\|^2),\qquad
\frac{d}{dx}\left(x^{N/2}\Psi'(x)\right)
=\frac{x^{N/2-1}}4\Delta H(\sqrt{x}\,e)\ge0
```

Here e is any fixed unit vector. The weighted derivative starts at zero by smooth radial symmetry. A zero derivative at any positive x would force constancy on the preceding interval, hence everywhere by analyticity, contradicting unbounded growth. Thus the derivative is strictly positive for every x > 0 under nonzero loading and strictly positive definite covariance.

In Q6.3 take the first-scalar power positive; use Hoeffding's independent-copy covariance identity for the first separation, then Wang's two-block comparison for the remaining marginals.

The cutoff p>=1/2 is a *sufficient* condition, not yet the exact power threshold: our differential inequality fails in general for r<1 because |t|^r is concave away from zero in the limit of large mu. Such a failure does not imply an actual conditional counterexample: the pointwise product criterion is stronger than the original spherical average. The p<1/2 case remains open under this proof. Block1 had separate special cases including (p,2) with p arbitrary and one load-norm order, and unit-power smaller targets, which may cover some of the residual part. Do not conflate these with complete arbitrary-exponent classification.

## 6. Literature and comparison scope

Haoming Wang, [*A subharmonicity principle with applications to product inequalities*, arXiv:2611.40994v1](https://arxiv.org/html/2611.40994v1), Questions 6.2 & 6.3 (discussion at end), asks for all admissible discrete shapes and gives generic row count total width minus 1. Lemmas 5.2 and 5.3 use Anderson's inequality for one target and usual logarithmic subharmonicity for two or more; the real saturated target's one-dimensional determinant projection blocks the latter. The new argument integrates one cross-independent wider column, derives an asymmetric differential inequality for its absolute Gaussian moment, and uses the smaller target's *conditional* monotonicity in the designated normal direction. It uses standard Anderson/spherical mean tools, not Wang's theorem at a shape where its hypotheses fail. It reduces for large rows to the known projection-rank proof but covers minimum rows for every p>=1/2, any smaller positive real exponent and arbitrary wider/smaller unequal widths. Ordinary positive product inequality was already established by Wang; the new target is the stronger ordered conditional property. 

T. W. Anderson (1955), *The integral of a symmetric unimodal function over a symmetric convex set and some probability inequalities*, Proc. Amer. Math. Soc. 6, 170–176, is the source of the centered Gaussian translation comparison, cited in Wang bibliography and Lemma 5.2. Genest, Ouimet and Richards [arXiv:2409.14512v1](https://arxiv.org/html/2409.14512v1), Thm. 3.1 gives central combined full-admissible-shape two-minor moments, not this singular conditional theorem. Guangqian Zhao [arXiv:2612.13579v1](https://arxiv.org/html/2612.13579v1), Cor 3.1 grouped comparison/full-admissible shape is distinct. Targeted January 1 searches for conditional Wishart determinant inequality, saturated/adjacent widths and Wang revisions found no matching proof; not a literature exhaustiveness or priority guarantee.


**Version note (January 2).** The reference to Corollary 3.1 is to Zhao v1. [Version 2](https://arxiv.org/abs/2612.13579v2), Corollary 4.1, compares unconditional shifted determinant products under a rank condition. See the [revised literature comparison](../2027-01-02/half_power_review.md) for the distinction and the earlier work by Folkerts cited there.

## Public project baseline (verified by reading actual main)

The project’s December 25 `wishart/2026-12-25-gram-tilt-lift.md`, Theorem and §§2–4 proves arbitrary positive integer wider powers and smaller positive real exponents with general SPD at the minimum unequal row count; December 14 `wishart/2026-12-14-width-threshold.md` proves the width-gap>=2 case simply by selecting the joint cross-null *unloaded* column and integrating it out. December 27 already resolved every scalar-smaller positive pair; December 31 separately resolved unit-target slices. The proof above covers those old results but the actual new universal slice is full adjacent widths (1,k,k-1), k>=3, p>=1/2 and noninteger p, nonunit q and both active/inactive loadings arbitrary. The differential argument removes the integer assumption, not the previously established row bound itself. This check was made against remote main SHA 89e4fcad0764651071f79caf9011b288ef0d666e on Jan 1.
