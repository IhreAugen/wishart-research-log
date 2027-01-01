# A uniform interval of very small positive wider powers at the minimum adjacent row count

**January 1, 2027, third block. Dot independent research.** This is a distinct open exponent region adjacent to p=0, rather than p=1/2. It is analytic, with existence of a positive but unquantified width. Human independent review pending.

## Statement

Fix N=k>ell>=1 and a compact positive interval [m,M] for the smaller determinant power q. There exists delta_0=delta_0(N,ell,m,M)>0 such that for all **0<p<=delta_0**, every q in [m,M], every SPD joint Gaussian row covariance of blocks (X,B,C) with ordered widths (1,k,ell), and arbitrary deterministic conditional regression loadings,

```math
 \Psi_{p,q}(x)=\mathbb E[\det(B^TB)^p\det(C^TC)^q\mid X^TX=x]
```

is nondecreasing already at the least admissible integer row count N=k. As in today's half-power and unit-smaller neighborhoods, the proof includes all PSD normalized residual covariances with identity marginal covariances. For larger rows the original projection comparison applies. The novel region is adjacent widths k=ell+1>=3, arbitrary smaller q on a compact positive interval and sufficiently small positive larger-block exponent p. No numerical delta_0 is asserted. In particular the small-p and half-power regions need not meet. Fixed scalar-first separation follows, and then the known two-block comparison.

## 1. Regularity through p=0 at positive finite radius

After regression and whitening, take t=sqrt(x), row direction e, identity marginal residual covariance, and normalize combined loading squared norm to one (zero load gives constant). Cross block R has operator norm at most 1. Let B0 be standard N-by-N Gaussian, W independent with row covariance I-R^TR possibly singular, C0=B0R+W, u,v the loadings. The saturated mean absorption of `half_boundary_singular_localization.md` gives

```math
 F_{p,q}(t)=\Psi_{p,q}(t^2)=E[D(B_0)^p D(C_0+t e (v-R^Tu)^T)^q
                 \exp(t e^T B_0 u-t^2\|u\|^2/2)].
```

On compact finite t ranges the derivative in t never differentiates the saturated determinant. Rotate the smaller load to one column and use its rank>=2 projected Gaussian norm derivative; all needed small negative moments are uniformly integrable for q>=m>0 using Hölder with exponent slightly greater than one. Differentiating once in p multiplies the weight by log D(B0), whose every finite absolute log moment exists by the Bartlett chi-square product. For 0<=p<=p0 these log moments times positive polynomial/exponential factors are controlled by Hölder. Thus Psi'(x) and its p derivative (one-sided at zero) are jointly continuous for x in compact subintervals of (0,infinity), including singular residual R, by the common square-root representation and uniform integrability. No inverse saturated determinant is differentiated at p=0.

If v!=0 then Psi_{0,q}'(x)>0 for x>0 by the usual single nonsaturated smaller determinant sphere argument. If v=0, Psi_{0,q} is constant; we need the response in p next.

## 2. Strict derivative of the zero-power response when the smaller block is unloaded

For v=0 and u nonzero define

```math
 T_q(x)=\left.\partial_p\Psi_{p,q}(x)\right|_{p=0}=E[D_C^q\log D_B(x)].
```

We show T_q'(x)>0 for every x>0 and every normalized PSD residual covariance. Use the Dec31 full-matrix positive-cofactor measure for unloaded complement (`../2026-12-31/matrix_complement_unloaded_cofactor_measure.md`), extended to PSD normalized residuals by continuity or actual Gaussian representation (marginal active columns and every finite Laplace-tilted active covariance remain positive definite). Split B into cross-active residual width d<=N−1 and independent inactive columns, u=(u_a,u_0), c=||u_0||. Let K_{N,p} be the central full wider moment. The cited proof writes Psi/K_{N,p} as expectation of count component Phi_{j,p}(x) tested against D_C^q, J~Poisson(lambda x), lambda=c²/2. Both count ordering and fixed-count radial ordering hold for every p>0 with v=0, also at PSD.

**If c>0:** Couple J_{x+h}=J_x+J'_h, independent Poisson(lambda h) increment. Restrict the nonnegative comparison to event J_x=0,J'_h=1. For h down to zero,

```math
 \Psi_{p,q}'(x)/K_{N,p}\ge\lambda e^{-\lambda x}(\Phi_{1,p}(x)-\Phi_{0,p}(x)).
```

By the exact cofactor increment formula of that work, Phi_1−Phi_0 = (p/nu) times expectation of the actual Gaussian active block with mean sqrt(x)e u_a, weighted by

```math
 D_a^p(1-\ell_a)D_C^q/[K_{d,p}(N-d)/N],\qquad \ell_a=e^T\Pi_{A_a}e,\quad\nu=N/2.
```

For d=0 use determinant one and ell_a=0 (the count increment is directly the scalar moment ratio). This expectation has finite strictly positive limit p↓0, since active marginal has full density, d<N ensures ell_a<1 a.s., and the smaller marginal Gram is positive a.s. Dominated convergence uses only positive polynomial moments and bounded leverage. K_{N,p}->1. Divide by p, take p↓0 and use mixed derivative continuity to obtain T_q'(x)>0. This is an actual positive-cofactor measure order, not just a sign of a Laplace transform.

**If c=0:** All inactive columns are unloaded and can be integrated out; log D_B equals log active Gram plus an additive conditional mean of the independent central log Gram, constant in x. Active width d<N, u_a!=0 and C unloaded. Rotate active loading into one column, fix survivors and all residuals. Its variable log determinant is a constant plus log ||P(g+||u_a|| y)||² with rank(P)>=2. In rank>2 its distributional Laplacian is positive off zero; in rank two the usual two-dimensional logarithmic potential gives positive mass on the affine codimension-two projection-zero set. For every positive sphere radius the event that this affine set intersects the ball interior has positive probability, since marginal projected g is a full Gaussian in range P independent of surviving marginal columns. The fixed weight D_C^q is positive almost surely even at singular cross covariance. On that event the weighted sphere-mean derivative is strictly positive by the distributional sphere-mean identity; on all residual arrays the forward differences are nonnegative. Fatou and derivative existence from §1 prove T_q'(x)>0. Log-integrability follows from bounded Gaussian density and polynomial tails, including Hölder against D_C^q.

Consequently at each compact positive radius interval [a,b] there is a uniform small-p open strip. On the closed set v=0 at p=0, T_q' has strictly positive minimum by compactness. Uniform continuity of partial_p Psi' gives a neighborhood of v=0,p=0 where it remains positive. There Psi_p'=Psi_0'+integral_0^p partial_s Psi_s' ds>0. On the complementary compact set ||v|| bounded away zero, Psi_0'>0 uniformly. Joint continuity gives strictness for sufficiently small p there too. This proves the compact middle-radius piece.

## 3. Uniform small radius even as p tends to zero

Use the exact independent-column increment of `half_boundary_global_neighborhood.md`, now 0<p<=p0:

```math
 \Delta_c(x)=E[D_A^p\{h_p(c^2x L(A))-1\}G_{\sqrt{x}}],\qquad h_p(z)={}_1F_1(-p;1/2;-z/2).
```

The actual Psi_c−Psi_0 equals a positive normalizing constant c_p times this expression (with Psi_0 denoting the base *unloaded independent column*, not exponent zero). The previous uniform estimates on G_t and the strictly positive lower bound for E[D_A^p L(A)G_t] continue to hold at p=0, since D_A^0=1 and no negative B power occurs. Further

```math
 h'_p(z)/p={}_1F_1(1-p;3/2;-z/2)
```

extends continuously to p=0 and equals one at z=0. Thus uniformly for p∈[0,p0] and small z>=0, h'_p(z)>=p/2 and |h_p(z)-1|<=C p z. The earlier increment derivative estimate strengthens to

```math
 \Delta_c'(x)\ge p c^2(a_0/2-C\sqrt{x})\ge0
```

for a common sufficiently small x cutoff, even when p and c both tend to zero. The unloaded independent-column base has two nonsaturated factors and is nondecreasing for all p>=0 by ordinary spherical log-subharmonicity. This is uniform small-radius nondecrease for the whole normalized compact class including the exponent-zero boundary.

## 4. Uniform large radius as p tends to zero: keep the signed derivative kernel

The previous compact strictly-positive-p large-radius proof used an absolute negative moment of exponent 2p−1 in the saturated block; this fails uniformly when p approaches zero. The new ingredient is to retain the odd signed derivative and cancel its singularity against a Hölder continuous Gaussian weight. We give details.

### 4.1 Scalar cancellation lemma

Fix 0<p<=p0<1/2. Suppose F(z) is a real weight with |F(z)|<=K_F(1+|z|)^M and |F(z+h)-F(z)|<=K_F|h|^alpha(1+|z|)^M for |h|<=1, alpha>0. Take omega(z)=phi(z)F(z) or z phi(z)F(z), phi standard normal density. The Gaussian tails give |omega(z)|<=C K_F exp(-c z²), and |omega(z+h)-omega(z)|<=C K_F |h|^alpha exp(-c z²) (reduce c>0 if necessary). Define

```math
 I_p(l)=\int\mathrm{sgn}(z+l)|z+l|^{2p-1}\omega(z)\,dz.
```

On |z+l|<=1 subtract omega(-l) using the odd kernel. The remaining local integral is bounded in magnitude by C K_F exp(-c' l²) integral_0^1 s^{alpha+2p-1}ds<=C K_F exp(-c' l²)/alpha, uniformly down to p=0. On the complement the kernel magnitude is <=1; when |l| is large, on |z|<=|l|/2 it is <=(|l|/2)^(2p0-1)→0, and on |z|>|l|/2 the Gaussian tail is small. Hence |I_p(l)|<=K_F H(l) for a bounded H(l)→0 as |l|→infinity, uniformly in 0<p<=p0. This is genuine signed cancellation, not an absolute inverse moment bound.

### 4.2 Saturated wider partial derivative against the normalized smaller factor

Let a=t||u||, b=t||v||. Rotate each block's loading into its first column. For wider surviving columns E, let n be a unit normal, w=n dot e, and z=n dot g for its first residual column g. Conditional E, decompose g=z n+g_H; z is independent standard scalar normal, independent of g_H. The conditional smaller residual is affine in g,E and an independent Gaussian W. As a function of z, the smaller factor F is a polynomial Gram determinant to power q, with coefficients polynomially bounded uniformly in R and remaining Gaussian residuals. The determinant is of degree at most two in z and in b separately, since the exterior product is affine for each rank-one update. If b diverges, divide the Gram polynomial by b² before raising to q; if b stays bounded, use unnormalized determinant. Both variants have polynomial coefficient bounds independent of such b (for b>=1 in the former, bounded b in the latter). Thus F satisfies §4.1 with a common alpha=min(1,m)>0, exponent M' and K_F having all fixed finite polynomial moments uniformly over residual/covariance parameters. This uses the ordinary local Hölder estimate of x^q on nonnegative x, with q in a compact positive interval. D_E^p has uniform positive moments as well.

For divergent a>=1 put s=1/a and U_a=D_B(a)^p/a^{2p}=D_E^p s^{2p}|z+a w|^{2p}. The correction from differentiating its normalized factor is

```math
 E[(a\partial_a U_a)F]=-2p E[D_E^p s^{2p} I_p(a w)],
```

with omega=z phi(z)F(z) in the inner conditional calculation. Since s^{2p}<=1 and w is a coordinate of a uniform random normal line to the standard E, w has no atom at zero and its law is independent of covariance/loading directions. Split |w|<=a^{-1/2} (probability tending to zero uniformly) vs. |a w|>=sqrt(a), use §4.1 and Hölder polynomial moment bounds to get

```math
 E[(a\partial_a U_a)F]=p\,o(1)\qquad(a\to\infty,\ 0<p<=p_0),
```

uniformly. At each fixed p>0 differentiation follows from the earlier projected negative moment argument, so the signed integral is indeed the derivative; only its *uniform bound* is replaced. For bounded a, the unnormalized partial derivative has conditional expression 2p a w D_E^p I_p(a w) with omega=phi F; it is O(p), uniform on bounded amplitudes, and zero when a=0.

### 4.3 Uniform logarithmic moments of the wider factor

Write U_a=exp(p L_a) with L_a=log D_E+2 log|w+sz| for divergent normalized a, and log D_E+2 log|z+a w| for bounded a. The first term has all log moments. The second has all log moments uniformly: in the bounded case z+a w has bounded Gaussian density conditional w; in the normalized case w+s z has density uniformly bounded near zero for s∈[0,1]. For the latter, w has a bounded density near zero (coordinate of a uniform sphere, N>=2); split convolution |w|<=1/2 where that density is bounded from |w|>1/2 which, near evaluation |w+sz|<=1/4, has kernel bounded uniformly by const exp(-1/(32s²))/s. At s bounded away from zero the Gaussian kernel is itself bounded; s=0 is the marginal w. Polynomial positive moments likewise bounded. Using |exp(p L)-1|<=p |L|(1+exp(pL)) and Hölder gives

```math
 \|U_a-1\|_{L^r}\le C_r p
```

for every fixed finite r≥1, uniformly in the stated amplitude regimes. All corresponding positive moments stay bounded. No joint nonsingular covariance was used.

### 4.4 Uniform positivity at large radius by subsequence

Suppose a sequence t->infinity in the normalized compact covariance/loading/q set with 0<p<=p0 has nonpositive derivative. Pass to a subsequence with p→p_* and each amplitude a,b either divergent or converging to a finite limit. At least one diverges. If p_*>0 the older compact-positive-p theorem rules it out. Thus p→0. Divide logarithmic-amplitude derivative t∂t by a^{2p} or b^{2q} when the corresponding amplitude diverges (these are positive normalization at the center of comparison). A divergent wider factor contributes 2p E[U_a F_C]+p o(1) by §4.2; a bounded wider factor contributes O(p). A divergent C contributes 2q E[U_a F_C]+o(1) by the previous smaller-divergent amplitude estimate for compact positive q, using uniform positive moments of U_a. By §4.3 U_a→1 in L^r; the smaller factor converges to its finite value or leading-minor power by common Gaussian coupling and uniform integrability, with strictly positive expectation. If b diverges its leading positive term dominates all others and contradicts nonpositivity.

If b is bounded, a diverges. The smaller derivative contribution splits

```math
 b E[U_a\,\partial_b D_C(b)^q]
 =b\partial_b E[D_C(b)^q]+b E[(U_a-1)\partial_b D_C(b)^q].
```

The smaller derivative has uniformly bounded L^s for some s>1 on bounded b by ordinary rank>=2 projected marginal moments. By §4.3 and Hölder the error is O(p b). If b tends to a positive limit, the unweighted first term tends to strictly positive value (single target monotonicity with strictly positive sphere derivative), dominating p-errors. If b→0, the unweighted term is nonnegative and the error o(p); the wider term divided by p tends to 2 E[D_C(0)^q]>0. Again the normalized derivative is eventually positive. This contradiction proves a common sufficiently large radius beyond which derivative is positive uniformly down to p=0 (p>0), including arbitrarily imbalanced loadings and PSD covariance. It is important not to claim that an absolute inverse moment estimate would suffice here: the signed cancellation is essential.

## 5. Combine and remaining gap

Sections 3 and 4 give common small/large radius bounds for 0<p<=p0. On the compact middle interval use §2 to choose a uniform small-p width delta_0. Combine and recover arbitrary loading norm by rescaling. This proves the theorem, not a numerical threshold. On every positive compact q interval, there are now uniform near-zero and near-half regions and the already-known p>=1/2 region; separately there is a unit-smaller open neighborhood for arbitrary positive compact wider-p intervals. The remaining compact intermediate exponent gap may be nonempty. Strictness may be lost at an unknown exponent boundary, so one cannot iterate openness to claim all p>0. The result is continuous conditional nondecrease and hence the fixed scalar-first separation, not all block permutations.

## Source attribution

The unloaded-complement actual matrix positive-cofactor increment is from the project December 31 (named above); the use at p↓0 and strict log sphere response is new here. Wang arXiv:2611.40994v1 Lemmas 5.2/5.4 and Q6.2/Q6.3 provide Anderson comparison and the target problem; Gaussian density shift, Bartlett log moments, Hölder and odd singular-kernel subtraction are classical tools. The proof's main new step is the uniform signed large-amplitude correction divided by p, which avoids the divergent absolute negative moment as p↓0. Zhao arXiv:2612.13579v1 concerns covariance-scale/grouped comparisons, not this fixed-order conditional region. No matching result identified in targeted current literature check; no absolute novelty claim. Human proof review remains necessary, especially for the uniform cancellation and log-moment integrability across singular covariance.

**Late same-day update:** the separate edge proof above is unchanged. The distinct marginal-score argument in [joint zero corner](joint_zero_corner.md) now establishes the common corner and bounded-exponent near-axis strips, which could not follow from the separate edge neighborhoods alone.
