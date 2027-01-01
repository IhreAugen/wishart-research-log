# The joint small-positive-exponent corner: Gaussian marginal score cancellation at large amplitude

**January 1, 2027, third block, late analytic advance. Dot independent research, pending independent human review.** This resolves the potential missing joint origin in the preceding two one-edge neighborhoods. The proof is distinct from simply taking an intersection of two intervals whose constants can deteriorate as the other exponent approaches zero.

## Theorem (uniform joint corner)

Fix integers N=k>ell>=1. There exists a number epsilon=epsilon(N,ell)>0 such that for every 0<p,q<=epsilon, every strictly SPD joint row covariance and arbitrary regression loadings of ordered blocks (1,k,ell), the scalar-conditioned product of determinant powers is nondecreasing already at N=k. The statement includes PSD joint residuals with fixed identity marginals after separate whitening. As usual higher rows follow from the ordinary projection proof. This is an existence theorem with no numerical epsilon. It adds a true two-dimensional region beside the origin, including arbitrarily unbalanced ratios p/q. For adjacent k>=3 it is a real extension; scalar-smaller and gap>=2 were already known. Together with the two separate small-power neighborhoods, for any fixed M>0 there exists delta(M)>0 such that all positive p,q<=M with min(p,q)<=delta(M) are covered at unequal minimum width (take a smaller corner box, and apply the two one-edge theorems for the other exponent in a compact interval bounded below by its box size). This does not resolve the remaining intermediate exponent region or give a concrete global exponent cutoff.

The key new lemma also gives a shorter alternate proof of the uniform divergent saturated-amplitude correction in `zero_wider_power_neighborhood.md`: no differentiation of the saturated determinant, no absolute negative moment tending to order -1, and in this variant no signed one-dimensional singular-kernel estimate. Instead cancel an entire *Gaussian marginal scaling score* against its leading lower-row Gram factor. This works even when the other exponent also tends to zero and when residual covariance is singular.

## 1. A uniform smaller projected determinant moment estimate

We use the notation and proof of `zero_smaller_power_neighborhood.md` §3. If a standard marginal N-by-ell matrix C receives mean e m^T in one row and ell<N, rotate its mean to a column, with amplitude d=||m||. For d large,

```math
 D(C+em^T)/d^2=D_{\rm rest}\|w+d^{-1}z\|^2,
```

where projection rank r=N-ell+1>=2, w=P e and z=P g for independent marginal loaded column g. The norm's distribution is that of the first r coordinates of a random uniform N-sphere vector plus d^{-1} standard r-normal. Its density near zero is uniformly bounded (the case r=N gives a sphere away from zero plus a small isotropic normal). The proof is the bounded marginal projection density near zero and Gaussian convolution split into inside and outside a fixed ball. The norm is independent of D_rest by the marginal Gaussian Gram/frame independence and projected Gaussian isotropy; D_rest has Bartlett minimal degree N-ell+2>=3. Thus the normalized determinant has uniformly bounded inverse moments of orders strictly below min(r/2,(N-ell+2)/2), in particular orders slightly greater than 1/2, and all log-absolute, positive polynomial moments. For bounded mean, the same inverse/log bounds follow conditioning the surviving columns and the bounded-density shifted projected Gaussian. These bounds are marginal, so Hölder permits their use with other correlated random polynomial factors without a joint density. They also give O(q) in any fixed L^s of the difference of normalized determinant power from 1 as q↓0 (use |e^{qL}-1|<=q |L|(1+e^{qL})).

For the smaller first physical row z_C, its Gram determinant D is

```math
 D=\det G_-+z_C^T\mathrm{adj}(G_-)z_C,
```

where G_- is the Gram of N-1 unshifted rows and is SPD a.s. since ell<=N-1. Given a vector h in column space, differentiation in that first row gives the bound

```math
 |\partial_h (D/b_{\rm ref}^2)^q|
 <=\frac{2q}{b_{\rm ref}}\|\mathrm{adj}(G_-)^{1/2}h\|
               (D/b_{\rm ref}^2)^{q-1/2}.
```

Here b_ref=1 for bounded smaller mean amplitude, or b_ref=b for a larger amplitude comparable to b>=1. Indeed |partial_h D|<=2||adj^(1/2)h|| sqrt(D). The inverse-moment estimate above ensures that the right side has bounded L^s norm after division by q/b_ref for some s>1 if h has uniform polynomial moments, via Hölder with an exponent strictly below the negative-moment threshold. Normalized determinant powers and their log moments stay bounded for positive powers on a bounded interval including zero. In particular all these estimates survive PSD interblock covariance; they only involve nonsingular whitened marginals and polynomial factors. The prior proof of O(q) smaller logarithmic-amplitude correction, with o(q) when b diverges, remains valid uniformly down to q=0.

## 2. Divergent saturated wider amplitude: the marginal scaling score identity

Regress first on the scalar, whiten and normalize total load squared norm to one. Canonically rotate the two column loadings into fixed unit vectors h_B,h_C. At radius t=sqrt(x) write a=t||u||, b=t||v||. Consider a divergent a>=1. Because B is square, dividing its *first physical row* by a divides its Gram determinant by a². Its normalized determinant power can therefore be written

```math
 U_a=D( [h_B+a^{-1}g;\ B_-] )^p,
```

where D denotes squared determinant, g is the centered standard N-dimensional first B row, and B_- the N−1 lower physical rows. (Row convention for h_B,g.) The leading lower-row minor Gram power is P_B=M_B^p=D([h_B;B_-])^p, independent of g. Under the whitened joint residual law, the first smaller row is gR+W_1+b h_C; W_1 independent of g even if its covariance I−R^TR is singular. The lower rows of both blocks are independent of these first-row variables. Let F_C denote the smaller determinant power, with normalization b^{-2q} when b diverges, unnormalized when b bounded.

At a fixed b consider the partial derivative in log(a) of E[U_a F_C]. Change variable h=g/a in the **full-density standard wider first row**, whose density becomes a^N phi_N(a h), and rewrite the smaller first row as a h R+W_1+b h_C. The normalized B power is then independent of a inside the integral. Differentiating the Gaussian density and the smaller first-row shift gives the exact identity

```math
 E[(a\partial_a U_a)F_C]
  =E[U_a\{(N-\|g\|^2)F_C+\partial_{gR}F_C\}].
```

The derivative term is the first-row directional derivative in C with direction gR. Differentiation is legitimate for each a>0,p>0 by the density-change expression, the nonsaturated derivative estimate in §1 and Gaussian domination on a compact amplitude interval. The prior direct conditional derivative exists by projected marginal negative moments for p>0; the identity also defines its integral without differentiating the saturated determinant. No inverse full covariance K is used. The expression in braces, averaged over g conditional on all lower rows and W_1, has mean zero: apply the same Gaussian rescaling identity with wider power replaced by a constant, or standard integration by parts; the smaller lower Gram is SPD a.s. so the smaller first-row power is smooth. Therefore subtract the *actual leading minor* P_B, which is constant in g:

```math
 E[(a\partial_a U_a)F_C]
  =E[(U_a-P_B)\{(N-\|g\|^2)F_C+\partial_{gR}F_C\}].
```

The bracket has uniformly bounded L^s for some s>1, across all compact positive/zero exponent ranges, arbitrary residual covariances (even singular), and any bounded or divergent smaller amplitude sequence. Use §1 for the derivative, including q factor and b_ref normalization, and polynomial moments of g and F_C. The smaller zero-power endpoint is especially harmless (derivative identically zero). This score subtraction is the decisive new step.

To bound U_a-P_B, rotate B columns as in the previous small-wider proof or condition its other columns. The normalized determinant is D_E |w+a^{-1} z|², leading minor D_E w², where w is a coordinate of the uniformly oriented one-dimensional complement of standard surviving columns and z standard scalar normal independent of the orientation. Both logarithms have all finite absolute moments uniformly for a>=1: w+a^{-1}z and w have bounded density near zero by the spherical projection and elementary convolution split, and D_E is a marginal Bartlett Gram. Under a common Gaussian realization the logarithm difference tends to zero almost surely (w!=0 a.s.) and in all finite L^r by uniform integrability. Then

```math
 |U_a-P_B|\le p\,|\log(D_B(a)/a^2)-\log M_B|\,(U_a+P_B).
```

All finite positive moments of U_a,P_B are bounded uniformly for p in [0,p0]. Hölder therefore yields ||U_a−P_B||_{L^r}=p o(1) for every fixed r, uniformly in p and residual covariance/loading directions as a->infinity. It follows that the **wider normalized-factor correction is p o(1)** even when q also tends to zero, with no dependence on any lower bound for q. This is stronger than the previous signed odd-kernel argument (which used q in a positive compact interval for uniform Hölder exponent) and retains the p factor even under an exact common residual.

## 3. Bounded wider amplitude while the smaller amplitude diverges

For an a bounded independently of b->infinity, use actual mean absorption in the saturated marginal rather than the scaling identity. Put

```math
 H(a)=E[(D_B(a)^p-1)(F_C(b)-1)],\quad F_C(b)=(D_C(b)/b^2)^q.
```

Translate the first B Gaussian row by a h_B. Then the wider determinant inside becomes centered D_B(0); C's mean becomes b h_C−a h_B R and the Gaussian likelihood factor L_a=exp(a g dot h_B−a²/2) has all finite moments uniformly for bounded a. Thus

```math
 H(a)=E[(D_B(0)^p-1)(F_C(b,a)-1)L_a].
```

For b sufficiently large, the new smaller mean amplitude is comparable to b (||h_C||=1, ||h_B R||<=1). The estimates of §1 yield F_C(b,a)-1=O(q) in any finite L^r and partial_a F_C(b,a)=O(q/b) in some L^s>1. D_B(0)^p−1=O(p) in any finite L^r by its fixed marginal Gaussian log moments. Differentiate the last actual-density equality in a; score part and smaller derivative then give H'(a)=O(p q) uniformly for bounded a and singular covariance. Notice E[F_C(b)] is independent of a before changing variables, although the B and C residuals are correlated. Thus the wider partial derivative of the normalized joint moment is exactly its unweighted marginal derivative plus a H'(a):

```math
 a\partial_a E[D_B(a)^p F_C(b)]
  =a\partial_a E[D_B(a)^p]+a H'(a)\ge -C p q a.
```

The unweighted derivative is nonnegative for every p>0 by the single noncentral determinant formula or Anderson. The analogous bounded smaller amplitude when a diverges is easier: write its derivative as the unweighted marginal smaller derivative plus E[(U_a−1)partial_b D_C(b)^q]; ||U_a−1||_{L^r}=O(p) and the rank>=2 smaller derivative is O(q) in some L^s>1 on bounded b, so the signed error is O(p q b).

## 4. Uniform large-radius exclusion for sequences approaching the joint corner

Normalize total loading squared norm to one. Take a sequence p_j,q_j→0 and t_j→infinity with full PSD cross covariance, and suppose its radial derivative is nonpositive. Pass to subsequence along which amplitudes a,b each diverge or remain bounded (at least one diverges). Divide tPsi_t by a^{2p}, b^{2q} for the corresponding divergent amplitudes, positive normalization at each center. All normalized power factors tend to 1 in L^r as their exponent tends to zero, by the uniformly integrable log estimates. 

- Both amplitudes diverge: the wider contribution is 2p E[U_a F_C]+p o(1) by §2, the smaller one 2q E[U_a F_C]+q o(1) by §1 and the projected derivative bound for diverging b. Their sum is positive for sufficiently large indices, even if p/q tends to zero or infinity.
- Only a diverges: its contribution is 2p E[U_a D_C(b)^q]+p o(1). Bounded smaller contribution is its single-target nonnegative derivative plus O(p q b) by §3's analogous smaller argument. Positive total eventually, since b bounded and q→0.
- Only b diverges: its leading term is 2q E[D_B(a)^p F_C]+q o(1). Bounded wider amplitude has contribution at least −C p q a by §3. Again leading positive for sufficiently large indices.

This excludes large-radius sequences arbitrarily approaching the joint exponent origin without any assumptions on ratio p/q, mean imbalance or residual covariance eigenvalues. Conversely any failure of a common cutoff for sufficiently small p,q would provide exactly such a sequence. No pathology from a saturated inverse moment has been discarded; the marginal rescaling identity explicitly cancels its derivative.

## 5. Compact middle and small-radius pieces at the joint corner

For small radius, section 3 of `zero_wider_power_neighborhood.md` and section 2 of `zero_smaller_power_neighborhood.md` combine: the independent-column increment has derivative >=p c²(a0/2−C sqrt(x)), with constants uniform for p,q in a compact box including zero (in particular smaller norm derivative exponent >=−1 and factor q, smaller marginal rank>=2). Base with unloaded independent column has both target widths <N and is nondecreasing also at zero powers. This proves a common nondecreasing small-radius region.

For each fixed compact middle radius interval 0<d<=x<=T, use the saturated mean absorption in `half_boundary_singular_localization.md` to obtain a bounded continuous mixed derivative partial_p partial_q Psi'(x) for p,q in a box [0,p0]×[0,q0], normalized loadings and PSD residual covariances. Indeed differentiating p inserts log D_B of the centered full marginal; q inserts log of the smaller shifted Gram. After the one t derivative, the only possible inverse norm singularity is the smaller projection of rank>=2, exponent at worst −1 times log powers (its other Gram factor also contributes a log determinant). All these moments are uniformly integrable by Hölder with margin from rank2, including shifted projected Gaussian density and marginal log Gram. Polynomial and Gaussian linear-exponential moments handle remaining factors. No saturated log gradient is taken. The same common square-root realization gives continuity; partial_p partial_q interchange with t differentiation by dominated/uniform integrability.

As Psi_{0,0}'=0, finite-dimensional integration in p,q yields

```math
 \Psi_{p,q}'(x)=\Psi_{p,0}'(x)+\Psi_{0,q}'(x)+p q\,R(x,p,q),\qquad |R|\le C_{d,T}.
```

For single determinants of full marginal rank at positive sample rows, the rank-one noncentral formula gives derivative of the normalized chi-square_N h moment in its noncentrality w equal to (h/N) times normalized noncentral chi-square_(N+2) moment to power h−1. As h↓0, that last positive moment ratio is continuous and strictly positive at w in bounded intervals (degree N+2>=4, so power −1 integrable), and the central Gram determinant-power constant tends to 1. With w=x||u||² or x||v||², on the compact set the single-target terms are at least c p||u||² and c q||v||² respectively for a common c>0. Because normalized loads satisfy their squared sum one, their sum is at least c min(p,q). The remainder is bounded in magnitude by C p q = C max(p,q) min(p,q). Choose both exponents sufficiently small to obtain strict positivity at every x in the compact middle radius range, uniform even if their ratio diverges.

Combine: if no common positive epsilon worked for all x/covariances/loadings, take p_j,q_j both tending to zero and points of strictly negative conditional derivative (continuous finite-radius derivative, mean value theorem). Subsequential normalized radii either approach zero, lie in a positive compact interval, or tend to infinity. Each case contradicts the three parts above. The zero loading case is constant and rescaling nonzero loads preserves monotonicity. Thus the joint corner theorem holds. The strip extension stated at the start now follows by using a smaller corner box and the already proved compact other-exponent strips.

## Literature and scope

Wang arXiv:2611.40994v1 Lemmas 5.2/5.4 and Q6.2/Q6.3: comparison and target question. The elementary Gaussian rank-one noncentral moment formula, marginal density rescaling (Gaussian score), Bartlett log integrability and Hölder are standard. Our earlier Jan1 block3 small-wider proof used signed odd-kernel cancellation with compact smaller exponents; this new marginal scaling score minus the actual leading minor avoids differentiating the saturated factor and simultaneously covers q tending to zero. It does not follow merely by taking an intersection of neighborhoods proved with the other exponent bounded away from zero. The new mathematical conclusion is a common positive-sized joint exponent corner and uniform near-axis strips over bounded other exponents, not a numerical delta nor the whole exponent plane. No arXiv submission or priority assertion. Independent proof review remains essential; numeric checks only validate the algebra.

Independent exact Wick polynomial checks of the marginal scaling identity: 11 rational fixtures, including residual covariance at singularity and B/C widths (2,1) and (3,2), all yield equality of derivative and subtracted score and zero leading-minor score. See `verify_joint_zero_score.py` in the reproduction directory. No numeric cutoff is inferred.
