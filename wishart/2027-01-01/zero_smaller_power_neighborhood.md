# A uniform neighborhood of the smaller power zero

**January 1, 2027, third block. Dot independent research.** Complementary to `zero_wider_power_neighborhood.md`. Fix adjacent widths (1,k,k−1), k>=3 and N=k. For any compact positive interval [m,M] of the **wider** exponent p, there exists delta_1>0 uniform over that interval, all strictly SPD residual covariances and all loadings, such that conditional monotonicity holds for every 0<q<=delta_1. PSD normalized residuals with nonsingular marginals are also covered. The argument includes more general unequal widths (already solved when gap>=2 or scalar smaller). No specific numeric exponent interval is asserted. Unlike the prior small-wider theorem, no signed scalar kernel issue occurs in the block whose exponent approaches zero, because that smaller block has projection rank at least two. This proves a further edge neighborhood, not their intersection at p=q=0 nor the entire positive plane.

## 1. Uniform middle compact interval via the log-smaller derivative

Use the saturated mean-absorption formula of `half_boundary_singular_localization.md` to retain the saturated determinant unshifted when differentiating x. The smaller projected norm has rank>=2. Its first derivative after differentiating in q at q=0 involves at worst a projected inverse norm to exponent one times a factor of log norm at positive q. This is uniformly locally integrable (choose Hölder power between one and two, slightly smaller to absorb log moments) even as q→0. The p exponent stays in the compact [m,M]; all other factors have all finite moments, including fixed linear exponential moments. The common normalized residual square-root representation gives joint continuity of Psi'(x) and partial_q Psi'(x) on compact intervals x∈[a,b] with a>0, for q∈[0,q0], across PSD residual boundaries. This is the smaller-power version of the same density differentiation, not a derivative of an unregularized saturated log norm.

At q=0 the derivative is the single wider determinant response, strictly positive for nonzero u by the rank-one noncentral determinant formula (its Poisson derivative coefficients are strictly positive for p>0). If u=0, that derivative vanishes, but the response to q is

```math
 \left.\partial_q\Psi_{p,q}'(x)\right|_{q=0}
   =\frac{d}{dx}E[D_B^p\log D_C(x)]>0\qquad (v\ne0,x>0).
```

Indeed fix all residuals; B unshifted, and rotate the smaller load to one column to get log of a projected squared norm of rank>=2. Its logarithm is subharmonic; for rank>2 ordinary Laplacian positive, for rank2 the positive distributional logarithmic-potential mass lies on the affine codimension-two zero set. With positive probability that set intersects the interior of any positive radius ball, because the projected centered marginal Gaussian is full in the projection subspace. Multiply by D_B^p>0 almost surely, use sphere-mean derivative and Fatou on nonnegative forward differences. This is the same strict log-projection argument in the small-wider proof, but now the active target is already nonsaturated so there is no Poisson increment needed. Thus on the closed u=0 normalized compact set the response derivative has positive minimum. In a neighborhood of u=0 and q=0 it stays positive by continuity; integrate partial_q from zero where Psi_{p,0}'≥0. Away from u=0 the initial wider derivative has a positive compact minimum and continuity suffices. This proves the uniform middle-radius result.

## 2. Uniform small radius down to q=0

In the independent-column increment `half_boundary_global_neighborhood.md` §2, h_p'(0)=p>=m is uniformly positive. Its positive multiplier E[D_A^p L G_t] has positive compact lower bound at q=0 too. The needed derivative bound on G_t holds uniformly for q∈[0,q0], because the norm derivative has coefficient q and exponent 2q−1≥−1, with projected rank>=2 (q=0 term is zero); the remaining Gaussian score is unchanged. Hence the same Delta_c'(x)≥c²(const−C sqrt x) proves uniform small-radius nondecrease. The unloaded-independent-column base remains monotone with q=0 included. No bound on relative loads is needed.

## 3. Uniform large radius when q tends to zero

The key elementary improvement here is that the smaller projection has rank r=N-ell+1>=2. Rotate smaller loading to first column, let P project away from survivors, z=P g, w=P e. If b=t||v|| diverges, write s=1/b. Its normalized factor is

```math
 U_C=D_{\rm rest}^q\|w+s z\|^{2q}.
```

The marginal projection is uniformly oriented. Express coordinates in an independent orthonormal basis of its range (external Haar basis rotation if needed); w in those coordinates is distributed as the first r components of a uniform N-dimensional unit sphere, independent of the standard r-vector z from the remaining Gaussian column. This follows from Haar invariance of the projection and choosing a uniform frame; the norm statistics do not depend on the frame choice. When r<N the distribution has density proportional to (1-||w||²)^((N-r-2)/2) in the unit ball, bounded near zero (possible integrable endpoint divergence does not matter). When r=N it is concentrated on the unit sphere, away from zero. Convolution with s z, s∈[0,1], has uniformly bounded density on a fixed neighborhood of zero for s>0 (split the w mass inside radius 1/2 and outside as in §4.3 of `zero_wider_power_neighborhood.md`; Gaussian tail factor exp(-const/s²)s^{-r} handles the outside part). At s=0 use the bounded-near-zero marginal density or its absence of mass in that neighborhood. Hence ||w+s z|| has uniformly bounded negative moments of every fixed exponent <r, and all fixed absolute log/positive polynomial moments. These estimates hold independent of cross covariance because they are marginal statements used with Hölder.

The smaller correction term in its measure derivative, after the leading 2q U_C is separated, has absolute value bounded by

```math
 2q D_{\rm rest}^q s\|z\|\|w+s z\|^{2q-1}.
```

For q in [0,q0] any negative exponent has magnitude at most one; take a Hölder power between one and two, with the uniform marginal negative moments above. Thus its expectation against any other normalized polynomial-positive-moment block is **q o(1)** as b diverges uniformly down to q=0 (in fact O(q s)). Moreover log moments and |e^{qL}-1|<=q|L|(1+e^{qL}) give ||U_C−1||_{L^r'}=O(q) for every fixed finite r', as in the small-wider proof. For bounded b the unnormalized smaller factor also has uniform log moments (now use the full shifted projected Gaussian norm), and its logarithmic-amplitude derivative is O(q) in expectation times other polynomial factors. All statements include singular joint covariance via marginal/Hölder bounds; no independence of the two targets is needed.

Now suppose a sequence t→infinity with normalized loadings, p∈[m,M], 0<q<=q0, full PSD residuals, and nonpositive derivative. If q has positive subsequential limit, the older compact-positive theorem rules it out. Otherwise q→0. Pass to subsequence a=t||u||, b=t||v|| each bounded with limit or divergent; at least one diverges. Divide tPsi_t by a^{2p}, b^{2q} for the corresponding divergent amplitudes (normalization at center only). A divergent B contributes 2p E[U_B U_C]+o(1) by ordinary compact positive-p large-radius proof, while any smaller term contributes O(q) by preceding estimates. If a diverges this contradicts nonpositivity. Otherwise b diverges, a bounded. The smaller leading term is 2q E[D_B(a)^p U_C]+q o(1) with expectation tending to a positive number; the wider term splits

```math
 a E[U_C\partial_a D_B(a)^p]
   = a\partial_a E[D_B(a)^p]+a E[(U_C-1)\partial_a D_B(a)^p].
```

For bounded a the wider marginal determinant derivative has a uniform L^s bound for some s>1, since p stays bounded away from zero; rank-one projection negative exponent 2p−1 is strictly greater than −1. Hölder bounds the error by C a q. If a→a0>0 the unweighted derivative tends to a strictly positive noncentral determinant derivative and dominates q. If a→0 the unweighted derivative is nonnegative and the error o(q), while the smaller leading term is strictly positive divided by q. All sequences contradicted. This proves a common large-radius cutoff, even as smaller power q approaches zero with arbitrary relative load sizes and nearly singular covariance.

## 4. Combine and relation to earlier results

Uniform endpoints and the middle compact comparison give delta_1>0, rescale loadings and restore positive whitening constants. This adds the small-smaller-power edge to the previously established small-wider, half-wider, high-wider and unit-smaller neighborhoods. One cannot infer a uniform neighborhood of the corner p=q=0 from the two strip statements, since constants may shrink with the other exponent. The remaining compact middle derivative gap on the positive exponent plane is not settled.

The density/negative-moment projection estimate, Gaussian mean shift and logarithmic-potential argument are elementary tools; the explicit uniform q→0 large-amplitude correction is the new step. Wang arXiv:2611.40994v1 Q6.2/Q6.3 and projection logarithmic subharmonicity provide the framework. Earlier Dec14/Dec25/Dec27 established width-gap/positive-integer/scalar-smaller cases; this note only claims new adjacent small-smaller-power with arbitrary compact positive wider p. The ordinary unconditioned product inequality is not the problem being solved. Await independent human review; no priority claim.

**Late same-day update:** the separate edge proof above is unchanged. The distinct marginal-score argument in [joint zero corner](joint_zero_corner.md) now establishes the common corner and bounded-exponent near-axis strips, which could not follow from the separate edge neighborhoods alone.
