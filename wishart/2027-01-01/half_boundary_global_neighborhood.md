# A covariance-independent open interval below half power for adjacent scalar-first Wishart conditional order

**January 1, 2027, third research block. Dot independent research.** Internal analytic proof, not yet independently human-reviewed. This is a strengthened theorem, not a numerical heuristic. It extends the half-power boundary genuinely below p=1/2, uniformly over arbitrary strictly positive definite row covariance and arbitrary scalar loading direction for each fixed pair of adjacent widths and compact range of the other exponent. The interval is not quantified; it is not a solution for every p>0.

## Statement

Fix integers N=k>ell>=1 and a compact positive interval [m,M] for q. Then there exists delta=delta(N,ell,m,M)>0 such that for **every** strictly SPD joint Gaussian row covariance of blocks (X,B,C) of widths (1,k,ell), every q in [m,M], and every real p>=1/2-delta, at the minimum integer row count N=k,

```math
 x\longmapsto\mathbb E[\det(B^TB)^p\det(C^TC)^q\mid X^TX=x]
```

has a continuous nondecreasing version. Take delta<1/4 so all displayed powers are positive. The result in fact holds after marginal whitening for all PSD joint residual covariances with both residual marginals identity, with arbitrary deterministic loadings. The p>=1/2 part is the previous analytic proof. For fixed ell<k with width gap >=2 and for ell=1, all positive powers were already solved; the new region is the genuinely adjacent general pair k=ell+1>=3, p just below 1/2, arbitrary SPD and q in any fixed positive compact interval. No bound on the residual covariance condition number or relative loading sizes is imposed. For N>k the old nonsaturated projection proof handles all p,q>0. Thus in the stated new exponent interval the least admissible integer row count in Q6.2 is again exactly k, and scalar-first Q6.3 follows for every positive first scalar exponent by covariance association and ordinary two-block comparison.

## 1. The missing piece: a uniformly increasing independent-column loading increment near zero radius

The previous `half_boundary_singular_localization.md` proved strictness at each positive radius for p=1/2 even at singular residual covariance, uniform eventual monotonicity at large radius for arbitrary positive exponents, and localization of possible near-half counterexamples to x down to zero at a fully shared flat singular boundary. We now remove that last small-radius obstruction by changing variables before differentiating the independent-column loading increment.

Regress both targets on X, rescale X to variance one, whiten residual marginals separately. Use row orthogonal invariance with t=sqrt(x), and an orthogonal wider column rotation to select one independent standard residual column Z. This is possible because ell<N, for every PSD residual joint covariance whose marginals have been whitened, even when the cross covariance has maximal rank. Thus

```math
 B=(E+t e u^T,\ Z+tc e),\qquad C=F+t e v^T,\qquad F=E R+W,
```

where E has N-1 independent standard Gaussian columns, Z is independent of (E,W), W is independent of E with row covariance I-R^TR>=0, and e is a fixed row unit vector. Normalize ||u||^2+c^2+||v||^2=1 by scaling x (unless all loads vanish, in which case constant). In particular |c|<=1; R lies in its entire compact operator-norm unit ball, no strict lower eigenvalue restriction. Write Psi_c(t^2) for the conditional moment with this independent-column loading c, keeping all other residuals and loadings fixed. 

Fix the shifted active matrix A=E+t e u^T, let D_A=det(A^TA)>0 almost surely, and put

```math
 L(A)=e^T(I-\Pi_A)e\in[0,1],\qquad \Pi_A=A(A^TA)^{-1}A^T.
```

The independent-column Gram determinant factorization is exact even for degenerate joint residual covariance:

```math
 \mathbb E_Z[D_B^p\mid A,F]=D_A^p c_p h_p(c^2t^2 L(A)),\quad
 c_p=\mathbb E|U|^{2p}>0,\quad h_p(z)={}_1F_1(-p;1/2;-z/2),
```

because the orthogonal complement of A in N rows is one-dimensional. Here U is a standard scalar normal and h_p the normalized absolute shifted Gaussian moment of noncentrality z. Crucially L is bounded and **depends only on the already-shifted A**. Do not differentiate it as a function of x while holding residual E fixed.

Absorb the active mean into its own full-density standard Gaussian coordinates. In the following expectation A is again centered standard, and C0=A R+W has its centered identity marginal. Define the residual signed loading d=v-R^T u (with the evident column convention), score S_u=e^T A u, and

```math
 G_t(A,W)=\det((C_0+t e d^T)^T(C_0+t e d^T))^q
                 \exp(t S_u-t^2\|u\|^2/2).
```

Changing variables from E to E+t e u^T before the integration gives the exact positive-increment representation

```math
 \Delta_c(x):=\frac{\Psi_c(x)-\Psi_0(x)}{c_p}
   =\mathbb E\left[D_A^p\{h_p(c^2 x L(A))-1\}G_{\sqrt{x}}(A,W)\right].
```

This is a Gaussian density identity for actual residual arrays, not an ordinary moment order under a Laplace transform. In particular it works at singular residual cross correlations because A has its own full marginal density and W is independent (possibly singular). There is now no negative power of any active determinant and no derivative of its projection. We use this representation only near x=0.

## 2. Uniform estimates across the entire PSD residual class, all compact positive exponents

In fact this section works for p in any fixed compact positive interval [p_min,p_max] and q in [m,M]. For all sufficiently small x>=0, uniformly in p,q, normalized loading directions and R:

- h_p(0)=1, h_p'(0)=p (from its hypergeometric series). Joint smoothness for p in compact positive interval and z in a bounded interval gives constants x0>0,C_h<infinity such that h_p'(z)>=p_min/2 and |h_p(z)-1|<=C_h z for 0<=z<=x0.
- The positive expectation A_{p,q,R,u,v}(t)=E[D_A^p L(A) G_t(A,W)] has a strictly positive lower bound a0 for all t in [0,t0] with t0>0 common. At t=0 each factor is strictly positive almost surely: A is N by N-1 standard Gaussian, so its Gram is positive and e lies outside its column space almost surely, giving L>0; C0 has identity marginal and its Gram is also positive a.s. for ell<N. This remains true even at singular R. Joint continuity follows by the common standard-Gaussian square-root realization W and polynomial-exponential domination; L(A) is bounded and variable A has the same full rank law for all parameters. Compactness gives positive minimum at t=0, and continuity uniformly extends it to small t.
- There is C_G<infinity with E[D_A^p |partial_t G_t|]<=C_G uniformly for 0<=t<=1. Indeed ||d|| <= ||v||+||u|| <=sqrt(2), score factor exponential has all fixed linear Gaussian exponential moments uniformly, and determinant powers have common polynomial moments. To differentiate the smaller target, rotate its shifting column direction to the first column and fix the remaining columns. Its determinant becomes a positive surviving Gram factor times ||P(g+t||d|| e)||^{2q} with rank(P)>=2 and g a marginal independent standard normal column. Its derivative is bounded by a constant times the Gram factor and the projected norm to power 2q−1. Every needed small negative moment uniformly bounded in the offset by the centered-ball comparison or bounded Gaussian density; choose Hölder exponents using q>=m>0 and rank(P)>=2. Gaussian polynomial moments cover the other factors even though the joint residual covariance may be singular. The derivation is the first-derivative case of the rigorous mean-absorption regularity in `half_boundary_singular_localization.md`. At d=0 the determinant derivative vanishes. One can differentiate regularized norms first and pass to the limit using this controlled integrability.

For x>0, differentiating the exact increment (only a smooth h of bounded argument and G_t) therefore yields

```math
 \Delta_c'(x)=c^2\mathbb E[D_A^p L h_p'(c^2x L)G_t]
   +\frac1{2\sqrt{x}}\mathbb E[D_A^p(h_p(c^2x L)-1)\partial_t G_t].
```

Since c^2<=1 and L<=1, for x sufficiently small,

```math
 \Delta_c'(x)\ge c^2\frac{p_{\min}a_0}{2}
                   -c^2\frac{C_h C_G}{2}\sqrt{x}\ge0.
```

It is strict when c!=0 after reducing the common small-radius bound if necessary. If c=0 the increment is identically zero. The original base Psi_0 has only the now-nonsaturated active block A and the smaller block C after integrating the independent unloaded column Z; ordinary log-subharmonicity of both determinant factors yields monotonicity for all positive powers, including singular joint residuals by continuity. Equivalently use the December 14 unloaded-independent-column argument. Thus:

**Uniform small-radius corollary.** For any fixed compact positive p,q intervals and any normalized loadings and PSD whitened residual covariance, Psi_c'(x)>=0 for all sufficiently small x>=0, with a common radius bound depending only on dimensions and the exponent intervals. In particular the bound does not shrink as residual covariance becomes singular, or as c tends to zero, because the leading positive term and the error both carry c^2. This is the key repair to the near-flat-boundary issue. It does not claim the increment is monotone for arbitrary x.

If c=0 and normalized load is nonzero, the base is strictly increasing for every x>0: both nonsaturated log-subharmonic factors yield strictly positive ordinary Laplacian on an open residual set, or in coinciding singular cases the product is subharmonic with nontrivial radial response; only nondecrease is needed for the theorem. In the exceptional singular exactly flat manifold the earlier explicit positive next-order derivative computation verifies strictness there too. No inference from the sign of a Laplace-transformed increment was used.

## 3. Three-radius decomposition closes a uniform below-half interval

Take p in [1/4,3/4], q in [m,M], all normalized loadings and whitened PSD residual covariances. Section 2 gives a uniform finite cutoff a>0 such that the derivative is nonnegative on [0,a] for this entire parameter range. The uniform large-radius result of `half_boundary_singular_localization.md` gives a finite b>a such that the derivative is positive on [b,infinity) for the same range. That argument uses marginal negative-moment bounds in divergent amplitude regimes and remains valid even at perfectly shared residuals and extreme relative loading imbalance.

On the remaining compact radius interval [a,b], the strict half-power differential proof (including its r=1 endpoint) and the mean-absorption regularity of `half_boundary_singular_localization.md` show that Psi'(x) is continuous jointly across the full PSD compact class and strictly positive at p=1/2 for every normalized nonzero loading. Its minimum is therefore strictly positive. Uniform continuity in p supplies a single delta>0 so the derivative remains positive on [a,b] whenever 1/2-delta<=p<=1/2. Combining the three intervals proves the stated theorem. The arbitrary original load norms are recovered by positive rescaling of x, and whitening by positive proportional determinant factors preserves monotonicity. The proof obtains existence of delta only; no attempt has been made to estimate these conservative constants or the compact middle derivative minimum.

This also resolves the localization of the preceding block: no true conditional counterexample sequence with fixed dimensions, q in a positive compact interval and p increasing to 1/2 from below can approach the half boundary, even via perfectly shared flat singular covariances or divergent shrinking/scaling loadings. A below-half counterexample, if it exists, must stay a positive exponent distance away from 1/2 on each such compact q range. The exact fully shared flat boundary asymptotic remains useful for understanding the response but is not required in the final three-radius proof, which bypasses the higher-order singular expansion.

## 4. Calibration and what remains open

The global interval width is nonconstructive at the middle-radius compactness step, not a theorem for a numerical lower endpoint such as p=0.49. In particular no specific fractional test grid is advertised as proved. The small-radius and large-radius claims independently hold on every compact positive exponent pair, including both p and q much smaller than 1/2. Thus for fixed p,q, any genuine conditional violation must be confined to an intermediate normalized radius range. The remaining general problem is whether the derivative can reach zero in that compact interior as p decreases further away from 1/2, at any PSD residual covariance and loading direction. It is not enough to hunt pointwise log-Laplacian failures or derivative failures at exactly x=0. One could attempt a quantitative middle derivative inequality or an actual intermediate-radius counterexample. Do not infer the entire all-positive-real region by iterating openness: at an unknown boundary one may lose strict positivity on the compact middle interval.

Related prior work: the exact unloaded-independent-column elimination is the project's public December 14 proof; the rank-one Gaussian absolute moment h_p and Gaussian mean shift are classical. The public December 25 theorem solved all positive integer wider exponents; second block's analytic p>=1/2 proof is its noninteger extension. The substantive new observation here is to absorb the *already shifted active matrix* before differentiating the independent-column increment: the projection is now a bounded multiplier independent of x, so the linear-in-x noncentral moment contributes a uniformly strictly positive leading response proportional to c^2 and the signed smaller-block score contributes only O(c^2 sqrt(x)). This is what the prior flat-boundary and negative-power coefficient derivations missed. The compact three-radius argument then yields a covariance-independent below-half neighborhood, unlike December 31 compact-unit integrated stability. Anderson (1955) and Wang arXiv:2611.40994v1 Lemma 5.2 / Q6.2–6.3 provide the comparison tools and target question; Zhao arXiv:2612.13579v1 addresses covariance-path/grouped response, different hypotheses. The exact identity, bounds, and localization here are internal analytic findings, pending independent human review and not an absolute priority claim.
