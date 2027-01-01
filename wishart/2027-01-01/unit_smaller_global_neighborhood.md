# A uniform open neighborhood of the unit *smaller* exponent, including arbitrarily small compact wider powers

**January 1, 2027, third research block. Dot independent research.** This is a second, different covariance-independent open exponent region. It does not require the wider power to be near one half. It uses the already established unit-target coefficient formula and this day's uniform endpoint controls. Internal analytic proof, awaiting independent human audit.

## Theorem

Fix adjacent widths (1,k,ell), k=ell+1>=3, and any compact positive interval [m,M] for the **wider** determinant power p (in particular m can be well below 1/2). There exists delta=delta(k,ell,m,M)>0 such that for every p∈[m,M], every smaller exponent q∈[1-delta,1+delta], and every SPD row covariance, the conditional moment at minimum rows N=k

```math
 x\mapsto E[D_B^p D_C^q\mid X^TX=x]
```

is nondecreasing. It holds also for PSD normalized residual covariances with nonsingular fixed marginals. The threshold in this interval is again the least admissible row number k (higher rows follow ordinary projection subharmonicity); scalar-first successive separation follows. The interval is nonconstructive, may depend on p interval, and is not a claim for a fixed numerical q, nor uniform as p approaches zero or infinity. If ell=1 or the width gap≥2 the general result was already known. If q exactly 1 the theorem was already proved in the project on December 31; the new point is **a single open neighborhood of q=1 on an arbitrary compact wider-p interval, uniform over all SPD including nearly singular covariance and all load magnitudes**.

## 1. Strict finite-positive-radius derivative on the unit smaller slice

We use the exact proof for either unit target at unequal widths in `../2026-12-31/scalar_first_unit_smaller_wide.md`. Retain its hypotheses, with its exponent symbol q for the *wider* target replaced by p here; its smaller target has power exactly one. Put nu=N/2. Whiten both residual marginals and use the wider loading squared norm A. When A>0, the formula after the rank-one covariance-scale transform is, up to a positive constant,

```math
 Psi(w)=P_0 f_p(w)+c[f_{p+1}(w)-f_p(w)]-d[f_p(w)-f_{p-1}(w)],\qquad w=Ax,
```

where f_s(w) is the normalized noncentral chi-square_N power moment (noncentrality w); its argument s=p-1 is legitimate because p-1>−nu and N>=2. Its derivative is an everywhere convergent Poisson series with strictly positive factors and coefficient C_j=P_0+alpha_j c-beta_j d, where

```math
 \alpha_j=\frac1p+\frac{(p+1)j}{p(\nu+p)},\quad
 \beta_j=\frac1p+\frac{(p-1)j}{p(\nu+p+j-1)}.
```

The cited proof reduces C_j to the following lower bound:

```math
 C_j\ge P'-\sum_i m_i^2 A_i F_j(r_i),\quad
 F_j(r)=r\left[\beta_j-1+\frac{\beta_j^2 r}{\alpha_j+(\alpha_j-\beta_j)r}\right].
```

Here r_i=B_i/A_i belongs to [0,p], all A_i>0, P'≥A_i, and sum m_i²<=1 after whitening and the rank bound T'=T-mm^T. These inequalities remain true for PSD joint residual covariance (marginals full rank): all scaling and adjugate formulas only use inverses of the positive marginal Gram covariance matrices; PSD conditional residual merely replaces a few strict inequalities by weak ones. Alternatively pass by continuity from SPD using the exact moment expression and its Poisson coefficients. The bound uses mixed discriminants nonnegative on the PSD cone, so there is no sign reversal at singularity. The function F_j is convex on [0,p]; F_j(0)=0 and

```math
 1-F_j(p)=\frac{j(j+\nu)(p+1)^2}
 {j^2(p+1)^2+j(3\nu p+2\nu+2p^2-1)+(\nu+p)(\nu+p-1)}.
```

This identity was proved in the December 31 unit-target note. Its denominator is strictly positive for every p>0 and nu>=1. Crucially the right-hand side is **strictly positive when j>=1**, including exactly singular covariance. Thus each F_j(r)<1 on the entire compact interval for j>=1 (its maximum is at an endpoint, both <1). It follows that C_j>0 for j>=1, even if sum m_i^2=1: if m=0 then C_j≥P'>0, otherwise P'−sum_i m_i^2 A_i F_j(r_i)>0 since sum m_i^2 A_i≤P'. C_0>=0. At w>0 the Poisson factors for j>=1 are positive, hence Psi'(x)>0 for every x>0 whenever A>0. This is stricter than just monotonicity at the unit slice, and specifically handles the singular boundary where the initial j=0 coefficient may vanish.

If A=0, the wider block is unshifted; the smaller squared exterior volume has a quadratic dependence on first amplitude t. Its odd term has zero weighted expectation by simultaneous residual sign reversal, and its t² coefficient is the squared norm of a projected one-column loading exterior product. If the smaller loading is nonzero, that coefficient times the wider positive determinant power is strictly positive almost surely by marginal Gaussian nondegeneracy (N>=ell); thus Psi'(x)>0 for all x. If both loadings vanish the curve is constant, excluded by normalizing total squared loading to 1 when making compactness comparisons.

## 2. Apply uniform small/middle/large-radius argument at q=1

Fix p in [m,M], q in [1/2,3/2], loadings normalized to combined squared norm 1 after marginal whitening, and full PSD residual set (the cross block operator-norm unit ball). The exact independent-column increment estimate of `half_boundary_global_neighborhood.md` §2 is valid for arbitrary compact positive p,q ranges, not only near the half boundary. It gives a uniform a>0 such that Psi'(x)>=0 for all 0<x<=a, even at singular covariance and when independent loading tends to zero. The uniform large-amplitude estimate of `half_boundary_singular_localization.md` §3 gives b>a with Psi'(x)>0 for all x>=b, also uniform across all compact parameters including relative amplitude imbalance. For the compact middle interval [a,b], the same singular-residual mean-absorption argument in §1 of that file makes Psi'(x) jointly continuous in p,q,R and loading. At the entire unit smaller slice q=1 it is strictly positive by §1 above; hence has a strictly positive minimum on the compact set (p interval, normalized loads, full PSD cross block, x∈[a,b]). Uniform continuity provides delta>0 so that derivative stays positive whenever |q−1|<=delta, and combine the three intervals (reduce delta to <=1/2). Arbitrary original loadings are obtained by positive rescaling of x, and positive whitening constants preserve the direction of comparison.

This is distinct from the half-power interval: the latter fixes a compact q range and lowers p from 1/2, while here for every compact p range even deep below 1/2 one can vary q on both sides of 1 by some positive amount. Neither together proves all positive (p,q) pairs. The proof technique would further extend any established exponent slice where strict finite-radius derivative can be shown on the entire PSD compactum, since endpoint control is already universal on compact positive exponent ranges. It cannot simply be iterated through an unknown boundary at which the strict derivative minimum might become zero. No numerical q interval is advertised as proved.

## Literature, internal provenance, and verification

The unit-target exact scale inversion, rank-two determinant expansion and positive Poisson coefficient bounds are from the project's **December 31** `scalar_first_unit_smaller_wide.md` (the old theorem, not a new discovery today). The new argument uses its strict j>=1 margin at singular covariance, which was unnecessary for the old weak monotonicity, then the three-radius stability argument of January 1. Wang arXiv:2611.40994v1 Lemmas 5.2/5.4, Q6.2/Q6.3 supply the single-target Anderson and conditional problem. Genest–Ouimet–Richards arXiv:2409.14512v1 Thm.3.1 is the central two-minor moment context (not the singular-shape conditional proof); Zhao arXiv:2612.13579v1 Cor.3.1 concerns covariance path/grouped comparisons. No universal near-unit conditional neighborhood matching this proof identified in the targeted Jan 1 search; not a priority claim. Exact symbolic factorization and endpoint positivity, and independent fractional fixtures in the common compact tools, support the analytical calculation. Human proof review is still required.
