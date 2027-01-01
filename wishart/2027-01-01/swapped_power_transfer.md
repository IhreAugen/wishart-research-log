# A positive convolution transfer for swapping the nonunit power

2027-01-01 first research block. A structural consequence of the square-wider proof, not another exponent grid. Results:
1. For the critical adjacent ordered widths (1,k,k-1), k=3,4,5, N=k, at wider exponent p in [2,4] and smaller exponent 2, arbitrary SPD covariance, full scalar-first conditional monotonicity holds. Thus the continuum of wider nonunit powers is not restricted to p=2.
2. For k=3 the assertion holds for **every real p>=2** whenever the squared norm of the first regression into the whitened wider residual target is at least that into the whitened smaller residual target. Both may be nonzero, cross covariance arbitrary. No universal p>4 claim is made outside that loading inequality.
3. The underlying convolution lemma applies whenever the required increment from the original placement is known to have nonnegative nondecreasing conditional inverse, not only for these dimensions.

## 1. The multiplier lemma

For nu>=1 put

```math
\mathcal T_\nu[F](s)=E F(sR),\quad R\sim\chi^2_{2\nu},\quad s>0.
```

Let F(x)>=0 be continuous nondecreasing, with finite transforms at all s>0 (polynomial growth is sufficient for all examples). Put r=1/(2s). Then
```math
\mathcal T_\nu[F](s)/r^\nu
=\Gamma(\nu)^{-1}\int_0^\infty e^{-rx}x^{\nu-1}F(x)\,dx.
```
If A>=B>=0 and eta>=0, the multiplier

```math
K(s)=\left(\frac{1+s A}{1+s B}\right)^\eta
=\exp\left[\eta\int_0^\infty e^{-rt}
\frac{e^{-Bt/2}-e^{-At/2}}{t}\,dt\right]
```

is the Laplace transform (in r) of a positive locally finite measure mu, including a unit atom at zero. Indeed the logarithmic integral is verified by differentiation in A from the case A=B. Expand the exponential as sum of positive convolution powers of the locally integrable kernel, with weights eta^j/j!. Tonelli gives the finite Laplace transform at every r>0, including B=0, so the measure is locally finite. K-1 removes its atom and retains a positive measure.

Multiplication by either K or K-1 corresponds to replacing F by

```math
F_*(x)=\int_{[0,x]}(1-t/x)^{\nu-1}F(x-t)\,\mu_*(dt)
```

for the corresponding positive measure mu_* (the zero kernel at t=x if nu>1). This follows by ordinary Laplace convolution of x^{nu-1}F(x), then dividing by x^{nu-1}. As x increases at fixed 0<=t<=x, both factors are nonnegative nondecreasing since nu>=1, and the domain enlarges. Thus F_* is nonnegative nondecreasing. For the Gaussian functions used below, the actual continuous inverse is determined by Laplace uniqueness, so no separate choice of value at singular boundaries is required. This is a positive radius-transform operator rather than a sign statement about the transform alone.

## 2. Apply to the adjacent inactive-loading difference

Use the canonical whitening in the square-wider notes. Let A_0 be the squared active wider regression norm, a_0 its squared independent inactive component, A=A_0+a_0, B the smaller regression squared norm; do not confuse B with the matrix block. If B=0 the zero-complementary-loading theorem already applies, or take B->0 by continuity. The elementary-symmetric central formula of either target exponent being two uses the same symmetric matrix M_p (canonical correlations are symmetric between targets after removing the excess independent columns). Denote by Q_0(s) the homogeneous quadratic polynomial U_s^TM_p U_s at a_0=0, and by Q_{a_0}(s) that after including the inactive loading. For normalized conditional functions, the central scale moments in the two exponent placements are exactly

```math
H_{(2,p),a_0}(s)=(1+sB)^{p-2}Q_{a_0}(s),\quad
H_{(p,2),a_0}(s)=(1+sA)^{p-2}Q_{a_0}(s).
```

The central independent constants differ between exponent placements but are strictly positive and independent of s and of a_0, since both target residual marginals are whitened. Each normalization can therefore be handled separately. The square-placement normalized polynomial is the same: for rank<=k-1 cross-covariance the independent wider coordinates integrate out; whichever exponent is two, the resulting two active-width marginals have equal size k-1, so exchanging them leaves the joint canonical polynomial unchanged.

The zero-inactive-loading conditional function of the swapped placement (p,2) is nonnegative nondecreasing for all p>0 by rank compression: both active widths k-1<N, so the same projection-rank spherical argument applies. Set eta=p-2>=0. Decompose the swapped scale moment exactly as

```math
\begin{aligned}
H_{(p,2),a_0}
={}&H_{(p,2),0}
+\left[\left(\frac{1+sA}{1+s A_0}\right)^\eta-1\right]H_{(p,2),0}\\
&+(1+sA)^\eta[Q_{a_0}-Q_0].
\end{aligned}
```

The second term has nonnegative nondecreasing inverse by the multiplier lemma for A>=A_0 and eta>=0. This step explicitly handles the dependence of the prefactor on the inactive loading; treating it as fixed when the exponent is swapped would be wrong.

For p in [2,4], the simplex certificates in the square-placement studies prove each coefficient d_j of Q_{a_0}-Q_0=sum_{j>=1}d_j s^j is nonnegative at k=3,4,5. This is a stronger sub-result than the complete signed-count theorem. At k=3 it was independently confirmed in l2_simplex_exact.py; for k=4,5 use the same triple family certificates. Each s^j(1+sA)^eta has inverse
x^j f_{nu+j,eta}(Ax)/(2^j(nu)_j), nonnegative nondecreasing because eta>=0. Hence the third term also has the desired inverse. Summing gives the first result for every SPD covariance, for k=3,4,5, p in [2,4], smaller power two. All positive first-scalar exponents then separate by covariance association.

For arbitrary real p>=2, if A>=B and the square-wider result established that its inactive-loading increment (1+sB)^eta(Q_{a_0}-Q_0) has nonnegative nondecreasing inverse, write the third term as

```math
\left(\frac{1+sA}{1+sB}\right)^\eta
\left[(1+sB)^\eta(Q_{a_0}-Q_0)\right].
```

The multiplier lemma transfers this monotonicity. The all-q width-three theorem explicitly proved the inactive difference is nondecreasing and zero at x=0, not merely the full conditional moment monotone, so it satisfies the needed hypothesis. This gives the second result at k=3. If A<B and p>4, neither the ratio argument nor the individual d_j positivity can be assumed; discovery-only scans found negative d_j even at A<=B at large powers. No theorem there yet.

## 3. Literature comparison and validation

Wang [arXiv:2611.40994v1](https://arxiv.org/html/2611.40994v1) Q6.2/Q6.3 gives the ordered conditional question and generic row threshold; the multiplier here acts on the one-dimensional known Gamma radius transform and positive conditional **increments**, not on an arbitrary Laplace order. It avoids interpreting scale monotonicity alone as conditional monotonicity. Its exponential identity is elementary Laplace convolution (the logarithmic resolvent ratio is a standard positive kernel). Zhao [arXiv:2612.13579v1](https://arxiv.org/html/2612.13579v1) Corollary 3.1 concerns full-admissible shape covariance path comparisons rather than this transfer. The earlier Dec 31 theorem for one unit exponent is distinct. No exact matching swapped placement identified by targeted search; novelty not asserted beyond the project baseline. Human independent review still required.

The central-polynomial symmetry and inactive difference identities were already checked by direct rational replay. The l=2 simplex minor certificate has all nonnegative Bernstein coefficients with positive maxima on the [1,4] exponent box (and l=3,4 separate certificates cover the same box). The positive convolution itself is a constructive analytic argument, not inferred from numerical resulting signs. Optional Laplace integral checks are only sanity tests.

## 4. Simpler direct placement transfer, including powers below two

The central relation itself gives

```math
H_{(p,2)}(s)=\left(\frac{1+sA}{1+sB}\right)^{p-2}H_{(2,p)}(s).
```

Hence whenever the square-wider full conditional theorem is proved at smaller exponent p and (p-2)(A-B)>=0, the entire swapped conditional function transfers directly by the multiplier lemma: use numerator A, denominator B and exponent p-2 when p>=2, or numerator B, denominator A and exponent 2-p when 0<p<=2. No decomposition into inactive increments is required for this particular load-ordered implication. In particular at (1,3,2), the swapped placement is now proved for **every 0<p<=2 whenever A<=B**, and every p>=2 whenever A>=B. At (1,4,3) the same load-ordered transfer holds for every p in (0,4]; and at (1,5,4) at least p in [1,4]. The full-SPD p in [2,4] result of §2 is stronger because it removes the loading norm constraint. At equal whitened loading norms the normalized transforms simply agree for every p in the solved square-placement slice.

This transfer does not apply with the opposite loading norm inequality; the corresponding ratio can decrease under the Laplace variable and is not a positive convolution kernel in general.

## 5. General exponent-order transfer (not restricted to exponent two)

The same argument holds for any two positive real determinant exponents p,q and any two target widths k,l with N>=max(k,l,2). The first block must be scalar, and we compare a fixed SPD row covariance. At each central covariance scale s, whiten the two marginal targets and take their canonical correlations. Integrate inactive columns on either side by conditional Gaussian projection: each inactive width factors into an independent central determinant-power constant, while the active widths on the two sides both equal the common cross rank. This applies independently of the larger original width and of the powers. On that equal active-width pair, the normalized centered law with canonical correlations is exchange symmetric. Therefore the remaining normalized central moment Phi_{p,q}(s) is exactly Phi_{q,p}(s), without needing a combined nonsingular Wishart density or a matrix hypergeometric formula.

With each normalization by its corresponding independent central constants,

```math
H_{(p,q)}(s)=(1+sA)^p(1+sB)^q\Phi_{p,q}(s),\qquad
H_{(q,p)}(s)=(1+sA)^q(1+sB)^p\Phi_{p,q}(s).
```

Consequently H_(p,q)/H_(q,p)=[(1+sA)/(1+sB)]^(p-q). The positive convolution lemma proves:
- if (p-q)(A-B)>=0, nonnegative nondecreasing conditional inverse for (q,p) implies it for (p,q);
- if A=B the two normalized conditional functions coincide by transform uniqueness, whether monotone or not;
- this is a one-way implication at a fixed covariance (or a uniform class with the relevant norm order), **not** a theorem that the two exponent placements are simultaneously monotone for arbitrary SPD covariance.

This reduces exponent-placement work in later proof searches: after equal load norms, the hard direction to establish is the placement in which the comparatively larger exponent is attached to the comparatively smaller whitened regression norm. The other direction follows automatically. It is independent of the finite rational certificates and works for real noninteger exponents. It uses the ordinary canonical correlation reduction (classical), but the radius-kernel monotonicity transfer is the added argument here. Targeted prior-paper checks above do not establish novelty priority.
