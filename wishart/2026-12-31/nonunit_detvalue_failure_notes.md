# Nonunit wide determinant-value reconnaissance: exact obstruction to coefficientwise method

2026-12-31 first research block. This records a **method failure**, not a counterexample to conditional determinant-value monotonicity or ordinary successive separation.

The direct complex-mode polynomial expansion in probe_nonunit_detvalue.py verifies conditional determinant-value polynomials at two real rows for integer p,h. A Gaussian mode α or β appears in both holomorphic and conjugate determinants, so its squared power expectation is obtained by matching the two independent circular phase exponents and using proper complex Gaussian Wick contractions on the residuals. At fixed g=|det A| the two squared radii are U+g,U with fair swapping, U~Exp(rate2), hence E[(U+g)^i U^j] is an explicit finite polynomial. This representation is independently controlled by the central independent B,Z case and the exact B=A zero-residual GIG moment recurrence.

430 ordinary SPD fixtures for (wide p,scalar h)=(2,1),(2,2),(2,3),(3,1),(3,2) gave no negative positive-g coefficient. Deliberately using much more anisotropic loads and a nearly rank-one SPD residual, the exact stress replay of 1020 fixtures found 114 with negative positive-g coefficients **but none with a positive real root of the derivative** (exact Sturm counts for all 114; derivative constant and leading signs positive). The other 906 have nonnegative derivative coefficients. Thus all 1450 finite fixtures have conditional-value monotonicity, but the simple nonnegative coefficient proof route is false for general nonunit wide exponents.

A small independent replay uses centered regression on A with
```math
L=\begin{pmatrix}1&0&0\\0&1/10&-1/5\end{pmatrix},\qquad
C=\begin{pmatrix}1&0&0\\0&1&99/100\\0&99/100&1\end{pmatrix}
```
where L's columns are B_1,B_2,Z and C is the residual row covariance (strictly SPD). For p=2,h=1, the exact conditional target moment is
```math
\frac{g^5+261g^4-26652g^3+4269846g^2+49122246g+84644646}{250000}.
```
The g³ coefficient is negative. Its derivative nevertheless is positive for every g>0: group g(1044g²−79956g+8539692), a positive quadratic with discriminant −29268791856, and add 5g⁴+49122246, dividing by 250000. The independent script verify_nonunit_negative_coefficient.py reproduces the polynomial from raw real Gaussian row Wick: condition on s=||A e_2||², use independent parallel standard normal in the other conditioning column and normal component g/√s; integrate exact GIG Laurent moments. That method does not reuse the complex phase coefficient engine.

A float-only numerical optimization to find actual negative derivatives allowed parameters to drift outside the intended SPD interior and into extreme scales; **discard those optima as evidence**. It produced no reliable negative derivative; the failure is an optimization-design issue. No further random widening is recommended. Focus on deriving an inequality for the conditional derivative (possibly from phase and Gaussian structure) or constructing a designed counterexample, rather than assuming a positive-coefficient polynomial.

Separately, first integrated separation for widths (2,2,1) at N=2 was directly probed in 9,600 finite covariance fixtures, across p,q,h tuples (2,2,1),(2,2,2),(2,2,4),(2,2,8),(2,3,2),(3,3,2), using two iid real row Wick moments. No negative sign was detected in the float reconnaissance; minima near 1 occurred near A independence. This is compatible with our new strict local separation theorem near independence and is not a proof of universal Q6.3.

At the nonunit saturation counterexample front, a scan of finite nonzero normal means in the strong-load/perfect-correlation projected test with N≥2p+3 for p=1,2,3,4; h=1,2,4,8,16,32,64 gave no negative sign in 11,200 floating quadratures. Stop treating that as evidence for full-Gram sufficiency: it tests only the projected model, not arbitrary loadings/residual correlation. The derived near-zero normal-mean score is rigorous and the actual saturated counterexample region already exceeds the previous unit result.

Finally, the new scalar-first arbitrary q/unit h proof suggests targeting h=2 arbitrary q. The exact second Laplace-tilt derivative was derived and evaluated on a bounded 40,000-point exploratory grid (after enforcing δ²≤η and excluding overflow); no reliable negative derivative. Write down a real-power inequality, not an ever larger scan. The strongest new results of this block lie in the analytic scalar-first theorem, integer rank-one decomposition and nonunit saturation obstruction. See respective notes for literature comparison with Wang Q6.2/Q6.3, Zhao and the known two-minor moment.
