# A sharp infinite-divisibility criterion for the complementary determinant transform with signable upper precision

2026-12-31 third block. Independent follow-up to the positive determinant-transform theorem; analytic proof and exact finite replays, pending review.

## Statement

Let 0<R≤S be real strictly positive definite scalar residual covariances of arbitrary dimension (Loewner order). Suppose S^{-1} can be made an SPD M-matrix by a common diagonal signature matrix (only the upper covariance needs this property). Set K=S^{-1}, L=R^{-1}, using that signature if needed. Let A≥0 be diagonal and
```math
P(A)=\frac{\det(I+2RA)}{\det(I+2SA)}.
```
Then **P(A)^t is the Laplace transform of a probability measure for every t>0** if and only if
```math
|L_{ij}|\le |K_{ij}|\quad(i\ne j).
\qquad (1)
```
The diagonal inequality L_ii≥K_ii follows already from R≤S. No signable M-matrix hypothesis on L is required. This is a criterion for *infinite divisibility* of the complementary transform, not for positivity of P at exponent exactly one. Some P are positive but not infinitely divisible (including the marked determinantal and correlated two-target examples in the previous note).

Consequently this is another sufficient class for the new scalar-first higher-rank theorem: R=S−C^TC, rank C≤N−1 and, independently, sign coherence of Kb on each connected component of K ensure both transform conditions. This can handle multiple linked scalar residuals in a single connected component and a full-column-rank cross matrix C.

## Proof by loop differences and a sharp necessary mixed derivative

Write K=D−W, where D is positive diagonal, W nonnegative off-diagonal and symmetric, zero diagonal. Write L=E−U, with E positive diagonal, U real symmetric, zero diagonal, not necessarily nonnegative. Under (1) and E≥D on the diagonal, the nonnegative matrix E^{-1/2}|U|E^{-1/2} is dominated entrywise by D^{-1/2}WD^{-1/2}. The latter's spectral radius is <1 by SPD of K and Perron theory. Consequently all log determinant trace series below converge absolutely, uniformly for A≥0 using that same radius bound.

Using det(I+2RA)=det(L+2A)/det L,
```math
\log P(A)=\log\frac{\det K}{\det L}
 +\sum_i\log\frac{E_i+2a_i}{D_i+2a_i}
 +\sum_{m\ge1}\frac{\mathrm{tr}\left[((D+2A)^{-1}W)^m\right]
                  -\mathrm{tr}\left[((E+2A)^{-1}U)^m\right]}{m}.
\qquad (2)
```
The trace notation means the trace of the matrix power, not the power of the trace. Each diagonal logarithm in the sum is a positive finite-measure LT: the measure on the i-th axis has density
```math
\frac{e^{-D_i t/2}-e^{-E_i t/2}}{t}\,dt
```
for t>0. It is nonnegative and integrable near 0 and infinity.

Expand each difference of traces into ordered closed walks i_1,...,i_m, with i_{m+1}=i_1. The corresponding measure for the first trace walk is the push-forward under summing visit lengths by coordinate of the product density
```math
\prod_{r=1}^m W_{i_r i_{r+1}}\,(1/2)^m
                 \exp[-\frac12\sum_r D_{i_r} t_r] \prod_r dt_r.
```
The second trace uses U,E with the same visits. Each difference density is nonnegative, even if the second edge product is negative: |U_ij|≤W_ij, E_i≥D_i. Their push-forward is a positive finite measure. The sum over walks and m (weight 1/m) has finite total mass by the absolute trace-series bound at A=0. Therefore the entire nonconstant part on the right of (2) is the LT F(A) of a finite positive measure. Since P(0)=1, (2) gives P(A)^t=exp(t[F(A)−F(0)]), a compound-Poisson transform for any t>0.

Conversely, if P^t is a probability LT for each t>0, all mixed second derivatives in distinct coordinates at positive arguments are nonnegative. Divide ∂_i∂_j P^t by t P^t and let t↓0; this implies ∂_i∂_j log P≥0. Direct differentiation in (2) before expansion yields
```math
\partial_i\partial_j\log P
=4\left[(K+2A)^{-1}_{ij}{}^2-(L+2A)^{-1}_{ij}{}^2\right].
```
At A=a I with a→∞, the off-diagonal inverse entry is −K_ij/(4a²)+O(a^{-3}), and similarly for L. Thus nonnegativity forces |L_ij|≤|K_ij| for every i≠j. This necessity actually requires neither precision to be an M-matrix; the signable upper precision is used for sufficiency. This proves the equivalence.

## Examples, literature and scope

1. Take
```math
K=\begin{pmatrix}3&-1&-1/2\\-1&3&-1/3\\-1/2&-1/3&3\end{pmatrix},
\quad
L=\begin{pmatrix}6&1/2&-1/4\\1/2&6&-1/6\\-1/4&-1/6&6\end{pmatrix}.
```
K,L SPD; L−K strictly diagonally dominant with positive diagonal, so R=L^{-1}≤S=K^{-1}. All off-diagonal magnitudes decrease, but L cannot be signed into an M-matrix because its triangle edge-sign product is positive. Nevertheless P^t is a compound-Poisson LT for every t>0. This gives a genuinely correlated rank-three residual example for the scalar-first theorem at minimum k=N=4: choose C with C^TC=S−R (rank 3), append a zero wide residual row to C, choose b=S times an entrywise-positive vector, and arbitrary u.
2. The earlier two-scalar example S_12=1/5,G=I/4 (unit marginal S) has positive P by the exact bivariate criterion, although |L_12|>|K_12|. Hence it is **not** infinitely divisible, verified by a negative mixed derivative of log P at large finite A. This directly illustrates why our main Beta/Poisson proof must use P and not demand all fractional P^q positive.
3. A simple rank-one G at diagonal S similarly gives positive but non-ID P; this is the phenomenon emphasized by Ercan Remark 20.3, not a novel obstruction in the diagonal case.

The loop expansion is classical: Yves Le Jan, *Markov loops, determinants and Gaussian fields*, [arXiv:math/0612112](https://arxiv.org/abs/math/0612112), and *Markov paths, loops and fields*, [arXiv:0808.2303](https://arxiv.org/abs/0808.2303), occupation field / determinant identities; Nathalie Eisenbaum and Haya Kaspi, *A characterization of the infinitely divisible squared Gaussian processes*, [arXiv:math/0504166](https://arxiv.org/abs/math/0504166), characterizes ID of a single squared Gaussian process by a Green kernel up to scaling. Here the comparison is the **quotient** of two determinants, with signed second precision allowed, and a necessary mixed derivative giving an exact criterion under the upper sign assumption. Eren Ercan's 15 Dec manuscript (author-hosted [PDF §20](https://hexagonmath.org/pdf/2612.03811v1#page=69), not a verified matching arXiv identifier) deals with a diagonal upper covariance and positivity at integer powers; our ID criterion reproduces its warning about fractional powers there. No matching full quotient criterion found in a targeted source search; no absolute novelty claim. In the Wishart problem it is merely an additional method class, not the necessary-and-sufficient Q6.2 threshold.

The script verify_determinant_quotient_loop.py checks rational SPD and the signed triangle example, exact mixed log derivative at several A, and finite trace-series sums with explicit geometric remainder bounds. It also replays the earlier positive-but-not-ID examples; no stochastic approximation is needed for these signs.
