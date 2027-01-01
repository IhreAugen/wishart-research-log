# Why positive-measure thinning cannot be transferred verbatim to a full matrix target

2026-12-31 third block. A short rank-one-ray/atom argument closes a method-level question. It is not a negative result about Wishart Q6.2 itself.

## A general rank-one-ray test on the PSD cone

Let M be any random real positive semidefinite matrix of order l≥2, with Laplace transform L(A)=E exp(−tr(AM)), A⪰0. For any unit v, dominated convergence gives
```math
\lim_{t\to\infty}L(tvv^T)=\Pr(Mv=0).
```
A nonzero PSD matrix has a proper nullspace; its intersection with the unit sphere has Haar measure zero. Fubini therefore shows
```math
\Pr(Mv=0)=\Pr(M=0)
\quad\text{for almost every unit }v.
\qquad (1)
```
If the proposed rank-one-ray limit is a continuous function of v, it must be constant for every v and equal the **full-ray** limit of L(tI). This needs no rotation invariance of the law. It is stronger than testing one fixed matrix diagonal.

## 1. Complementary determinant quotient

Let 0<R≤S be strictly positive definite l×l covariances, and α>0. Consider
```math
P(A)=\left[\frac{\det(I+2RA)}{\det(I+2SA)}\right]^\alpha,
\qquad A\succeq0 .
```
The rank-one determinant lemma gives the continuous ray limit
```math
\lim_{t\to\infty}P(tvv^T)
=\left(\frac{v^TRv}{v^TSv}\right)^\alpha .
```
By (1) it would have to be constant, hence R=cS with c∈(0,1]. The full-ray limit is c^{lα}, whereas the rank-one limit is c^α. They are equal only for c=1, since l≥2 and α>0. Thus the only strictly positive definite case where P is a probability Laplace transform on the **whole PSD cone** is R=S (unit transform, mass at zero).

The same argument permits semidefinite R⪰0: if R is singular and nonzero the rank-one ratio cannot be constant, so it also fails; R=0 is the only other possibility, where positivity reduces to the ordinary central Wishart shape admissibility for det(I+2SA)^{−α} (in particular α=1 is the two-real-row law).

This is a sharp obstruction to replacing the *diagonal* scalar norm-vector target in the previous higher-rank Beta/Poisson proof by an entire k≥2 target Gram. Even when the diagonal restriction of P is a positive marked determinantal law or is infinitely divisible, it cannot extend to a positive PSD-matrix measure for 0<R<S. In particular, the positive derivative convolution in that proof cannot be reused unchanged.

## 2. Zero-central-shape noncentral factor: general atom argument

For S≻0 and noncentrality W⪰0, consider the proposed zero-central-shape factor
```math
L(A)=\exp\{-\mathrm{tr}[W A(I+2SA)^{-1}]\}.
```
The rank-one-ray limit is exp[−v^TWv/(2v^TSv)]. By (1) this forces W=cS, c≥0. The full-ray limit then is exp(−lc/2) and a rank-one ray exp(−c/2), which agree only at c=0. Hence no nonzero noncentrality is possible. This recovers the zero-shape case of the known noncentral Wishart rank obstruction, and extends the previous Dec 27 simple two-dimensional off-diagonal contradiction to every noncentrality rank. It does not claim new existence theory for noncentral Wishart.

## Methodological conclusion

The proof target for arbitrary two nonunit wide blocks must retain a nonzero matrix central shape, exploit a smaller family of readout transforms (e.g. scalar determinant/radial integration), or obtain positivity by a different mean comparison. Do not search for a universal positive full-matrix law for either raw factor above; both have rigorous no-go results. The higher-rank positive determinant transform theorem is deliberately a scalar-norm-vector comparison, not full matrix measure divisibility.

Source comparison: Eren Ercan, manuscript dated 15 Dec 2026, §20 Theorem 20.1 and Eq. (149) [PDF](https://hexagonmath.org/pdf/2612.03811v1#page=69), gives complementary transforms on **diagonal tests** and does not assert positivity on the PSD cone. Gérard Letac and Hélène Massam [arXiv:1108.2849](https://arxiv.org/abs/1108.2849), and Piotr Graczyk, Jacek Małecki and Eberhard Mayerhofer [arXiv:1607.00206](https://arxiv.org/abs/1607.00206), give the noncentral Wishart existence/rank conditions; the zero-shape failure here is a short independent elementary reproof. The general quotient atom argument is a separate internal method obstruction; no absolute priority claim. Compare the [Dec 27 limitation](../2026-12-27/elementary_theorem.md) and the [multiscalar positive transform proof](multiscalar_higher_rank_positive_determinant_transform.md). This excludes only one proof route, not an actual determinant-product inequality.

## A crucial qualification: retain the central determinant factor

The no-go applies to the **quotient alone**. When N≥l, the product with a central Wishart LT is in fact positive for every 0<R≤S. Whiten S and diagonalize its residual contraction R'=S^{-1/2}RS^{-1/2}=diag(r_i) (rotating the full matrix test accordingly). Write H=I+2A' in this basis. Then
```math
\frac{\det(I+2R'A')}{\det H}\det H^{-N/2}
=\det H^{-N/2}\sum_{I\subseteq[l]}
 \prod_{i\notin I}r_i\prod_{i\in I}(1-r_i)
 \det[(H^{-1})_{II}].
```
The identity is the row expansion of det(R'+(I−R')H^{-1}). Under the central standard Wishart with N rows tilted by exp(−tr(A'G)), the scale becomes H^{-1}; the normalized expected principal minor I is det[(H^{-1})_{II}], by the central Bartlett determinant moment. Thus each term times det H^{-N/2} is the transform of a genuine central Gram law weighted by a unit principal minor, normalized. The nonnegative coefficients sum to one. No singular-full-Gram density is needed when N≥l.

This elementary compensation explains a viable strategy: never isolate the impossible quotient as its own matrix jump law; look for a genuine weighted Gaussian transform for the entire increment. The subsequent [zero-complement-loading cofactor proof](matrix_complement_unloaded_cofactor_measure.md) realizes this strategy even with positive noninteger active determinant powers, using an extra row-complement factor to adjust the noncentral moment's shape. Classical principal-minor moments are not new; the point is the method distinction and the actual weighted measure construction.
