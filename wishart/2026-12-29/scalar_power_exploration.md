# Follow-up obstruction: scalar powers beyond one (not yet a proof)

> **Later result on the same date:** See [the full unit-wide-target theorem](full_unit_wide_target.md) for arbitrary positive real first and scalar exponents, including saturated rows. The restricted results below and the failed stronger criteria are retained as derivation history.

2026-12-29, block 1 final bounded attempt. We have a wide-first theorem for arbitrary first determinant exponent and two unit target powers (r,k,1). The next question is arbitrary scalar exponent h>0, even with the two wide determinants both at unit power. This is a new question, not covered by the proof of the moment with h=1.

At first tilt exponent alpha=1 (d=2), normalize the scalar marginal variance to A and write rho=C_scalar/A. Put u=(1+2As)^(-1). The target scalar Laplace transform after first tilt is
```math
F_2(s)=u^{N/2}[\rho+(1-\rho)u].
```
The target unit determinant M_d(s) is a mixed determinant polynomial in the covariance pair B0(s),C0(s) computed by the general unit-target proof. In the scalar-conditioning formulation, both wide determinants are unit powers and their Gram determinants are quadratic in a mean row. The conditional product given R=||scalar||^2 is therefore a polynomial of degree at most two in R. Accordingly the difference of the scalar Laplace measures after normalized first determinant tilt and without tilt is
```math
u^{N/2}(g_0+g_1u+g_2u^2).
```
The coefficients can be exactly interpolated at three rational nodes and checked at a fourth. This is not necessarily a positive gamma-mixture transform. A sufficient but not necessary condition for positive moments of every increasing scalar test would be g2>=0, g1+g2>=0, and g0+g1+g2>=0, by the stochastic ordering of gamma shapes. It fails in a simple explicit centered SPD residual and PSD loading:
```math
C=\begin{pmatrix}901/100&0&3\\0&1/100&0\\3&0&101/100\end{pmatrix},
\quad K=\begin{pmatrix}1&0&-1\\0&1&0\\-1&0&1\end{pmatrix},
\quad N=r=k=2.
```
The exact coefficients are
```math
(g_0,g_1,g_2)=(64481201/2020050,-31918999/2020050,481600/40401).
```
Thus g1+g2<0. This does **not** disprove the desired separation. For arbitrary h>0 the actual scalar power moment difference, divided by the untilted scalar gamma h-th moment, is
```math
g_0+g_1\frac{z+h}{z}+g_2\frac{(z+h)(z+h+1)}{z(z+1)},\qquad z=N/2.
```
It is a quadratic in h. We tested 54 preselected opposing rank-one residual / loading configurations at widths 2,3, plus 160 frozen random oriented configurations. All 214 have a positive quadratic on h>=0 according to exact minimization; 32 fail the stronger cumulative coefficient test. The smallest ratio of minimum to value at h=0 among these is 4778738580971/6766480457100 (minimum at h=1409873/134260). This is a finite falsification experiment, no universal statement. Avoid blind larger screens; derive a discriminant/vertex lower bound through the exact conditional polynomial or find a counterexample with h>1. A negative coefficient at one gamma shape or a negative conditional derivative is not a negative power moment.

Replay `python explore_scalar_power.py` for exact rational interpolation and quadratic tests. Literature: Wang Q6.3 (arXiv:2611.40994v1) separates prescribed universal order from pointwise condition (Q6.2). The earlier Dec 14 equal-width scalar-first obstruction persists for arbitrary powers, hence proving the wide-first order with arbitrary scalar powers would genuinely extend the equal-width low-row Q6.3 subfamily. Zhao arXiv:2612.13579v1 Corollary 3.1 gives different cross-covariance interpolation thresholds. Not a claim of solving this missing power range.
