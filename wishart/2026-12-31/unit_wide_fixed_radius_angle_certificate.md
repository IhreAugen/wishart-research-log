# Unit wide determinant: a stronger fixed-smaller-radius conditional comparison for integer scalar powers

2026-12-31 first Wishart block. Analytic reduction and exact finite-*exponent* certificates. This is an extension of the Dec 30 two-row GIG certificate, not a finite parameter grid and not a theorem for all exponents. It also identifies why pointwise spectral coupling is insufficient.

For N=r=k=2 and one unit wide target, all the previous determinant-value top-subset algebra can instead be organized by **fixing the smaller complex-mode squared radius U** before angle averaging. Let g=|det A|. In complex mode variables of a standard 2×2 real A, at fixed g the smaller squared radius U is Exp(rate 2), independently of g, and the larger radius is U+g. The angle determines the scalar-loading direction's squared norm s with
```math
s=g+2U+2\sqrt{U(U+g)}\cos\theta,\qquad
s'=\frac{s+g}{2(g+U)}>0
```
(up to measure-zero limiting cases). The trace of A^TA is 2g+4U. Both eigenvalues (√(U+g)±√U)^2 increase with g at fixed U. However pointwise-in-angle monotonicity of the projected target product is not guaranteed; averaging is essential.

Keep the Dec 30 top-subset notation: normal-aligned scalar loading norm² Z, w=Zs, M(w) the h-th noncentral χ²_2 moment, η=ρ². Normalize the derivatives of g² E_θ M, g² E_θ M', g² E_θ M'' by g to obtain A',B',C'. Let
```math
D_\eta=\partial_g E_\theta[(2g+4U-s)(M+2\eta M')].
```
For a general normal direction the scalar-parallel and perpendicular parts separate by angular symmetry. The perpendicular contribution is nondecreasing: it is proportional to the derivative of s(M+2ηM'), with s'>0 and M'+2ηM''>0 for h>0, from noncentral mixture differentiation. The potentially negative square-completion term scales with the squared normal component along the scalar direction. Thus suffice to check the same normal-aligned quadratic as before. Its determinant condition is
```math
A'D_\eta+4gZ\eta(A'C'-B'^2)\ge0.
```
A'>0 and the condition is affine in η. At η=0 it is positive from the nonnegative derivative of 2g+4U-s and s. Check η=1.

## Exact angular coefficients

Set q=Zg,t=ZU and μ_j=E_θ w^j. The independent circular phases give
```math
\mu_j=\sum_{i=0}^j\binom ji^2 (q+t)^i t^{j-i}
=\sum_{a=0}^j c_{j,a} q^a t^{j-a},\qquad
c_{j,a}=\frac{(2j-a)!}{a!(j-a)!^2}.
```
The last identity is Vandermonde. The normalized g² derivative on monomial w^j has coefficient (a+2)c_{j,a}. The other column's squared length derivative gives
```math
\partial_q[(2q+4t)\mu_j-\mu_{j+1}]
=\sum_{a=0}^j P_{j,a}q^a t^{j-a},\qquad
P_{j,a}=c_{j,a}\left(1+\frac{a^2}{2j-a}\right)
```
with P_{0,0}=1. This follows by inserting 2c_{j,a}+4c_{j,a+1}−c_{j+1,a+1}, then multiplying by a+1 (out-of-range terms are zero). In particular all coefficients are nonnegative.

For integer h≥1 write M(w)=∑ m_j w^j, m_j=2^{h-j} h! binom(h,j)/j!. Thus A',B',C' have coefficients (a+2)c_{j,a} times m_j, (j+1)m_{j+1}, (j+1)(j+2)m_{j+2}, respectively. D_1 has coefficients P_{j,a}(m_j+2(j+1)m_{j+1}). Compute exactly in the nonnegative variables q,t:
```math
A'D_1+4q(A'C'-B'^2).
```
All coefficients are strictly positive for **each integer h=1,…,64**, verified by exact integer polynomial convolution. For h=64 there are 8385 coefficients; 16 independent rational replays compare each complete A',B',C',D against direct angular sums/derivatives, not merely the sign. Unlike the Dec 30 GIG integral certificate through h=16 this controls each fixed U≥0 *before* its exponential average. There is still no induction over integer h nor all-real h proof. The lower mixed-minor subsets are Loewner-monotone by the previous noncentral unit-wide proof for arbitrary h; the fixed-U spectral path is coordinatewise increasing. This yields the determinant-value order for h=1,…,64 at two rows and therefore, via today's singleton-isolated paired QR with shifted wide determinant, for **all first widths r≥2**, arbitrary admissible target width and integer h≤64 (a nonnegative scalar shift via the integer binomial formula). The continuous h∈[0,9] range and h=0 remain as previously proved. No interval beyond 9 is inferred.

Why not omit the angle average? For h=1, M=2+w, M'=1, higher zero. The pointwise determinant criterion in variables k=g s'/s and l=g²/s is
```math
(2M+k w M')[(2-k)(M+2M')+(1+1/l)k w M']-4w(2M')^2 .
```
At fixed g=1, U→∞ and angle tending to the smaller eigenvalue direction, k→2, l→∞. With Z chosen so w=1/1000, its limit is (4+4w)2w−16w=8w(w−1)<0. By continuity, there are finite parameters with negative angle-resolved quadratic, even though the averaged h=1 theorem is valid. Thus the angle average truly repairs a stronger path condition. The negative fixture is not a violation of the determinant-conditioned expectation.

The coefficient identity also shows why a naive termwise domination fails for nonunit wide powers (see separate negative-coefficient note). A next proof would require a global convolution inequality or general angular integration-by-parts comparison rather than simply increasing the finite exponent cutoff again.

Literature: Haoming Wang, [arXiv:2611.40994v1](https://arxiv.org/html/2611.40994v1), Questions 6.2/6.3 and Lemmas 5.3/5.4, uses full Gram comparisons; Zhao, [arXiv:2612.13579v1](https://arxiv.org/html/2612.13579v1), Corollary 3.1 concerns covariance scaling. Neither implies the fixed-radius angular certificate. The angular representation is from our Dec 29/30 two-row determinant analysis; Vandermonde and Poisson moment formulas are classical. No priority claim.
