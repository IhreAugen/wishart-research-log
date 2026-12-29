# The spare-row conditional threshold is sharp in every conditioning width (many scalar targets)
29 December 2026, second-block extension. A new exact negative result complementary to the positive wide-first Q6.3 theorem of the first block.

**Theorem (worst-case sharpness).** Fix any integer r>=2. There is a finite collection of scalar target blocks, with all positive target powers equal to one, and a strictly positive definite full row covariance, for which the conditional product moment given a first block of width r is not Loewner-nondecreasing at the smallest admissible row count N=r. For the corresponding prescribed widths and exponents the exact universal row threshold for Question 6.2 is r+1 (the positive spare-row theorem handles arbitrary scalar counts/powers at r+1). The required number of scalar targets may grow with r. With auxiliary nonunit powers, the translated version in Section 5 needs only r+1 scalar targets (the first proof below uses 2r-1). This does NOT assert failure for every fixed number of scalar blocks or every prescribed power tuple at N=r. In contrast, today's first-block theorem shows that Q6.3 at N=r always works by the width-first order for one wide block and all scalar targets.

## 1. Two-dimensional seed and mean increment

Start with the exact common-noise two-real-row example from 28 December. For G=(G1,G2) standard, put the three target means in the columns of
```math
M(s)=\begin{pmatrix}1&-1&0\\\sqrt{s}/2&\sqrt{s}/2&-\sqrt{s}\end{pmatrix}.
```
With shared G in the residual, the expectation of the product of the three squared lengths is
```math
F(s)=50-2s+13s^2/8+s^3/16.
```
It strictly decreases between s0=1/100 and s1=1 (difference -4682601/16000000, verify via direct substitution; only the negative sign is needed). Changing s represents a PSD rank-one update of the mean Gram. At strictly positive s0,s1 both conditioning Gram matrices below will be PD. The original 28 December proof already constructs a SPD residual perturbation at r=2; here using the singular common-noise seed makes the higher-dimensional argument transparent.

## 2. Auxiliary determinant-free scalar tilt isolates two row directions

Let r>=3, common residual G~N(0,I_r), and d=r-2. Introduce two auxiliary scalar targets for each additional row direction i=3,...,r, means +L e_i and -L e_i, both powers b=c L². Choose 0<c<1/(4d). Divide their product by L^(4b) for each pair; this normalization is independent of s. The total auxiliary weight is
```math
W_{c,L}(G)=\prod_{i=3}^r\left[(1+\|G\|^2/L^2)^2-4G_i^2/L^2\right]^{cL^2}.
```
It is nonnegative and, as L tends to infinity at fixed c, converges pointwise to
```math
W_c(G)=\exp\{2cd\|G\|^2-4c\sum_{i=3}^rG_i^2\}.
```
Uniform domination follows from (1+u/L²)^(2cL²)<=exp(2cu) for each pair, so W_c,L<=exp(2cd||G||²). Since 2cd<1/2, multiplication by any fixed polynomial in G is Gaussian integrable. Thus normalized expectations of the first three product factors converge by dominated convergence. The limiting law after normalization is a centered Gaussian with two planar variances
```math
\sigma^2=(1-4cd)^{-1}
```
and r-2 perpendicular variances tau²=(1-4c(d-2))^{-1}. As c approaches 1/(4d) from below, sigma² grows without bound while tau² approaches d/2, including d=1. Hence G/sigma converges in all finite moments to a standard two-dimensional Gaussian with zeros in the remaining directions. Multiply the main three mean columns M(s) by sigma and embed them in the first two rows of dimension r. The normalized main three-target product divided by sigma^6 then converges, as c goes to the threshold after the L limit, exactly to F(s). Its difference between s1 and s0 is strictly negative. Choose c below threshold sufficiently close, then finite L sufficiently large. This is a sequential limiting argument with fixed finite parameters at the final perturbation step, not an interchange of nonuniform limits.

## 3. Actual SPD covariance and all unit powers

At the selected finite c,L, the conditional product moment difference is strictly negative for the shared residual covariance J of all the scalar columns. The full conditional target covariance C_eps=J+eps I is strictly positive definite for eps>0. Couple it as each target residual G+sqrt(eps) E_j with independent Gaussian E_j. Since all mean parameters and powers are now finite, joint Gaussian polynomial growth bounds and dominated convergence preserve the negative difference for sufficiently small eps. Thus the counterexample can use SPD residual covariance, not just its boundary.

Realize the means by regression on a first standard r-column block, with conditioning Gram S(s)=diag(1,s,1,...,1). Choose its loading matrix so that the first two rows give the three mean columns above with row-2 coefficient sigma*(1/2,1/2,-1); the auxiliary columns load only the corresponding extra row with +/- L. Then S(s0),S(s1) are strictly PD, S(s1)-S(s0) PSD, and full covariance with first block I_r, cross loading L_reg, target marginal C_eps+L_reg^T L_reg is SPD by the Schur complement. Hence this is an actual failure of Q6.2, not a covariance-degenerate model or an impossible mean Gram. Continuity gives nearby pairs with the same strict reversal and strictly positive definite difference (perturb the upper Gram by a sufficiently small positive multiple of the identity). The Gram law has a positive density on the SPD cone, so a full-measure version cannot avoid such pairs; thus no Loewner-nondecreasing version repairs the failure.

For unit powers throughout, take b=floor(cL²) as a positive integer (the same limit and domination hold), and replace each auxiliary factor of power b by b identical mean-position copies with unit powers, common residual G at the limiting singular covariance. Then perturb the enlarged residual J by eps times its identity, giving each scalar copy independent small Gaussian noise. For the fixed finite number of copies the same continuity argument works. This yields a legitimate SPD family with 3+2(r-2)b scalar targets, each exponent exactly one. The number is not claimed minimal.

## 4. Exact small-dimensional explicit SPD examples

The limiting proof applies to every width r, but moderate finite constructions can also be exactly checked. Use common residual G dimension N and independent variance eps noises per target. With all replicated auxiliary unit powers, condition on G: each conditional mean of squared target norm is ||G+mu||²+N eps. For auxiliary mean scale L the pair polynomial is [(T+L²)²-4L² W_i]^b, where T=||G||²+N eps, W_i=G_i². For the three main means scaled by sqrt(ell), averaging their only planar dependence over the first two row directions, with X=G1²+G2², gives
```math
F_s(T,X)=(T+\ell(1+s/4))^2(T+\ell s)
+2\ell X[(-1+s/4)(T+\ell s)-s(T+\ell(1+s/4))].
```
Its nonconstant coefficients in s are
```math
s\,\ell[\ell^2+\ell(5T/2-4X)+3T(T-X)/2]
+s^2[\ell^3/2+9\ell^2 T/16]+s^3\ell^3/16.
```
The auxiliary weight is a polynomial in independent chi-square variables X~chi²_2, W_i~chi²_1, so all expectation comparisons are exact rational numbers.

**N=r=3**, mean multiplier sqrt(ell)=27/10, L=5/2, b=4 copies per sign (11 scalar targets total), eps=1/1000. S0=diag(1,1/400,1), S1=diag(1,1/100,1). Divide the conditional product moment difference by the unchanged positive E(auxiliary product), giving exactly
```math
-38835338803875706137300923204475753797697657291/
93529216302174760801979835082943488000000000000 <0
```
(about -0.41522147). This is a strictly PD full residual example with every target exponent one. The two-row seed is recovered by dropping all auxiliary factors in the limiting construction. The direct polynomial integration in [verify_auxiliary_spd.py](../../reproduce/2026-12-29-minimal-rows/block2/verify_auxiliary_spd.py) independently matches the angular chi-square computation in [verify_auxiliary_general_spd.py](../../reproduce/2026-12-29-minimal-rows/block2/verify_auxiliary_general_spd.py). A 5-target version with two exponent-four auxiliaries also gives negative exact difference at eps=1/1000. The existence proof does not depend on these parameter searches.

## Literature and research calibration

Haoming Wang, *A subharmonicity principle with applications to product inequalities*, arXiv:2611.40994v1, Questions 6.2/6.3 and Lemmas 5.3–5.4. The positive r+1 bound for all scalar targets is the earlier specialized spare-row use of his circular subharmonicity argument. Wang gives a one-real-row three-scalar obstruction and a generic sufficient count total width minus one. The 28 December project result gave a two-row width-two conditioning obstruction with three unit scalar targets. The present construction removes the special width-two limitation, showing sharpness of the spare-row bound in every conditioning width when enough scalar targets are allowed. This is a worst-case threshold across prescribed scalar target counts and unit powers, not the minimum target count. Zhao, arXiv:2612.13579v1, grouped interpolation is a different question. Today's one-wide Q6.3 theorem means all these higher-rank conditional failures coexist with universal weighted first separation, even at the same covariance. This sharply distinguishes the two questions; no assertion of failure of ordinary WPI, or priority from literature searches.

## 5. Sharper reduction: just r+1 scalar targets if the auxiliary powers are allowed to vary

We can halve the auxiliary count using a translated saddle, without changing the proof's rigor. This sharpens the count 2r-1 in the initial theorem to **r+1**. Put d=r-2, fix 0<c<1/(2d), take a large L and auxiliary power b=cL², and set the deterministic shift z0=2cL sum_{i=3}^r e_i. Write Z=G-z0 instead of G. Give the three main target columns means sigma M(s)-z0, with the same planar M(s) as above, and give each of the d auxiliary target columns the single mean L e_i-z0. When G standard common residual, Gaussian density in Z is proportional to exp(-||Z||²/2-z0·Z). Divide each auxiliary factor by L^(2b); the corrected weight with respect to standard Gaussian density in Z is
```math
W'_{c,L}(Z)=e^{-2cL\sum_{i=3}^r Z_i}
\prod_{i=3}^r (1+2 Z_i/L+\|Z\|^2/L^2)^{cL^2}.
```
The entire linear contribution cancels exactly, so the pointwise limit is
```math
\exp(cd\|Z\|^2-2c\sum_{i=3}^r Z_i^2).
```
Moreover log(1+x)<=x for x>-1 yields the global bound W'<=exp(cd||Z||²), including zeros by continuity, integrable against any fixed Gaussian polynomial because cd<1/2. Normalize and use dominated convergence as before. The limiting planar variance is sigma²=(1-2cd)^(-1), perpendicular variance tau²=(1-2c(d-2))^(-1). Let c approach 1/(2d) from below: after planar scaling by sigma the perpendicular fluctuations vanish and the same two-dimensional conditional difference tends strictly negative. Fixed finite c,L and then small positive residual independent noise give SPD. Thus for each N=r>=3 the required m=r+1 scalar targets with specified positive powers exist; N=2 uses the seed.

For all-unit replication choose a finite integer b and impose c=b/L² exactly (or take a sequence b=floor(c_fixed L²), c=b/L², always defining z0 from b/L so the linear cancellation remains exact). Each of the d auxiliary factors becomes b distinct scalar target copies. Hence all-unit construction can also use this variant, although the paired construction supplies smaller explicit examples at r=3,4. If m<=r-1 scalar targets are prescribed, the target mean-Gram rank is at most m, and maximal rank-one subtraction leaves at most m-1 fixed rows, so N=r>=m+1 already proves Q6.2 by the two-real-row spare-row argument (same as Dec27 for two scalar targets, regardless of conditioning width). This brackets the minimal scalar target count for worst prescribed powers at saturated r between r and r+1. m=r with arbitrary powers is not settled; m=r+1 is an actual sufficient count for failure.

**Explicit N=3, only four scalar targets:** L=10, b=40, z0=8 e3, main planar multiplier 12/5, and S0=diag(1,1/400,1), S1=diag(1,1/100,1). The single auxiliary mean is 2 e3 and exponent forty; the three main means have shift -8 e3 and unit powers. Use common residual plus eps=1/1000 independent noise, i.e. C=J4+eps I. Exact normalized difference (divide by positive unchanged expected auxiliary power) is about -0.1924972202. Source [translated_auxiliary_exact.py](../../reproduce/2026-12-29-minimal-rows/block2/translated_auxiliary_exact.py) computes the full rational value by binomial expansion of the shifted normal and noncentral integer chi-square moments; see JSON for exact numerator and denominator. The same example with eps=.01 remains negative (-0.0787611456), so not merely a numerical perturbation. The earliest small-parameter derivative-only fixture L=9,b=28 did have a negative infinitesimal derivative at its optimal ell, but our convenient rational multiplier / finite interval gave a positive difference; retained rather than presenting it as a finite counterexample.

**Explicit N=4 all-unit version of the paired construction:** N=r=4, b=7 copies per sign for each of two auxiliary rows, 31 scalar target blocks, L=23/5, ell=(22/5)^2, eps=1/1000 and S0,S1 analogous. Exact normalized difference -0.7487352750 (eps=.01 gives -0.0242467928). Verify via [verify_auxiliary_general_spd.py](../../reproduce/2026-12-29-minimal-rows/block2/verify_auxiliary_general_spd.py), exact rational values in JSON. At N=3 the same angular-gamma code independently reproduces the direct polynomial integration value. These exact positive-definite examples supplement the all-r existence proof.

Calibration: the limiting construction was inspired by seeking a counterexample to conditional monotonicity, not by optimizing a numeric lower bound. The mechanism is anisotropic tilt of the otherwise centered shared residual, which explains why positive scalar powers can force the effective number of active row directions down to two even in larger conditioning dimension. The translation ensures global Gaussian domination, so the sharpened result does not rely on uncontrolled large-power asymptotics. No claim that arbitrary scalar target count r is already resolved.

A quantitative choice for the first Gaussian limit makes the all-r sign transparent. Write d=r-2 and set delta=tau²/sigma²=1/(100d); in the translated construction choose c=(1-delta)/(2[d-delta(d-2)]), which lies below 1/(2d). Scale by sigma and put T=X+delta W, X~chi²_2,W~chi²_d independent. In the displayed planar averaged formula with ell=1 the coefficient of s is -2+11d delta/2+3d(d+2)delta²/2 <= -1.94455, of s² equals 13/8+9d delta/16=1.630625, and of s³ remains 1/16. Therefore the limiting difference between s0=.01 and s1=1 is strictly less than -0.23, uniformly in d>=1. Now only finite-L dominated convergence and the finite-parameter SPD perturbation are needed. No universal finite-L size or epsilon is asserted; the explicit N=3/4 fixtures already give concrete rational SPD checks.
