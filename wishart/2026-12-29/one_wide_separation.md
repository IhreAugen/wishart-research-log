# A sharp successive-separation theorem for one wide block and arbitrarily many scalar blocks

2026-12-29, autonomous exploratory proof. Internal mathematical and independent computational checks; no priority or human-review claim.

## Statement (Gaussian determinant tilt with affine scalar targets)

Let $`A\in\mathbb R^{N\times r}`$ have independent standard real Gaussian entries, $`N\ge\max(r,2)`$, and $`D=\det(A^TA)`$. Let $`s\ge1`$ be arbitrary, $`\ell_j\in\mathbb R^r`$, $`e_j\in\mathbb R^N`$, $`c_j\ge0`$, $`p_j>0`$. Define
```math
H(A)=\prod_{j=1}^s(c_j+\|A\ell_j+e_j\|^2)^{p_j}.
```
For every nonnegative nondecreasing measurable $`f`$ on $`[0,\infty)`$ for which both expectations are finite,
```math
\mathbb E[f(D)H(A)]\ge\mathbb E[f(D)]\mathbb E[H(A)].\qquad (1)
```
All integrals of H are finite by polynomial growth. It suffices first to prove (1) for bounded $`f`$; truncation and monotone convergence handle the rest. If no target factor vanishes identically, $`f`$ is strictly increasing on $`(0,\infty)`$, and at least one loading $`\ell_j\ne0`$, the inequality is strict (under finiteness). In the centered Wishart regression application the latter nonvanishing is almost sure for strictly positive definite residual covariance. If all loadings vanish, equality holds.

The important point is that $`H`$ may include arbitrary *fixed noncentral offsets* and nonnegative constants. This makes the proof stable under conditional projection of columns. It does **not** say that the conditional moment given the entire first-block Gram matrix is Loewner-nondecreasing.

## Elementary radial lemma

In dimension $`d\ge2`$, for fixed $`b\ge0`$, $`v\in\mathbb R^d`$, real $`a`$, and $`\varepsilon>0`$, the function $`\log(b+\varepsilon+\|a x+v\|^2)`$ is subharmonic in $`x\in\mathbb R^d`$: when $`a\ne0`$, its Laplacian is
```math
\frac{2a^2[d(b+\varepsilon)+(d-2)\|a x+v\|^2]}{(b+\varepsilon+\|a x+v\|^2)^2}\ge0.
```
Thus the product of positive powers of these factors is subharmonic (it is the exponential of a sum of subharmonic logarithms). Its normalized spherical average is nondecreasing in the radius, by the divergence theorem or sub-mean property. Letting $`\varepsilon\downarrow0`$ gives the same statement for $`b=0`$. The same proof in dimension two works for complex affine maps $`az+v`$ with complex $`a,v`$: the real-linear map is a similarity. For a nonzero loading and nonidentically zero product the radial mean is strictly increasing at positive radii. Indeed, away from finitely many zeros in $`d=2`$ (or isolated zeros in $`d>2`$), either the sum of log Laplacians is positive, or all varying terms are log norms of shifted complex similarities with zero additive constants. In the latter case the complex logarithmic derivative of any local holomorphic branch of the product whose modulus squared is the integrand is a rational function with positive sum of the finite residues and cannot vanish identically. Therefore the Laplacian of the product is positive on an open subset of every nonempty ball. The strict claim also follows by regular subharmonicity off these zeros and the divergence theorem; no differentiability at a zero is needed.

## Base case r=1, N>=2

Conditioning on the radius $`R=\|A\|`$, the direction is uniform independently. The radial lemma makes $`\mathbb E[H\mid R]`$ nondecreasing, strictly if any loading is nonzero and the product is not identically zero. Since $`D=R^2`$, the independent-copy covariance formula proves (1) for every nondecreasing $`f`$.

## Critical base: r=N=2

Write the columns of $`A`$ as complex numbers $`z_1=A_{11}+iA_{21}, z_2=A_{12}+iA_{22}`$. Introduce
```math
w_+=(z_1+i z_2)/\sqrt2,\qquad w_-=(z_1-i z_2)/\sqrt2.
```
This unitary change of an isotropic pair of circular complex Gaussians gives independent standard circular Gaussians (each real component has variance one). The following is the key determinant identity, including its factors of two:
```math
\det A=\mathrm{Im}(\bar z_1z_2)=\frac{|w_-|^2-|w_+|^2}{2},
\quad D=(V-U)^2,\quad U=|w_+|^2/2,\ V=|w_-|^2/2.
```
Here $`U,V`$ are independent unit-rate exponentials. With $`T=\min(U,V)`$, $`G=|U-V|`$, and $`J=\mathbf{1}_{U>V}`$, the density on each ordering chamber is $`e^{-2T-G}`$. Hence $`T\sim\mathrm{Exp}(2), G\sim\mathrm{Exp}(1), J\sim\mathrm{Bernoulli}(1/2)`$ are independent, and the two phases are independent uniform angles independent of all three. The determinant variable is $`D=G^2`$. A power tilt $`D^\alpha`$ merely changes $`G`$ to $`\mathrm{Gamma}(1+2\alpha,1)`$; there is no tilt of $`T,J`$, or phases. For general $`f`$, we need only ordinary covariance in $`G`$.

For each scalar target, the complexified affine column is
```math
\frac{\ell_{1j}-i\ell_{2j}}{\sqrt2}w_+
+\frac{\ell_{1j}+i\ell_{2j}}{\sqrt2}w_-+e_{1j}+i e_{2j}.
```
For fixed $`T,J`$ and the phase of the smaller variable, increasing $`G`$ increases only the radius of the larger variable from $`\sqrt{2(T+G)}`$. The conditional average over its own phase is nondecreasing by the complex radial lemma, regardless of the other phase or the arbitrary offsets. Averaging gives a nondecreasing version of $`h(G)=\mathbb E[H\mid G]`$. If a real loading is nonzero both corresponding complex coefficients are nonzero, so strictness holds in either ordering chamber unless an identically zero factor kills the product. The independent-copy covariance formula for $`f(G^2),h(G)`$ proves (1).

This is a **determinant-value** comparison, not a Loewner comparison on the full mean Gram. It supplies the one-dimensional order that survives the known two-row three-target counterexample.

## Induction in r

For $`r\ge2`$ other than $`N=r=2`$, write $`A=[a,A_2]`$ and condition on $`a\ne0`$. Let $`u=a/\|a\|, R=\|a\|^2`$, and choose an orthonormal isometry $`Q:\mathbb R^{N-1}\to u^\perp`$. A measurable choice suffices. Put $`A_2=u b^T+Q B`$. Conditional on $`a`$, the vector $`b\in\mathbb R^{r-1}`$ and the $`(N-1)\times(r-1)`$ standard Gaussian matrix $`B`$ are independent and have laws independent of $`a`$. Schur complement gives
```math
D=R D_B,\qquad D_B=\det(B^TB).
```
Split $`\ell_j=(\ell_{1j},\widehat\ell_j)`$. Conditional on $`a,b`$, the target factor is exactly
```math
c'_j+\|B\widehat\ell_j+Q^T e_j\|^2,
\quad c'_j=c_j+(\ell_{1j}\sqrt R+b^T\widehat\ell_j+u^T e_j)^2\ge0.
```
Since $`N-1\ge\max(r-1,2)`$, apply the induction hypothesis to $`B`$, the deterministic offsets and constants above, and the nondecreasing function $`x\mapsto f(Rx)`$. Integrating out $`b`$,
```math
\mathbb E[f(D)H\mid a]\ge g(R)\mathbb E[H\mid a],\qquad
g(R)=\mathbb E_B[f(R D_B)].
```
Now $`g`$ is nondecreasing. Crucially the expectation on the right is **untilted**, so in the original Gaussian model $`A_2`$ is independent of $`a`$. Fix $`A_2`$, and apply the radial lemma in dimension $`N`$ to the shifts $`e_j+A_2\widehat\ell_j`$, then average over $`A_2`$. It follows that $`\mathbb E[H\mid R]`$ is nondecreasing. Integrating and using the independent-copy covariance identity yields
```math
\mathbb E[f(D)H]\ge\mathbb E[g(R)H]\ge\mathbb E[g(R)]\mathbb E[H]
=\mathbb E[f(D)]\mathbb E[H].
```
For strictness with strictly increasing test function, one may first permute the first block's columns so some loading has nonzero first coordinate. Then the final radial comparison is strict; $`D_B>0`$ almost surely, so $`g`$ is strictly increasing for strictly increasing $`f`$. Bounded $`f`$ and continuity away from the probability-zero rank-deficient set give all conditional integrals; truncation handles arbitrary nonnegative $`f`$. This proves (1) in every stated dimension. In particular it is valid for saturated odd widths as well as even widths.

## Consequence for Wang Q6.3 (all admissible rows, one nonscalar block)

Take a real centered Gaussian row with strictly positive definite covariance partitioned into a first block of width $`r\ge2`$ and any number $`s\ge1`$ of scalar blocks. Whiten the first block so its $`N\times r`$ sample matrix is standard $`A`$, and regress each scalar column $`X_j=A\ell_j+E_j`$, where the jointly Gaussian residual columns $`E_j`$ are independent of $`A`$ (arbitrary correlations between residual columns allowed). Condition on the entire residual matrix, set $`c_j=0,e_j=E_j`$, and use (1); the marginal determinant scale before whitening is a constant positive factor. For every $`N\ge r`$ and **every positive real exponent**, the first separation holds:
```math
\mathbb E[D^\alpha\prod_{j=1}^s\|X_j\|^{2p_j}]
\ge\mathbb E[D^\alpha]\mathbb E[\prod_{j=1}^s\|X_j\|^{2p_j}].
```
Equality for positive powers is equivalent to vanishing cross covariance between the wide block and all targets. The residual covariance is positive definite, so no scalar factor is identically zero almost surely. After removing the wide block, the remaining scalar marginal retains the same Gaussian row count $`N\ge2`$. Applying the $`r=1`$ base once for each remaining scalar, without requiring any covariances to change, proves **all successive inequalities in the single covariance-independent order that puts the wide block first**. Because Wang Q6.3 restricts to nondegenerate rows $`N\ge\max_j p_j^{\rm width}=r`$, the full set of admissible integer counts is exactly all $`N\ge r`$. This answers that family of Q6.3, not merely the first inequality, and does not resolve multiple wide blocks.

For one scalar block as conditioner and arbitrary number of scalar targets, the base already applies for $`N\ge2`$. In the all-scalar family the previously established one-row obstruction must be considered separately for at least three factors; for two factors the ordinary two-block comparison covers one row.

## Recalled December 28 result: a uniform conditional threshold for scalar targets

This is the same spare-row argument already recorded in the December 28 counterexample note, not a new theorem today. For a conditioner of width $`r`$ and an arbitrary number of scalar targets, $`N\ge r+1`$ suffices for the Loewner conditional comparison at every positive real target power. For $`S\succ0`$ and direction $`v\ne0`$, set $`t_0=(v^TS^{-1}v)^{-1}>0`$. The PSD matrix $`S-t_0vv^T`$ has rank $`r-1`$. Represent the corresponding mean Gram of the conditioning columns by $`r-1`$ fixed real rows and one variable row $`\sqrt{t_0+t}v^T`$, plus a zero row (available because $`N\ge r+1`$). Regress the targets and condition on the fixed rows' Gaussian noise. The remaining variable row and the zero row constitute one circular complex Gaussian row. The product of scalar target powers is a product of $`(c_j+|g_j+z(v^TL)_j|^2)^{p_j}`$ with $`c_j\ge0`$. Its expectation over circular Gaussian noise is radial and subharmonic in $`z\in\mathbb C`$, by the radial lemma and rotation invariance; hence increases with $`|z|=\sqrt{t_0+t}`$. This proves every rank-one PSD increment; spectral decomposition of a PSD increment and continuity give the full Loewner comparison. This is Wang's circular mechanism applied to two *real* spare/variable rows, not a new potential-theoretic principle. At $`N=r=2`$ with three unit scalar powers, the existing exact counterexample proves the one-spare-row condition cannot be dropped uniformly for all $`r,s`$ and powers. No assertion of sharp conditional threshold for all prespecified exponent tuples at $`N=r`$.

## Comparison, limits, and falsification

- Haoming Wang, *A subharmonicity principle with applications to product inequalities*, arXiv:2611.40994v1, [Discussion Questions 6.2 and 6.3](https://arxiv.org/html/2611.40994v1#Sx1.Thmquestion2), [Lemma 5.3](https://arxiv.org/html/2611.40994v1#S5.Thmlemma3) (circular/log-subharmonic comparison), Lemmas 5.4 and 5.6 (generic real row threshold total width minus one), Section 6.1 (ordinary product inequality at singular real shapes). The radial comparison uses Wang's general mechanism. The two-dimensional determinant tilt and induction with fixed offsets are the specific extension here; the generic stated real row bound does not give $`r`$ whenever $`s\ge2`$. Ordinary WPI and complex row comparison are prior work. No claim of priority.
- Guangqian Zhao, *Joint Responses and Induced Wishart Orders*, arXiv:2612.13579v1 §3, Corollaries 3.1–3.2, [full text](https://arxiv.org/html/2612.13579v1#S3): grouped determinant comparisons under cross-covariance scaling, and ordinary shifted determinant products. His grouped smooth thresholds (maximum observed width $`d`$, general row count $`\ge d+2`$, rank-one $`\ge d+1`$) do not imply the full covariance saturated $`N=r`$ wide-first comparison. Different order and parameter. No claim of complete literature coverage. Checked both official arXiv records, still v1 on Dec 29.
- The previous exact negative conditional derivative for $`r=N=2`$, three scalar unit powers, remains valid. It is compatible with (1). The four-target negative log-increment coefficient in the prior note is also compatible: the proof does not use coefficientwise positivity of the determinant-tilted joint Laplace/MGF ratio.
- The reduction cannot be blindly applied to a wide target determinant. E.g. one complex variable $`w`$, target columns $`z_1=w+L,z_2=i(w-L)`$: the real two-row target determinant squared is $`(|w|^2-L^2)^2`$, decreasing as the radius increases below $`L>0`$. Even adding the identity as a Gram shift gives $`1+2|w|^2+2L^2+(|w|^2-L^2)^2`$, locally decreasing for $`L>1`$. This disproves the needed pointwise radial lemma with arbitrary offsets for wide targets, not the centered full-covariance Wishart separation. A different mechanism is required for two or more nonscalar target blocks.

## Trace-target extension (same proof)

The theorem also holds with each scalar affine norm replaced by a Frobenius norm of an affine matrix, e.g.
```math
H(A)=\prod_j(c_j+\|A L_j+E_j\|_F^2)^{p_j},\quad L_j\in\mathbb R^{r\times d_j},\ E_j\in\mathbb R^{N\times d_j}.
```
The dimensions of the trace targets are unrestricted. In the radial lemma, complete the square in the variable x: a sum over columns of squared norms of a scalar multiple of x plus a fixed vector is again a nonnegative constant plus a scalar multiple of the squared distance from a fixed center. The same identity holds for complex Frobenius norms when varying just w+ or w-. In the induction, the first-row parallel contribution is now a squared Euclidean row norm, and the projected contribution is the same Frobenius form in B. Thus conditioning preserves precisely the enlarged class. Orthogonal regression and independent residuals prove the mixed first determinant-versus-product-of-traces inequality at every N >= max(r,2); columns may be rescaled by arbitrary fixed PSD trace-test matrices. This is not a comparison with products of other wide determinants. Compare Zhao arXiv:2612.13579v1 Corollary 3.1, which establishes grouped trace-product inequalities for row shape >1 and grouped smooth determinant comparisons with other thresholds; this extension addresses a mixed determinant (or monotone determinant test) and trace product, not a claim to supersede the full cross-covariance order theorem.

## Replay and limitations

Run `python verify_one_wide.py` in the same directory for the exact fixtures. Seven independent raw real-polynomial Gaussian moment checks, three of which are also verified by the complex phase expansion; the 2-row phase expansion uses independent exponential min and Gamma gap and positive squared coefficients. Twelve fractional-alpha phase values are computed exactly for the integer-power affine fixtures. The 4-target correlated fixture from December 28 is replayed against both the exact helicity residual Wick contraction and the independent square-free log-MGF recurrence at six rational shape shifts, including 1/3. The separate five-target full-rank loading fixture replays five rational shifts, including 2/11 and 7/2. The four-target log-increment coefficient remains -6 although the moment increases.

`verify_fractional_qmc.py` is a separate non-certified numerical check with eight preselected dimensions/offsets and fractional powers, four Sobol scrambles of 2^17 points each. Raw determinant weighting uses the analytic independent chi-square normalizer; an independent Bartlett-QR representation shifts the squared positive diagonals by independent chi-square(2 alpha) increments. All 32 comparisons increase the mean and the upper-tail conditional mean. Maximum mean relative mismatch between the two estimators is 0.003501; maximum single-scramble mismatch is 0.008038. The QR coupling is NOT a pointwise ordering: between about 0.16% and 27.8% of paired samples have a smaller affine product after the tilt. This is a useful negative control and explains why the argument requires angular averaging/expectations rather than claiming a samplewise comparison. The analytic proof does not depend on simulation.

Calibration: the targeted four-scalar route via log-MGF increment coefficient positivity was unnecessarily restrictive; the gap decomposition avoids it entirely. The central remaining issue after this result is case(s) with two or more wide determinant blocks, or fixed-order conditional monotonicity at the saturated row count. Do not spend more time on unrestricted four-scalar random scans in the one-wide-first family.
