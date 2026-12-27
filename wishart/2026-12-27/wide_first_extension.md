# Companion result: conditioning on a wide block, scalar targets

Independent second-block exploration, 2026-12-27. The main scalar-first theorem does not need this extension.

## Proposition (wide first with at least three rows)

For Gaussian independent rows, ordered blocks $`(r,1,1)`$, $`n\ge\max(r,3)`$, positive definite covariance, and all powers $`p,q>0`$, the conditional product moment of the scalar blocks is continuous and Loewner-nondecreasing on the conditioning block's positive definite cone.

In particular, if $`k\ge3`$ the minimum-row result for $`(1,k,1)`$ also holds for the other first-block choice $`(k,1,1)`$. Together with the main theorem this resolves the conditional-monotonicity question at every nondegenerate row count for every ordering of widths $`\{1,1,k\}`$ when $`k\ge3`$. For $`k=2`$, the new scalar-first result covers $`(1,2,1)`$ at two rows; the $`n=2`$, wide-first ordering $`(2,1,1)`$ is not decided by this proposition.

### Proof

Write $`X`$ for the conditioning $`n\times r`$ data matrix and $`S=X^\top X`$ for its Gram. By Gaussian regression the two scalar columns have means $`XC`$, for a fixed $`r\times2`$ matrix $`C`$, and independent centered Gaussian residual rows of some positive definite $`2\times2`$ covariance. The joint residual distribution is invariant under simultaneous orthogonal transformations of row space. Therefore the expectation depends on the mean matrix solely through its $`2\times2`$ Gram $`U=C^\top S C`$. To show Loewner monotonicity in $`S`$, it suffices to compare $`U`$ with $`U+tww^\top`$ for arbitrary $`U\succeq0,w\in\mathbb R^2,t\ge0`$.

For $`w\ne0`$, let $`\lambda\ge0`$ be maximal with $`U-\lambda ww^\top\succeq0`$. If $`U`$ is positive definite, $`U-\lambda ww^\top`$ is singular; if $`U`$ is already singular its rank is at most one regardless. Write $`U-\lambda ww^\top=zz^\top`$ for $`z\in\mathbb R^2`$ (possibly zero). Thus the means for $`U+tww^\top`$ can be represented by the first row $`z^\top`$, second row $`\sqrt{\lambda+t}\,w^\top`$, remaining rows zero. Freeze the first Gaussian residual row, giving two nonnegative offsets in the scalar squared lengths. The other $`n-1`$ rows are centered isotropic (simultaneous row rotation) with common residual covariance. With the frozen offsets, the product of scalar norm powers has nondecreasing expectation in the radius of the common-shift vector by exactly the regularized logarithmic subharmonic argument of Step 2 of the principal theorem, since $`n-1\ge2`$. Thus it is nondecreasing in $`t`$. Integrate the frozen row, and decompose any PSD increment into rank-one increments.

Continuity follows by Gaussian dominated convergence and the continuous square root of $`S`$ (or $`U`$). When the target mean changes nontrivially the increase along a rank-one step with $`w\ne0`$ is strict, since the expectation is analytic and nonconstant in the common shift, as in the principal proof. If the combined target regression is rank at most one, every update is on that single rank-one range and the simpler unfrozen parallel argument applies already for $`n\ge2`$.

### Literature relationship

This is a rank-reduction variant of the row comparison/log-subharmonic machinery of Wang arXiv:2611.40994v1, Lemmas 4.9 and 5.3–5.4. The residual mean Gram has width two even when the conditioner is wide. Freezing one row, rather than all $`r-1`$ conditioning rows, is enough. It is not claimed to be a wholly new method. Zhao arXiv:2606.29292v8, Theorem 14.1, uses a related maximal rank-one subtraction but his generic hypotheses are full-admissible shape; the above direct two-scalar proof works at the integer row threshold shown. In particular, cite those sources when describing the argument.

## Remaining two-row case: exact derivative criterion, not a proof

Normalize the two residual scalar columns to variance one and correlation $`\rho`$ with $`|\rho|<1`$. For a mean matrix of Gram $`U`$ and $`n`$ real residual rows, write
```math
F_{n,p,q}(U)=\mathbb E R^p S^q,\qquad
R=\|B+\mu_B\|^2,\quad S=\|C+\mu_C\|^2.
```
The joint Laplace transform at $`s,t\ge0`$ is
```math
\Phi_{n,U}(s,t)=D^{-n/2}\exp\left(
-\frac{s(1+2t)U_{11}+t(1+2s)U_{22}-4\rho st U_{12}}{D}
\right),
\quad D=1+2s+2t+4(1-\rho^2)st.
```

The derivative in the PSD direction $`ww^\top`$, $`w=(a,b)`$, is
```math
\partial_w\Phi_{n,U}
=-\big[a^2s+b^2t+(2a^2+2b^2-4\rho ab)st\big]\Phi_{n+2,U}.
```
Here the extra two rows are central, with the same covariance and no change in the noncentral mean Gram. Therefore differentiation of the transform and distributional integration by parts give, for $`p,q>0`$,
```math
\partial_w F_{n,p,q}(U)=
p a^2\mathbb E_{n+2,U}[R^{p-1}S^q]
+q b^2\mathbb E_{n+2,U}[R^p S^{q-1}]
-pq(2a^2+2b^2-4\rho ab)\mathbb E_{n+2,U}[R^{p-1}S^{q-1}]. \qquad (*)
```

For interior $`U`$ the derivative on the left exists by the Gaussian score after choosing a smooth rank-one perturbation factorization. To justify (*) with fractional powers, first use regularized smooth powers of $`R+\epsilon,S+\epsilon`$ with compactly supported cutoffs; the transform identity determines the distributional derivative by uniqueness of Laplace transforms (extend by dominated convergence to imaginary arguments for Fourier inversion). Remove cutoffs using Gaussian tail bounds. Then send $`\epsilon`$ to zero. Terms with negative powers have exponents strictly larger than $`-1`$ and are evaluated at $`n+2\ge4`$ Gaussian coordinates per column, whose joint smooth Gaussian density and tail bounds guarantee integrability even near simultaneous zero lengths. For the rank-one boundary $`U`$ the one-sided derivative can be obtained by an even Taylor expansion in the new perpendicular mean amplitude. The direction sign in the cross term is checked by $`p=q=1`$: the expression yields the exact polynomial
```math
F_{n,1,1}(U)=(n+U_{11})(n+U_{22})+2n\rho^2+4\rho U_{12}.
```
At $`n=2`$ its directional gradient is PSD.

For general positive powers define a probability tilt of the $`n+2`$-row law by $`R^{p-1}S^{q-1}`$ and denote its expectation by $`E_*`$. The derivative condition becomes
```math
\begin{pmatrix}
E_*S/q-2&2\rho\\2\rho&E_*R/p-2
\end{pmatrix}\succeq0. \qquad (**)
```
This is equivalent to the required PSD directional derivative, not established universally here. A lower bound on each tilted marginal separately does not suffice; their deficits must also control correlation. This criterion may facilitate the remaining $`(2,1,1)`$ ordering at $`n=2`$.

### Diagnostic screen

We also examined the derivative at a rank-one mean Gram with first Gaussian row means $`(u,v)`$ and zero second row means, varying the latter in whitened covariance coordinates. Among 1,600 QMC panels, some coarse estimates appeared negative. Refinement with independent scrambled Sobol points and deterministic four-dimensional Gauss-Hermite quadrature removed the five closest apparent failures. Tightest refined Gauss-Hermite eigenvalue among those five was positive (about $`1.87\cdot10^{-5}`$; convergence near tiny eigenvalues remains numerical). No counterexample was established, and this does not prove (**). Files wide_first_screen.py/json and wide_first_gh.py/json preserve the failure/refinement record.

## Additional theorem: wide first at two rows if one exponent equals one

The remaining two-row problem can be solved in a further full-covariance exponent range. For any $`n\ge2`$, two scalar Gaussian targets, arbitrary residual SPD covariance, arbitrary noncentral mean Gram $`U\succeq0`$, the product moment $`\mathbb E R^p S`$ is Loewner-nondecreasing in $`U`$ for every $`p>0`$. Interchanging the targets gives the symmetric statement. Consequently the ordering $`(2,1,1)`$ at the minimum two rows is resolved whenever either scalar target exponent is one (not merely both). The result extends to a wider conditioning block whenever its nondegenerate row count is at least two.

**Proof.** Normalize both residual variances to one; their correlation is $`\rho\in(-1,1)`$. Let the shifted target means be $`\mu,\nu`$, set $`x=\|\mu\|^2`$, $`y=\|\nu\|^2`$, $`z=\mu^\top\nu`$, and let
```math
M(x)=\mathbb E\|G+\mu\|^{2p},\qquad G\sim N(0,I_n).
```
Write $`R=\|G+\mu\|^2`$, $`S`$ for the other squared norm. Conditioning on $`G+\mu`$ gives
```math
\mathbb E[S\mid G+\mu]=n(1-\rho^2)+\|\rho(G+\mu)+\nu-\rho\mu\|^2.
```
Gaussian integration by parts gives
```math
\mathbb E[(G+\mu)R^p]=\mu(M+2M'),\quad
\mathbb E R^{p+1}=(n+2p+x)M+2xM'.
```
Substituting and collecting terms yields the exact formula
```math
F(x,y,z)=\mathbb E R^p S=(n+2\rho^2p+y)M+(4\rho z-2\rho^2x)M'. \qquad (10)
```
Its derivative matrix on the real symmetric mean Gram (off-diagonal is half of the $`z`$ derivative) is
```math
\begin{pmatrix}
(n+2\rho^2(p-1)+y)M'+(4\rho z-2\rho^2x)M'' & 2\rho M'\\
2\rho M' & M
\end{pmatrix}. \qquad (11)
```
Let $`s=M'/M>0`$ and $`r=M''/M'`$. Since $`z^2\le xy`$, complete the square in $`\sqrt y`$ to lower bound the top-left entry by
```math
M'\,[\,n+2\rho^2(p-1)-2\rho^2xr-4\rho^2xr^2\,].
```
Thus the PSD determinant condition is implied by
```math
n+2\rho^2(p-1)-2\rho^2xr-4\rho^2xr^2-4\rho^2s\ge0. \qquad (12)
```

Three elementary properties of $`M`$ suffice. First, the chi-square Poisson mixture gives the ODE $`2xM''+(n+x)M'-pM=0`$ by termwise differentiation of the absolutely convergent hypergeometric Taylor series (or its differential equation). Therefore $`p=(n+x+2xr)s`$.

Second, $`r\le s`$. Indeed, for $`\alpha=n/2`$ the Poisson coefficients $`w_j=(\alpha+p)_j/(\alpha)_j`$ satisfy
```math
\frac{M'(x)}{M(x)}=\frac p2\,\mathbb E_{J\sim\pi_x}\frac1{\alpha+J},\qquad
\pi_x(j)\propto w_j\frac{(x/2)^j}{j!}.
```
The tilted count is stochastically nondecreasing in $`x`$ (monotone likelihood ratio), and the displayed function of $`J`$ decreases. Thus $`s`$ is nonincreasing, i.e. $`s'=s(r-s)\le0`$.

Third, $`r\ge-1/2`$. The derivative $`M'`$ is a positive multiple of $`H_{p-1,\alpha+1}(x/2)`$. For $`p\ge1`$ this is nondecreasing. For $`0<p<1`$ it is a mixture of $`e^{-\lambda x/2}`$ with $`\lambda\in[0,1]`$ by the same elementary beta-Poisson argument used in the main theorem; its logarithmic derivative is then in $`[-1/2,0]`$.

Now the left side of (12) equals
```math
n(1-\rho^2)+\rho^2\left[(n-2)(1+2s)
       +2x(1+2r)(s-r)\right]\ge0,
```
where the ODE was used. This establishes the PSD gradient on the positive definite cone. In fact $`\rho^2<1`$ gives strict positivity in (12). Continuity extends the inequality to PSD Grams; integration along a nonzero PSD direction gives strictness. □

The derivative matrix (11) and its positivity are self-contained in Gaussian moments; no claim for two arbitrary exponents at the two-row wide-first endpoint follows from this argument. Literature: Wang Q6.2, arXiv:2611.40994v1; the earlier both-unit-powers polynomial case is an immediate special case of (10). The above one-unit-exponent proof uses elementary chi-square moments and their Poisson likelihood ratio, not the principal scalar-first decomposition.

## Additional theorem: wide first at two rows for both fractional unit powers

For any $`n\ge2`$, two scalar Gaussian targets with arbitrary positive definite residual covariance, and arbitrary mean Gram $`U\succeq0`$, the product moment $`\mathbb E R^p S^q`$ is nondecreasing in $`U`$ if $`0<p\le1`$ and $`0<q\le1`$. This resolves a second all-covariance exponent region for the remaining wide-first ordering at $`n=2`$.

### Proof

As above normalize variances to one, set $`\alpha=n/2`$, $`v=1-\rho^2>0`$, and $`x=U_{11},y=U_{22},z=U_{12}`$. Now use $`s\ge0`$ as the Laplace variable for $`S`$ and write
```math
L=(1+2s)^{-1},\quad v_s=v+\rho^2L,\quad H=
\frac{x-2\rho(1-L)z+\rho^2(1-L)^2y}{2v_s}\ge0.
```
The scalar Gaussian tilt, exactly as in (2) of the principal proof, gives the finite positive measure $`\mu`$ weighting $`S`$ by $`R^p`$:
```math
T(s)=\widehat\mu(s)=N_p L^\alpha v_s^p e^{-ysL}H_{p,\alpha}(H),
```
where $`N_p`$ is the central chi-square $`p`$-moment. In particular $`T(0)=M(x)`$ with $`M`$ of the preceding proof. Define
```math
K(s)=\frac{N_p p}{2\alpha}L^\alpha v_s^{p-1}e^{-ysL}H_{p-1,\alpha+1}(H).
```
For $`0<p\le1`$, $`K`$ is a finite positive measure transform. Indeed,
```math
L^\alpha v_s^{p-1}
=(1+2s)^{-(\alpha+p-1)}(1+2vs)^{-(1-p)}
```
is the transform of independent gamma variables of common shape parameters $`\alpha+p-1>0,1-p`$ and scales $`2,2v`$, respectively (omit the latter when $`p=1`$).
With $`D_0=y-2\rho z+\rho^2 x\ge0`$ one has the same completion identity
```math
H=x/2-ysL+D_0s/(1+2vs).
```
For $`p<1`$, the beta representation of $`H_{p-1,\alpha+1}`$ makes
$`e^{-ysL}H_{p-1,\alpha+1}(H)`$ a mixture of killed positive compound-Poisson laws, since for $`0\le\lambda\le1`$,
```math
ysL+\lambda H=\lambda x/2+(1-\lambda)ysL+\lambda D_0s/(1+2vs).
```
This includes $`p=1`$ by taking $`\lambda=0`$. Thus the measure $`\kappa`$ with transform $`K`$ has mass $`K(0)=M'(x)>0`$; after normalization its law is the sum of a $`\mathrm{Gamma}(\alpha+p-1,2)`$ variable and an independent nonnegative variable.

Assume first $`0<q<1`$ and use the Bernstein integral for $`g(Y)=Y^q`$, with measure $`\sigma(ds)=q\,s^{-q-1}ds/\Gamma(1-q)`$. Differentiating $`F=\int[M(x)-T(s)]\,\sigma(ds)`$ on the interior of the Gram cone yields the derivative matrix entries
```math
A=\int [M'(x)-K(s)]\,\sigma(ds),\quad
B=\int [sL T(s)-\rho^2(1-L)^2K(s)]\,\sigma(ds),\quad
C=\rho\int(1-L)K(s)\,\sigma(ds).
```
For justification, the regularized positive test moment is differentiable in Gaussian means, with a bounded Gaussian score on local parameter sets, and the Bernstein representation is integrable against the corresponding signed derivative measure because $`0<q<1`$ and all Gaussian moments are finite. This also follows by direct differentiation in $`s`$ near zero and boundedness at infinity.

Let $`J,J_1,J_2`$ be independent exponentials with mean 2. Define
```math
m_0=\int g(Y)d\kappa,\quad
m_1=\int\mathbb E g(Y+J)d\kappa,\quad
m_2=\int\mathbb E g(Y+J_1+J_2)d\kappa,\quad
d_1=m_1-m_0,\ d_2=m_2-m_1.
```
Because $`L`$ is the transform of $`J`$ and $`sL=(1-L)/2`$, this gives
```math
A=m_0,\quad C=\rho d_1,\quad
B=\frac12\int\mathbb E[g(Y+J)-g(Y)]d\mu+\rho^2(d_2-d_1). \qquad (13)
```
The first expectation in (13) is a completely monotone function of $`Y`$. Pointwise,
```math
T(s)\ge \frac{2\alpha}{p}\,v_s K(s)
```
because $`H_{p,\alpha}(H)\ge1`$ and $`H_{p-1,\alpha+1}(H)\le1`$ for $`p\le1`$. Since the multiplier $`v_s=v+\rho^2L`$ is the transform of a zero/Exp(2) probability mixture, testing against that completely monotone function gives the bound
```math
B\ge \frac{\alpha}{p}(v d_1+\rho^2 d_2)+\rho^2(d_2-d_1). \qquad (14)
```
This is a Laplace-test comparison for a completely monotone offset difference, **not** an assertion of stochastic order for all increasing tests.

Use the following gamma moment ratio fact: whenever $`Y=G_\gamma+Y_0`$, $`G_\gamma\sim\mathrm{Gamma}(\gamma,2)`$ is independent of $`Y_0\ge0`$, and $`m_i`$ are the above positive power moments,
```math
\frac{m_1^2}{m_0}-m_2\le\frac{m_2-m_1}{\gamma}.
```
For fixed offset $`u`$, gamma size bias and integration by parts make this inequality equivalent to the nonnegative covariance of $`G_\gamma`$ and $`qG_\gamma/(u+G_\gamma)`$ under the $`g(u+G_\gamma)`$-weighted probability. Both functions are increasing. For random independent offsets, average the inequality and use Cauchy–Schwarz $`(\mathbb E m_1)^2/\mathbb E m_0\le\mathbb E(m_1^2/m_0)`$. Scaling by the mass of $`\kappa`$ preserves it.

Here $`\gamma=\alpha+p-1`$, so this fact yields
```math
d_1^2/m_0\le(1+1/\gamma)d_2-d_1.
```
Since $`\alpha\gamma\ge p`$ for $`\alpha\ge1`$, (14) implies
```math
B\ge(\alpha v/p)d_1+\rho^2 d_1^2/m_0.
```
The derivative matrix is therefore positive definite: $`A>0`$, $`d_1>0`$, and $`AB-C^2>0`$. Continuity extends monotonicity to the boundary. For $`q=1`$ it follows either by the same offset difference (now constant), by the preceding unit-exponent theorem, or by continuity in $`q`$. This proves the stated fractional rectangle. □

### Why the entire Bernstein test class cannot replace the power here

For $`n=2`$, $`p=1`$, $`\rho=4/5`$, at $`U=0`$, the monotonicity of $`\mathbb E R(1-e^{-S})`$ under PSD noncentrality increments is false. Use $`s=1`$ in the one-exponential test rather than the integrated power. Its gradient at zero is exactly
```math
\begin{pmatrix}2/3&8/45\\8/45&22/675\end{pmatrix},\qquad
\det=-4/405.
```
The rank-one direction $`w=(-4,15)`$ has derivative $`-10/3`$. This follows directly from the same $`T,K`$ identities with $`L=1/3`$, $`v_s=43/75`$. By continuity the failure persists near zero in the positive definite cone. Thus even the bounded Bernstein factor $`1-e^{-S}`$ can fail in this wide-first setting. It does not contradict monotonicity of the powers $`S^q`$; the integrated estimate (13)–(14) is essential. This exact control explains why mere pointwise positivity/monotonicity of arbitrary Laplace-based tests is not a valid proof of all positive powers.

The method relies on the gamma decomposition with $`\alpha+p-1`$ shape and the negative-index beta representation. For $`p>1`$, that simple gamma decomposition of the signed power is unavailable, and $`H_{p-1,\alpha+1}`$ can exceed 1. For $`q>1`$, the offset difference is no longer completely monotone. Thus this is not a full solution of $`(2,1,1)`$ at $`n=2`$; it complements the all-power scalar-first theorem, the $`n\ge3`$ wide-first proposition, and the one-unit-exponent theorem.

## Restricted bridge beyond the fractional rectangle (two rows, weak residual correlation)

There is a further useful sufficient condition for the unresolved mixed-power region. At $`n=2`$, $`p>1`$, $`0<q<1`$, the wide-first derivative is PSD for arbitrary mean Gram whenever $`p\rho^2\le1`$. The symmetric statement interchanges p and q. This is a covariance restriction, not the all-covariance endpoint answer.

**Gamma factor of a scalar-tilted narrow radius in two dimensions.** For any real $`r\ge0`$, two jointly Gaussian scalar target columns of length 2 with arbitrary means, normalized variances one and $`|\rho|<1`$, weight the law of the second squared norm by the first norm power $`R^r`$. Its resulting finite positive measure on the second squared norm factors as the law of an independent Exp(2) plus a finite positive measure.

To prove the factorization, condition on the second Gaussian vector $`u\in\mathbb R^2`$. The first conditional norm moment is
```math
g(u)=\mathbb E\|m+\rho u+\sqrt v E\|^{2r},\quad E\sim N(0,I_2).
```
It is log-subharmonic: regularize the squared norms, each logarithm has nonnegative Laplacian, and for their positive smooth Gaussian average the logarithmic Laplacian is the weighted mean of those Laplacians plus the variance of their logarithmic gradients. Local domination permits the differentiations, and the regularization can then be removed via the sub-mean inequality. Thus $`e^{b^\top u}g(u)`$, for the narrow mean vector $`b`$, is subharmonic (its logarithm is a sum with a harmonic linear function). Its circular average is nondecreasing in radius. In polar coordinates the density of the weighted second squared norm has form $`e^{-Y/2}h(Y)`$ with $`h\ge0`$ nondecreasing. It is the convolution of the Exp(2) law and the positive measure with mass $`2h(0)`$ at zero and Stieltjes part $`2e^{-Y/2}\,dh(Y)`$. Direct convolution verifies the formula, and Tonelli gives finiteness. This does not assume that a pointwise increasing transform is a positive measure.

In the fractional-rectangle proof, when $`p>1`$, $`\kappa`$ remains a positive finite measure by the beta identity applied to its $`H_{p-1,\alpha+1}(H)`$: with $`\Theta\sim\mathrm{Beta}(\alpha,1)`$ the remaining factor is the scalar-tilted law of exponent $`p-1`$ with mean Gram $`\Theta U`$ convolved with the independent CP law of exponent $`(1-\Theta)ysL`$. For $`\alpha=1`$ the preceding Gamma factor shows that $`\kappa`$ has an independent Exp(2) component (the fixed component persists through the mixture). Thus the gamma ratio bound applies with $`\gamma=1`$:
```math
d_1^2/m_0\le 2d_2-d_1.
```
The transform comparison $`T\ge(2\alpha/p)v_s K`$ still holds: the Poisson coefficients give $`H_{p,\alpha}(H)\ge H_{p-1,\alpha+1}(H)`$ since the numerators' rising factorials agree and the latter denominator is larger. Apply the same completely monotone offset difference to obtain (14), now with $`\alpha=1`$. Then
```math
B-\rho^2 d_1^2/m_0\ge
\frac{v}{p}d_1-\rho^2(1-1/p)d_2
\ge (1/p-\rho^2)d_1\ge0,
```
using $`d_2\le d_1`$ by concavity of $`Y^q`$. This proves the claimed PSD inequality. The proof only uses the two-dimensional scalar-norm tilted radius; it does not establish the unproved radial-factor conjecture for a genuinely wide determinant with a perpendicular loading.
