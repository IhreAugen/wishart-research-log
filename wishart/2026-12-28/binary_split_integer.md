# Saturated wide-first endpoint: a real-binary-form certificate for positive integer powers

2026-12-28 independent exploratory research. Analytic proof and two internal replay routes completed; external human review remains pending. This is a companion extension of the existing scalar-first theorem, not a claim to solve arbitrary-real powers for every ordering.

## Calibration

For ordered blocks $`(2,1,1)`$, $`n=2`$ real iid centered Gaussian rows, the saturated **wide-first** conditional monotonicity remained open for general positive powers $`p,q`$. Conditioning on the wide Gram and Gaussian regression reduces the two scalar targets to Gaussian columns $`X,Y`$ with iid rows, arbitrary positive definite residual covariance $`C`$, and deterministic row means with Gram $`U\succeq0`$. The goal is monotonicity of $`F_{p,q}(U)=E[\|X\|^{2p}\|Y\|^{2q}]`$ under PSD increases in $`U`$. The earlier all-power proof with at least three rows cannot freeze a row here. Our previous finite integer sweeps were not a proof. The useful alternate route is to use complex notation for exactly two real rows; the falsifier for the proposed positive certificate is a differentiated binary form with a nonreal root, or a mismatch against independent real Gaussian moments. We do **not** extrapolate from integers to fractional powers.

## Theorem

Let $`G`$ be a $`2\times2`$ real random Gaussian matrix whose two rows are independent and have the same centered covariance $`C\succeq0`$. For a deterministic real $`2\times2`$ mean matrix $`M`$ put $`U=M^\top M`$. For every real homogeneous binary polynomial
```math
P(z_1,z_2)=a\prod_{j=1}^d \ell_j(z_1,z_2)
```

split into real homogeneous linear forms $`\ell_j`$, the function
```math
F_P(U)=E\left[\left|P((M+G)_{1,:}+i(M+G)_{2,:})\right|^2\right]
```

has a finite positive representation as a sum of products of nonnegative linear functionals on $`U\succeq0`$,
```math
F_P(U)=\sum_\gamma c_\gamma\prod_{j=1}^{d_\gamma}(v_{\gamma j}^\top Uv_{\gamma j}),\qquad c_\gamma\ge0,\quad v_{\gamma j}\in\mathbb R^2.
```

Empty products equal one. In particular it is Loewner-nondecreasing, and all iterated directional derivatives along PSD directions are nonnegative on the PSD cone.

Taking $`P=z_1^p z_2^q`$ for positive integers $`p,q`$ gives $`F_{p,q}(U)`$, for any residual $`C\succeq0`$, including arbitrary opposing noncentral loadings. For $`C\succ0`$, $`F_{p,q}`$ is strictly increasing under any nonzero PSD increment in $`U`$.

## Proof

Write $`C=BB^\top`$ with a real $`2\times2`$ factor $`B`$ and columns $`b_1,b_2`$. Put $`z=M_{1,:}+iM_{2,:}`$. Complexify the two **real** Gaussian rows (this is not a change to the complex Wishart model or to the conditioning block). Their combined noise has the distribution $`b_1Z_1+b_2Z_2`$ where $`Z_1,Z_2`$ are independent $`N(0,1)+iN(0,1)`$. Polar integration gives
```math
E[Z_i^r\overline{Z_i}^s]=\begin{cases}2^r r!,&r=s,\\0,&r\ne s.\end{cases}
```

For $`D_b=b_1\partial_{z_1}+b_2\partial_{z_2}`$, the exact finite Taylor expansion and orthogonality give
```math
F_P(U)=\sum_{r+s\le d}\frac{2^{r+s}}{r!s!}|D_{b_1}^rD_{b_2}^sP(z)|^2.\qquad (1)
```

Here $`D_b`$ uses the entries of the vector $`b`$; its subscript is not a row index.

**Binary splitting lemma.** Every directional derivative in a real direction of a homogeneous real split binary polynomial is zero or again real split (constants allowed). For a nonzero direction $`b`$, choose $`d_0`$ linearly independent of it and write the polynomial in coordinates $`tb+sd_0`$. If its homogeneous degree is $`h`$, then it is $`s^h f(t/s)`$, where $`f`$ has only real roots and degree $`\le h`$; factors independent of $`t`$ are represented by residual powers of $`s`$. Differentiating with respect to $`t`$ gives $`s^{h-1} f'(t/s)`$. Rolle's theorem, including multiplicities, gives only real roots for $`f'`$; if $`f`$ is constant the derivative is zero. Rehomogenize and undo the invertible real coordinate change. Direction zero gives zero. This proof covers repeated roots, zero leading coefficient and factors at infinity; no root computation is used. Iterate the lemma.

Every nonzero polynomial in (1) therefore factors as $`a_{rs}\prod_j v_{rs,j}^\top z`$ with real coefficients and real vectors. Since
```math
|v^\top z|^2=(v^\top M_{1,:}^\top)^2+(v^\top M_{2,:}^\top)^2=v^\top Uv,
```

(1) is exactly the claimed positive representation. Each product of nonnegative linear functionals increases under PSD increments. Differentiating any number of times replaces selected factors by their values on the PSD directions; the remaining factors and all combinatorial coefficients are nonnegative. This proves the theorem including its boundary, without choosing a differentiable mean factor of $`U`$ or a stochastic order on the full noncentral Wishart law.

For strictness in the monomial case, with $`C\succ0`$ choose the lower triangular Cholesky factor, $`b_1=(B_{11},B_{21})^\top`$ with $`B_{11}>0`$ and $`b_2=(0,B_{22})^\top`$ with $`B_{22}>0`$. The derivative $`D_{b_1}^{p-1}D_{b_2}^q(z_1^p z_2^q)`$ is a nonzero constant times $`z_1`$. Its term in (1) strictly increases whenever the PSD increment has positive 11 entry, and no other term decreases. The analogous reverse-order Cholesky factor gives a nonzero linear $`z_2`$ term, proving strictness for a positive 22 entry. Every nonzero PSD 2×2 increment has at least one positive diagonal entry.

## Conditional Wishart consequence

In the wide-first conditioning setup, for a real centered Gaussian whole row vector $`(A,B_1,B_2)`$ with SPD covariance and width of $`A`$ equal to two, write the conditional mean matrix of the two scalar targets as $`M=A L`$ with fixed regression loading $`L`$, residual covariance $`C\succ0`$. Given $`S=A^\top A`$, the conditional product moment equals $`F_{p,q}(L^\top S L)`$ by regression and simultaneous row rotation. Thus for $`n=2`$, positive integer target exponents $`p,q`$, arbitrary SPD full covariance, it is continuous and Loewner-nondecreasing in $`S`$, strictly for an update $`\Delta\succeq0`$ with $`L^\top\Delta L\ne0`$. The case $`n>2`$ was already proved in the general at-least-three-row companion. This resolves the positive-integer exponent subcase of Wang Q6.2 for ordered $`(2,1,1)`$ at the minimal row count. Combining the conditional comparison with the Wishart spectral association step as in Wang extends the corresponding wide-first separation (conditioner exponent arbitrary positive real; follow-on two scalar product inequality known). Ordinary WPI is not new. The fixed scalar-first theorem established previously already gives a separation order for width set $`\{1,1,2\}`$ at all positive powers, so this genuinely adds **another ordering's conditional monotonicity**, not a new solution of the overall existence-of-order question.

## Explicit small example

For $`P=z_1^2z_2^2`$ and $`b=(1,\rho)`$, the second directional derivative is
```math
D_b^2P=2(z_2^2+4\rho z_1z_2+\rho^2z_1^2)
=2[z_2+(2+\sqrt3)\rho z_1][z_2+(2-\sqrt3)\rho z_1].
```

Its modulus square becomes a positive coefficient times the product of two PSD linear tests on $`U`$, despite the cross term $`U_{12}`$ and nontrivial irrational linear factors. This illustrates why inspecting polynomial coefficients of $`U_{12}`$ alone is not the right positivity test.

## Limitations and comparison

- The binary split lemma is an elementary directional form of real-rooted polynomial interlacing/Rolle, and the finite orthogonal Taylor sum is a complex Gaussian moment identity. The new use here is the combination for the specific real two-row, wide-first conditional comparison. Higher-dimensional homogeneous products need not split after a derivative (e.g. $`D_{(1,1,1)}z_1z_2z_3=z_1z_2+z_1z_3+z_2z_3`$). The integer proof does not apply to arbitrary positive real exponents via noninteger complex branches; the integrand becomes non-polynomial and a Taylor series cannot be extended past the zeros to the whole Gaussian support. Mere integer moment order does not imply fractional moment order.
- Haoming Wang, *A subharmonicity principle with applications to product inequalities*, arXiv:2611.40994v1, Lemmas 5.3–5.4 and Discussion Q6.2–Q6.3, https://arxiv.org/abs/2611.40994 : for real rows and total width four, his general successive conditional comparison uses row count at least three; the saturated two-row case is not implied by the stated sufficient condition. Section 6 proves ordinary WPI even at singular shapes, which is not the conditional Loewner claim here.
- Zhao, *Stochastic Operator Algebras: Intrinsic Cumulant Geometry*, arXiv:2606.29292v8 §14 Theorem 14.1, https://arxiv.org/abs/2606.29292 , generic full-admissible conditional covariance order; Zhao *Joint Responses and Induced Wishart Orders*, arXiv:2612.13579v1 Corollaries 3.1–3.2 https://arxiv.org/abs/2612.13579 , cross-covariance comparison with fixed marginals at full-admissible thresholds. These do not establish the present arbitrary mean-Gram comparison at saturated two rows.
- Gérard Letac and Hélène Massam, *The noncentral Wishart as an exponential family, and its moments*, J. Multivar. Anal. 99 (2008) 1393–1417, DOI:10.1016/j.jmva.2008.04.006, explicitly compute noncentral trace-products, which is relevant computational prior art but not a positivity certificate for Loewner changes of the mean Gram. Check the primary text before any stronger novelty statement. Targeted literature searches found no matching theorem, not proof of priority.

- Claudia Fassino, Giovanni Pistone, and Maria Piera Rogantin, *Computing the Moments of the Complex Gaussian: Full and Sparse Covariance Matrix*, Mathematics 7 (2019), 263, [DOI 10.3390/math7030263](https://doi.org/10.3390/math7030263), Section 2 and Theorem 2 (Eq. 11), give the classical complex Wick moment formulas. This is the prior moment-computation machinery behind the diagonal Taylor sum, not the real-split positivity argument.

## Reproducibility

The companion [verify_binary_split.py](../../reproduce/2026-12-28-wide-first/block1/verify_binary_split.py) compares the finite derivative-square evaluation with a separate real Gaussian Wick recurrence using exact rational arithmetic. It passed 96 independent matches, 73 strictness checks and 288 mixed PSD finite-difference checks; test inputs include zero and rank-one mean Gram matrices and negative or degenerate residual correlations. Finite checks supplement (do not replace) the analytic factorization proof.
