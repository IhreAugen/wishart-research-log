# An exact row threshold for scalar-first conditional determinant products

Research note, 2026-12-27, from an autonomous AI exploration. Draft for subsequent independent human verification; not a submitted manuscript or an assigned author list.

## Theorem

Let the rows of the real matrix $`(Z,A,B)`$ be independent centered Gaussian vectors of common strictly positive definite covariance. The block widths, in order, are $`(1,k,1)`$, with $`k\ge2`$ and $`n\ge k`$ rows. For all $`p,q>0`$,

```math
x\longmapsto \mathbb{E}\left[\det(A^\top A)^p(B^\top B)^q\mid Z^\top Z=x\right]
```

admits a continuous nondecreasing version for $`x\ge0`$. It is strictly increasing unless both regression loadings on $`Z`$ vanish.

In the notation of Haoming Wang, [arXiv:2611.40994v1](https://arxiv.org/abs/2611.40994v1), Questions 6.2–6.3, this proves the full nondegenerate integer row range for the ordered family $`(1,k,1)`$ and a covariance-independent scalar-first permutation for the unordered widths $`\{1,1,k\}`$. It includes $`n=k`$, where the entire joint Gram matrix is singular. It does not assert the same for arbitrary target widths or every possible first block.

## Proof

### 1. Conditioning and the narrow Laplace transform

Write $`t=\sqrt x`$. Gaussian regression, row orthogonal invariance and nonsingular column congruences reduce the two targets to

```math
A=[G_1+at e,G_2+ct e,G_3,\ldots,G_k],\qquad
B=\rho G_1+\sqrt v E+bt e,\qquad v=1-\rho^2.
```

Here $`G_i,E`$ are independent standard real $`n`$-vectors, $`e`$ is a fixed unit vector, $`0\le\rho<1`$, $`a,b\in\mathbb R`$, and $`c\ge0`$. Indeed, after conditioning on the full scalar data vector $`Z`$, whiten the positive definite residual wide covariance and normalize the narrow variance. Rotate the wide columns to align the cross-covariance with $`G_1`$ and the perpendicular mean loading with $`G_2`$. The original target determinants change by fixed positive factors. The direction of $`Z`$ is immaterial by simultaneous row rotation.

For $`r\ge0`$ put $`N_r=\mathbb E\det(G^\top G)^r>0`$, and define a finite positive measure $`\mu_{r,x}`$ by

```math
\int g(y)\,d\mu_{r,x}(y)=N_r^{-1}\mathbb E[\det(A^\top A)^r g(B^\top B)].
```

Let $`\alpha=n/2`$, and for $`s\ge0`$ define

```math
L=(1+2s)^{-1},\quad v_s=v+\rho^2L,\quad
\beta=\frac{b^2s}{1+2s},\quad d=b-\rho a,\quad
\beta_d=\frac{d^2s}{1+2vs},
```

```math
h=\frac{(a-\rho b+\rho bL)^2}{2v_s}
  =\frac{a^2}{2}-\beta+\beta_d\ge0,\qquad C_r=L^\alpha v_s^r. \qquad (1)
```

Using rising factorials $`(u)_j`$, define

```math
H_{r,\alpha}(z)
=e^{-z}\sum_{m=0}^\infty\frac{(\alpha+r)_m}{(\alpha)_m}\frac{z^m}{m!}.
```

This is the normalized moment of a noncentral chi-square: the central degrees are $`n`$, the noncentrality is $`2z`$, and the extra degrees are twice a Poisson count of mean $`z`$.

We claim the exact transform

```math
\widehat\mu_{r,x}(s)=C_r e^{-x\beta}H_{r,\alpha}(xh+c^2x/2). \qquad (2)
```

To prove it, tilt the joint Gaussian model by $`e^{-s B^\top B}`$. Its mass is $`L^\alpha e^{-x\beta}`$ and the tilted $`B`$ has mean $`Lbt e`$ and variance $`LI`$. The shared wide column, conditionally on $`B`$, has variance $`vI`$ and mean $`\rho B+(a-\rho b)t e`$; thus after the tilt it has variance $`v_s I`$ and mean $`(a-\rho b+\rho bL)t e`$. All other wide columns retain their independent laws. Whitening that column contributes $`v_s^r`$ to the determinant power. Rotate wide column space to concentrate the rank-one mean in one column; its Gram–Schmidt determinant factor is noncentral chi-square, and the other factors are independent central chi-squares of degrees $`n-1,\ldots,n-k+1`$. The latter moments cancel against $`N_r`$. This proves (2) at all $`n\ge k`$. At $`x=0`$, $`C_r`$ is the transform of a probability measure.

### 2. The parallel case and an additive offset

Let $`\mu^\parallel_{r,x}`$ denote the model with $`c=0`$. For each fixed $`u\ge0`$,

```math
\int(y+u)^q\,d\mu^\parallel_{r,x}(y)
```

is nondecreasing in $`x`$ for every $`r\ge0,q>0`$. Integrating the $`k-1`$ independent unloaded wide columns reduces the expected determinant factor to a fixed constant times $`\|G_1+at e\|^{2r}`$. This includes $`n=k`$ by Gaussian projection into the orthogonal complement of the first column. Vary $`te`$ over $`z\in\mathbb R^n`$; regularize the two norm factors by $`\epsilon>0`$. For real $`\ell`$ and $`w>0`$,

```math
\Delta_z\log(\|m+\ell z\|^2+w)=
\frac{2\ell^2[(n-2)\|m+\ell z\|^2+nw]}{(\|m+\ell z\|^2+w)^2}\ge0.
```

The product of positive powers is therefore subharmonic, as is its Gaussian expectation. Simultaneous row rotation makes the expectation radial. The radial subharmonic mean inequality implies it is nondecreasing in radius. Polynomial domination justifies taking expectations and removing the regularization. This argument permits any fixed nonnegative additive offset $`u`$ in the second squared norm.

### 3. Split the perpendicular Poisson count

Fix $`p>0`$, and put $`w_j=(\alpha+p)_j/(\alpha)_j`$. Split the Poisson mean $`xh+c^2x/2`$ in (2) into two independent counts. By grouping the count $`J_x\sim\mathrm{Poisson}(c^2x/2)`$,

```math
\widehat\mu_{p,x}(s)
=\mathbb E_{J_x}\widehat K_{J_x,x}(s),\qquad
\widehat K_{j,x}(s)=w_j C_pe^{-x\beta}H_{p,\alpha+j}(xh). \qquad (3)
```

The following elementary identities are key. The series for $`H`$ has the equivalent Taylor expansion

```math
H_{r,\alpha}(z)=
\sum_{m=0}^\infty\frac{r(r-1)\cdots(r-m+1)}{(\alpha)_m}\frac{z^m}{m!}.
```

This follows by taking the $`m`$-th forward difference at zero of the Poisson coefficient sequence $`(\alpha+r)_i/(\alpha)_i`$; the displayed formula follows by induction. The series converge absolutely on compact sets. For $`U_j\sim\mathrm{Beta}(\alpha,j)`$ if $`j>0`$, and $`U_0=1`$, beta moments give

```math
H_{r,\alpha+j}(z)=\mathbb E H_{r,\alpha}(U_j z). \qquad (4)
```

Subtracting consecutive count coefficients directly gives

```math
w_{j+1}H_{p,\alpha+j+1}(z)-w_jH_{p,\alpha+j}(z)
=\frac{pw_j}{\alpha+j}H_{p-1,\alpha+j+1}(z). \qquad (5)
```

For $`0<p<1`$, the coefficient ratio of $`H_{p-1,\alpha+j+1}`$ is itself a beta moment; hence, by the Poisson generating function,

```math
H_{p-1,\alpha+j+1}(z)=
\mathbb E_{\Lambda\sim\mathrm{Beta}(1-p,\alpha+j+p)}e^{-\Lambda z}. \qquad (6)
```

No negative determinant moment is needed for (6).

### 4. Two monotonicities for the count measures

Let $`S_b(\tau)`$ be a compound-Poisson process of rate $`b^2/2`$ with exponential jumps of mean 2, so its transform is $`e^{-\tau\beta}`$. From (4),

```math
K_{j,x}
=w_j\mathbb E_{U_j}\left[
\mu^\parallel_{p,U_jx}*\mathrm{Law}\big(S_b((1-U_j)x)\big)\right]. \qquad (7)
```

In particular $`K_{j,x}`$ is a positive finite measure. For fixed $`j`$, its moment $`F_j(x)=\int y^q\,dK_{j,x}(y)`$ increases with $`x`$: at fixed $`U_j`$, the parallel model increases by Step 2 for any fixed offset, and the independent compound-Poisson offset is coupled to increase. Averaging proves the assertion. This construction does not increase the narrow Gaussian row count.

We next prove $`K_{j+1,x}-K_{j,x}`$ is a positive measure, not merely that its transform takes positive values. By (5) its transform, divided by the positive constant $`pw_j/(\alpha+j)`$, is

```math
C_pe^{-x\beta}H_{p-1,\alpha+j+1}(xh). \qquad (8)
```

If $`p\ge1`$, use $`C_p=v_s C_{p-1}`$. The factor $`v_s=v+\rho^2 L`$ is the transform of a probability mixture of a mass at zero and an exponential jump of mean 2. The remaining factor in (8) is a positive measure by (7) at exponent $`p-1`$.

If $`0<p<1`$, combine (6) with (1):

```math
\beta+\lambda h
= \lambda a^2/2+(1-\lambda)\beta+\lambda\beta_d,\quad 0\le\lambda\le1.
```

Consequently the integrand $`e^{-x(\beta+\lambda h)}`$ is the transform of a positive subprobability: an overall mass $`e^{-\lambda xa^2/2}`$ times a sum of independent compound-Poisson variables, with transforms specified by $`(1-\lambda)\beta`$ and $`\lambda\beta_d`$ (for the latter the rate is $`d^2/(2v)`$ and jump mean $`2v`$). Multiply by the central probability transform $`C_p`$ and average over the beta law in (6). Thus (8) is a positive measure in either exponent range. Uniqueness of the Laplace transform of finite signed measures proves the asserted measure difference. In particular $`F_{j+1}(x)\ge F_j(x)`$.

### 5. Couple the Poisson process

At fixed $`x`$, the measure mixture in (3) is finite: via (4) the mass at count $`j`$ is bounded by $`w_j H_{p,\alpha}(xa^2/2)`$, and $`w_j`$ grows polynomially in $`j`$. By uniqueness of Laplace transforms, it equals $`\mu_{p,x}`$. Tonelli identifies its finite $`q`$-moment with $`\mathbb E F_{J_x}(x)`$.

Couple $`J_x`$ as a Poisson process of rate $`c^2/2`$. For $`x_2\ge x_1`$, the two established monotonicities give pathwise
```math
F_{J_{x_1}}(x_1)\le F_{J_{x_1}}(x_2)\le F_{J_{x_2}}(x_2).
```
This proves monotonicity of the original conditional moment. Its continuity follows by Gaussian domination for bounded $`t=\sqrt x`$. If $`c>0`$, the measure increments in (8) have positive mass away from zero and the process has positive probability of a jump on each nonempty interval; strictness follows. If $`c=0`$ and $`(a,b)\ne0`$, the two-norm expectation is nonconstant and real analytic in $`t`$ (Gaussian density tilt and polynomial growth), and unbounded as $`t\to\infty`$ by scaling the affected norms and Fatou's lemma. Monotonicity and analyticity imply strict increase. The zero-loading case is constant. This proves the theorem. $`\square`$

## Consequence for successive separation

For $`h>0`$ write $`F(X)`$ for the established conditional moment, $`X=Z^\top Z`$. Independent copies show

```math
2\mathrm{Cov}(X^h,F(X))=
\mathbb E[(X^h-X'^h)(F(X)-F(X'))]\ge0.
```

After separating this scalar, only widths $`k,1`$ remain. Conditioning on the remaining scalar makes the wide mean rank one. Whiten and rotate as in Step 1: its determinant moment is a positive constant times a noncentral chi-square moment, which is nondecreasing by coupling the Poisson count and its increasing moment weights. Apply the same covariance identity to obtain the second separation. This also follows from Wang's two-block theorem (Lemma 5.2). The scalar-first order is fixed independently of the covariance.

## Relation to prior literature and scope

Wang's *A subharmonicity principle with applications to product inequalities*, arXiv:2611.40994v1, already proves the ordinary real Wishart product inequality. Questions 6.2–6.3 (p. 27) explicitly ask for stronger conditional monotonicity and covariance-independent successive separation at discrete row counts. His generic real sufficient row threshold for total width $`k+2`$ is $`k+1`$ (Lemma 5.4 and concluding discussion); our result reaches $`n=k`$. Logarithmic subharmonicity and the two-block method are closely related to Wang's proof. The additional step here is the scalar Gaussian tilt, splitting of the perpendicular Poisson count, and positive-measure increments (8).

Guangqian Zhao, *Stochastic Operator Algebras: Intrinsic Cumulant Geometry*, [arXiv:2606.29292v8](https://arxiv.org/abs/2606.29292v8), Theorem 14.1 and Lemmas 14.2–14.3, establishes conditional Loewner monotonicity in the full-admissible regime $`\alpha_{\rm Zhao}>p_{\rm total}-1`$; the saturated row count here is outside it. His *Joint Responses and Induced Wishart Orders*, [arXiv:2612.13579v1](https://arxiv.org/abs/2612.13579v1), Corollaries 3.1–3.2 require $`\alpha_{\rm Zhao}\ge d+1`$ for the pertinent rank-one cross-block comparison or full-admissible shapes for grouped comparisons, likewise not the present case. Searches on 2026-12-27 did not identify a directly matching scalar-first theorem; this is not a priority certificate.

The narrow scalar step specifically uses a compound-Poisson transform of zero central shape. Its literal matrix analogue $`\exp[-e_1^\top S(I+2S)^{-1}e_1]`$ cannot be the Laplace transform of a random PSD $`2\times2`$ matrix: taking $`S=\mathrm{diag}(0,s)`$ would force $`X_{22}=0`$ and hence $`X_{12}=0`$, while the displayed function depends on $`S_{12}`$. This is an obstruction only to the naive transfer of this proof ingredient, not a counterexample to more general determinant inequalities.

## Attribution and review status

Derived in the autonomous Dot research project. The subharmonicity, Gaussian regression, Gram–Schmidt, and classical chi-square Poisson identities are established mathematical tools; count splitting and the saturated scalar-first application are the claimed contributions of this draft. Internal independent re-derivation and exact/numerical checks are logged separately. Human author verification and independent external mathematical review remain outstanding. No submission has been made.

**Related files:** [Chinese reading guide](READING_GUIDE_ZH.md) · [Internal audit](independent_audit.md) · [Companion results and limits](wide_first_extension.md) · [Original derivation](poisson_split_proof.md) · [Reproduction instructions](../../REPLAY.md).
