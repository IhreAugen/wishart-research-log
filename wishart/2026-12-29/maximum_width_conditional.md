# A largest-target-width sufficient row bound for arbitrary block patterns

2026-12-29, first research block, elementary Gaussian specialization of Wang's method. This is a sufficient bound, not an exact threshold for general block widths.

Let the first block have width r, and let the largest remaining target width be d. For a centered real Gaussian model with independent rows and strictly positive definite full covariance, the product conditional moment of arbitrary positive determinant powers is Loewner-nondecreasing in the first Gram whenever the number N of rows satisfies
```math
N\ge r+d.
```
The bound does not grow with the total number or sum of the widths of the target blocks. For scalar targets d=1 it recovers the December 28 spare-row argument, and is not being counted again.

## Proof by Gaussian row space

Use Gaussian regression and the row comparison in Haoming Wang arXiv:2611.40994v1 Lemmas 3.1–3.2. For a rank-one Gram update, write the first Gram as a rank-(r-1) positive part plus a positive multiple of vv^T, with coefficient (v^T S^{-1}v)^{-1}. Keep r-1 mean rows fixed; the remaining k=N-r+1 real rows carry a single variable mean along the first row. Their residual Gaussian distribution is invariant under O(k). Once the fixed rows' noises are fixed, each target factor is
```math
\det(M_j+(G_j+x v_j^T)^T(G_j+x v_j^T))^{p_j},\quad x\in\mathbb R^k,\ M_j\succeq0.
```
Regularize M_j by eps I. We show that for every fixed G_j the log of this determinant is subharmonic in x. For nonzero v_j, an orthogonal rotation of that target block's columns puts v_j in the first coordinate with length lambda>0. Write the first column as y=g+lambda x, remaining columns as Z, and write the regularized M_j in 1+(d_j-1) blocks, with D=M22+Z^T Z positive definite. The determinant is det D times the positive scalar quadratic
```math
q(y)=m_{11}+y^Ty-(m_{12}+Z^Ty)^T D^{-1}(m_{12}+Z^Ty).
```
Its Hessian in y is 2P, with
```math
P=I-ZD^{-1}Z^T,\quad 0\prec P\preceq I,\quad \mathrm{tr}P\ge k-d_j+1.
```
The inequality follows from the rank of the correction and eigenvalues in [0,1]. Positive definiteness follows from M22>0 (or Woodbury). Because the full regularized Gram is positive definite for every y, completing the square gives q=b+(y-y0)^T P(y-y0), b>0. Therefore
```math
\Delta_y\log q=\frac{2\mathrm{tr}P}{q}-\frac{4(y-y_0)^T P^2(y-y_0)}{q^2}
\ge\frac{2\mathrm{tr}P-4\lambda_{\max}(P)}{q}\ge0
```
when k>=d_j+1. The scalar case d_j=1 uses P=I, and v_j=0 gives a constant. Multiplication by lambda^2 transfers the sign to the Laplacian in x. Since k=N-r+1>=d+1, all logs are subharmonic. A positive weighted sum and exponentiation prove that the regularized product is subharmonic. Gaussian integration preserves subharmonicity by the sub-mean inequality and polynomial domination on compact x sets. Its expectation is radial, since the active residual rows are jointly invariant under common O(k) rotation, and the frozen M_j is fixed. Thus its value is nondecreasing in ||x||. Remove the regularization by dominated convergence, freeze/unfreeze remaining rows, and decompose an arbitrary PSD increment into rank-one increments to finish the Loewner comparison. Regression and Gaussian moment domination give the continuous version on the positive definite first Gram cone.

## Consequence for successive separation

For at least three widths, order them increasingly, and denote the largest width by w1 and the third-largest by w3. At every step with at least three blocks remaining, the conditioning width is at most w3 and maximum target width at most w1. Thus N>=w1+w3 is sufficient for every such step, by the above conditional comparison and Wang's Lemma 2.4 (spectral association). The final two-block separation holds for every nondegenerate row count by his Lemma 5.2 and Discussion. This gives a covariance-independent order with a threshold independent of the number of smaller blocks. In the one-nonscalar family the separate theorem in one_wide_separation.md improves this to the exact minimum N=w1. No all-pattern necessary threshold is asserted.

## Negative local test and literature

The local log-subharmonicity argument cannot simply drop the spare dimension. In k=d_j=2, take M_j=I2, Z=(0,1)^T, m12=0 and y=(2,0). Then P=diag(1,1/2), q=5 and the Laplacian above equals 3/5-16/25=-1/25. This is a genuine failure of a fixed-noise local logarithmic criterion at one row less, not a counterexample to the averaged conditional comparison or to Q6.3.

This is a direct discrete real Gaussian analogue of Haoming Wang, *A subharmonicity principle with applications to product inequalities*, arXiv:2611.40994v1, [Lemma 4.8 and 4.9](https://arxiv.org/html/2611.40994v1#S4), together with Lemmas 3.1–3.2. He already gives the effective Schur complement dimension criterion 2alpha-beta(d_j-1)>=2, with a full-cone Wishart semigroup existence condition 2alpha>=beta(q-1) in Lemma 4.9 (q total target width), and uses it for the real sufficient row threshold total width minus one in Lemma 5.4. The present direct Gaussian row-space proof avoids the full-cone semigroup existence requirement at discrete row counts. Credit the underlying log-subharmonic and Schur complement mechanism to Wang, not an independent new potential-theoretic principle. In contrast, the separate one-wide minimum-row theorem does not follow by this spare-row criterion. Zhao arXiv:2612.13579v1 Corollary 3.1 concerns cross-covariance scaling and smooth determinant tests, not the conditional mean matrix comparison here. Literature checks do not establish priority.

The related internal [December 24 section 3](https://github.com/IhreAugen/wishart-research-log/blob/3554f3f91308c1192f3b5ee71e4aff7715731f92/wishart/2026-12-24-scale-gradient.md) proved rank-one mean-variable logarithmic subharmonicity for central covariance-direction derivatives with target widths smaller than the full row count. The present application to the active residual row subspace after freezing r-1 rows uses the same Schur projection principle; the arbitrary-width-pattern numerical row bound is the conclusion of interest, not the derivative mechanism in isolation.

Exact replay: `python verify_maximum_width.py` checks 50 rational Schur complement identities, completing-square constants and fixed-noise log Laplacians at widths 1–5 with active row count one greater than the width. It also reproduces the strict local negative result -1/25 with one fewer active row and the fixed-offset complex wide-target radial failure. These are checks of the analytical mechanism; they are not a necessary condition or numerical proof of averaged conditional monotonicity.
