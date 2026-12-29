# The real two-row binary positivity theorem does not extend to three targets

Dec 28, 2026, independent exploratory research. An exact counterexample to the saturated wide-first conditional monotonicity for ordered block widths (2,1,1,1), two real rows, and all three target powers one. This is a negative result for Q6.2, not for the product inequality or Q6.3 as a whole.

## Construction and exact polynomial

Let the first block A have two independent standard Gaussian columns and two independent rows. Given A, let the three target columns be AL+G where G has independent real centered Gaussian rows of covariance C=J_3+epsilon I_3, epsilon>0, and

```math
L=\begin{pmatrix}1&-1&0\\1/2&1/2&-1\end{pmatrix}.
```

The full 5-by-5 row covariance is positive definite: its first diagonal block is I_2, cross block L, last block L^T L+C, and Schur complement C>0. Define the conditional target product moment along the ordered positive definite path A^T A=diag(1,s), s>0. A valid mean representative has rows x=(1,-1,0) and sqrt(s)w with w=(1/2,1/2,-1). Complex notation combines the two real rows into z=x+i sqrt(s)w; the common residual component is one circular Gaussian Z with real and imaginary variances one, plus independent circular noises sqrt(epsilon) Z_j.

Integrating out the independent Z_j first gives

```math
F_\epsilon(s)=\mathbb E\prod_{j=1}^3\big(|z_j+Z|^2+2\epsilon\big).
```

Because z_1+z_2+z_3=0, the degree-three polynomial expansion in Z has only constant, linear, and cubic terms. Its second elementary symmetric term is e_2(z)=-1+3s/4, and |z_1z_2z_3|^2=s(1+s/4)^2. The moments E|Z|^{2r}=2^r r! give

```math
\mathbb E\left|\prod_{j=1}^3(z_j+Z)\right|^2
=50-2s+\frac{13}{8}s^2+\frac{s^3}{16}.
```

Likewise the three pair moments sum to 29+11s/2+9s^2/16, and the three single moments sum to 8+3s/2. Hence

```math
F_\epsilon(s)=50-2s+\frac{13}{8}s^2+\frac{s^3}{16}
+2\epsilon\left(29+\frac{11s}{2}+\frac{9s^2}{16}\right)
+4\epsilon^2\left(8+\frac{3s}{2}\right)+8\epsilon^3.
```

In particular F'_epsilon(0)=(6 epsilon-1)(epsilon+2)<0 for 0<epsilon<1/6 (equivalently residual equicorrelation >6/7). Analyticity then gives a decreasing interval inside the *positive definite* conditioning cone. For a concrete pair with epsilon=1/100, s0=1/100, s1=1, one has

```math
F_{1/100}(1)-F_{1/100}(1/100)=-\frac{550143}{3200000}<0.
```

Both conditioning matrices are strictly positive definite and ordered by Loewner order. Gaussian regression and row invariance give the continuous conditional version on that cone. It is unique there because the conditioning Wishart density has full support; thus no alternative continuous Loewner-nondecreasing version exists. This proof is directly checkable by expanding the cubic and using circular Gaussian orthogonality. The independent real Wick recurrence in verify_three_target_counterexample.py exactly matched the polynomial on 35 additional pairs of covariance and mean values.

## Sharp threshold for this ordered unit-power case

For any number of scalar target blocks, if the conditioning block width is r and the real row count k>=r+1, a rank-one Gram increment can be represented by varying the length of one mean row, with a second centered row available. Freeze all other Gaussian rows, leaving two independent residual real rows with identical covariance. Their complex combination is circular; the frozen contributions c_j to each squared target norm are nonnegative.

For the one complex scalar mean parameter u, the conditional moment is the average of product_j (c_j+|g_j+u v_j|^2)^{nu_j}. Regularize c_j by adding a small positive number. Each log factor is subharmonic in u, their weighted sum is subharmonic for all nu_j>0, so the exponential and its Gaussian average are subharmonic. Circular invariance makes the average radial; the circular mean property implies it is nondecreasing with |u|. Remove regularization by dominated convergence. This is precisely the mechanism of Wang, Lemma 5.3, applied to a pair of real rows instead of a native complex row. For each rank-one increment S -> S+hh^T, write S= S_perp+a hh^T with S_perp PSD rank r-1 and a=(h^T S^{-1}h)^{-1}>0, using the rank-one Schur complement identity. Choose r-1 fixed mean rows with Gram S_perp and reserve a varying row sqrt(a) h^T and one centered row, then replace a by a+1. Gaussian regression multiplies these rows by L; row invariance permits this representation. Decompose general PSD increments into rank-one increments. This proves the sufficient count for scalar targets independent of their number. Wang's direct stated general threshold k>=p-1 in Lemma 5.4 is larger when there are at least three scalar targets, but his row-comparison machinery already yields this sharpened specialization; credit that machinery, not a novel principle.

Consequently for the fixed ordered widths (2,1,1,1) and unit target powers the minimum row count for Q6.2 is exactly **3**: 2 fails by the explicit positive definite covariance above, 3 and above follow from the two-real-row comparison. This is distinct from the positive binary case (2,1,1), which works at 2 for integer powers. The example does not address arbitrary real powers for the three-target saturated case, any possible alternative separation order, or failure of ordinary WPI.

## Primary literature comparison

Haoming Wang, *A subharmonicity principle with applications to product inequalities*, arXiv:2611.40994v1 [Discussion, Q6.2 and preceding one-row counterexample](https://arxiv.org/html/2611.40994v1#S6), [Lemmas 5.3–5.4](https://arxiv.org/html/2611.40994v1#S5): he gives a one-row, three-scalar-block counterexample with conditional and separation failures and a general sufficient row count p-1. Our example differs: two real rows, four ordered blocks, conditioning width two, exactly three target scalars, positive definite conditioning matrices and full covariance, and an analytic polynomial proving a nontrivial residual-correlation family. The proof of the three-row sufficient count reuses his subharmonicity framework. This establishes the Q6.2 threshold for these exact exponents; not an unconditional product or separation counterexample. Literature search should continue; this is not a priority claim.

The same strict counterexample applies if independent extra scalar targets of arbitrary positive powers, with zero regression loading, are appended. It is also stable for the three active powers in some open neighborhood of (1,1,1), by dominated convergence using Gaussian moments of bounded positive powers. No quantitative radius is asserted.

## Corollary for any number of scalar blocks

When the conditioner width is r=1, the two-real-row comparison above applies to **any finite number of scalar targets**, with all positive real target powers and n>=2 real rows. It therefore yields Q6.2 and successive separation Q6.3 in any prescribed order for any finite number m>=3 of scalar blocks, with arbitrary positive real powers. The one-row lower bound for both properties follows by embedding the [December 21 arbitrary three-scalar-power fixed-order obstruction](../2026-12-21-three-scalar-order.md) using the preselected first block and any two of the remaining blocks; append independent scalar targets of their prescribed powers. A decrease in that first separation excludes a continuous Loewner-monotone conditional law by spectral association. Thus for this all-scalar family the exact universal row threshold is two, independent of the number of blocks (for m=2, one row is already covered by the standard two-block comparison). The radial comparison uses Wang's Lemma 5.3, not a new principle; the explicit corollary combines it with the earlier arbitrary-power negative result. No adaptive-order conclusion is asserted.
