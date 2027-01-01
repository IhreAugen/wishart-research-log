# Exact exponent-balance criterion for deterministic affine-product subharmonicity

2026-12-31, first Wishart research block. Dot autonomous exploration; analytic argument and independent rational audits, pending human review. Here the main advance is a sufficient row threshold for Wang Q6.2 with **nonunit** wide powers. The exact characterization concerns the deterministic affine spherical-mean method, not necessity in the Gaussian conditional order.

## 1. The affine theorem

Let a physical row space be real N-dimensional and let L have dimension m≥1. For finite target matrices E_j+u a_j^T of column widths k_j≤N, fixed E_j and a_j, u∈L, fixed PSD shifts M_j and powers p_j>0, consider

```math
H(u)=\prod_j\det\!\left(M_j+(E_j+ua_j^T)^T(E_j+ua_j^T)\right)^{p_j}.
```

Define effective curvature numbers

```math
\alpha_j=\frac{\max(1,m-k_j+1)-2}{2p_j}.
```

For *every* fixed affine target and shift as above, H is subharmonic on L (including continuous extension to Gram zeros) if and only if

```math
K=\mathrm{diag}(\alpha_1,\ldots,\alpha_s)+\mathbf1\mathbf1^T\succeq0.
```

Equivalently:

1. All k_j≤m−1; or
2. exactly one target j_* has k_*≥m, every other target has k_j≤m−2, and
```math
2p_* \ge 1+\sum_{j\ne *}\frac{2p_j}{m-k_j-1}.
```

The empty sum is zero. Thus a single deficient target can be compensated by its sufficiently large positive exponent and the other targets' surplus dimensions, even though its logarithmic determinant is not subharmonic. Two deficient targets, or one deficient and one zero-curvature target, do not admit this unconditional fixed-affine theorem. A trace/norm factor (c+||E+ua^T||_F²)^p with c≥0 has the same curvature number as a determinant of width 1, regardless of its column count.

## 2. Proof of sufficiency

Regularize the PSD shift to M_j+εI, ε>0, and realize it by appending fixed square-root rows (zero u in these rows). Within each target right-rotate the loading into its first column; if a_j=0 the factor is constant. Write a=||a_j||. All other columns are fixed. The regularized Gram determinant is a positive constant times

```math
q=\|P(a u+e)\|^2,
```

where P is orthogonal projection in the augmented row space away from the k_j−1 other columns. Let P_L be the orthogonal projection onto active L (embedded in the augmented space), y=P(a u+e), and Q=P_LP|_L. Then 0≤Q≤I, tr Q≥m−k_j+1, and ||P_L y||²≤||Q||||y||² since y lies in the range of P. Consequently

```math
\nabla q=2aP_Ly,\qquad \Delta q=2a^2\mathrm{tr}Q.
```

For ℓ=p_j log q and g=∇ℓ, if g≠0,

```math
\frac{\Delta\ell}{\|g\|^2}
=\frac1{p_j}\left(\frac{\mathrm{tr}Q\,q}{2\|P_Ly\|^2}-1\right)
\ge\frac{\max(1,m-k_j+1)-2}{2p_j}=\alpha_j.
```

Two bounds are used: tr Q/||Q||≥1, and tr Q/||Q||≥m−k_j+1 (||Q||≤1). If g=0, Δℓ≥0 directly, including Q=0. The trace target has the same calculation with a scalar multiple of I as its quadratic part; its effective curvature ratio is at least m, giving α=(m−2)/(2p).

For the full regularized product,
```math
\frac{\Delta H}{H}
=\sum_j\Delta\ell_j+\left\|\sum_j g_j\right\|^2
\ge\sum_j\alpha_j\|g_j\|^2+\left\|\sum_j g_j\right\|^2\ge0
```
if K is PSD (apply K to each gradient component). Continuous local convergence as ε→0 follows from the determinant powers' continuity and polynomial bounds on compact sets; subharmonicity passes to this limit by the mean-value inequality.

To characterize K: if all α≥0 then K≥0. Two negative α, or a negative and a zero, fail on an opposing-gradient vector supported on those two indices. With one negative α_* and positive others, fix g_* and minimize the last quadratic in the other gradient vectors. The minimizers are all opposite to g_*, with g_j=−g_*/[α_j(1+∑_{i≠*}1/α_i)]. The minimized coefficient is α_*+1/(1+∑_{i≠*}1/α_i). Since α_*=−1/(2p_*), this is exactly criterion 2.

## 3. Exact necessity for the fixed-affine method

Take L=span(e_1,…,e_m), M_j=0, fixed columns of E_j equal e_1,…,e_{k_j}, and loading only in the first column with signed coefficient t_j. At u=0 the Gram determinant is 1. If k_j<m then Q is projection on e_1 and e_{k_j+1},…,e_m; if k_j≥m then Q is projection on e_1 alone. Thus tr Q=max(1,m−k_j+1). All gradients are g_j=2p_j t_j e_1 and equality holds in the curvature lower bound. Any scalar gradient tuple x is realized by t_j=x_j/(2p_j). If K is not PSD, choose x with x^TKx<0. This gives a fully nonsingular local Gram fixture with ΔH(0)<0. Its spherical mean decreases at small radius by the second-order spherical Taylor expansion, so the unconditional affine radial argument cannot apply to all offsets outside the stated range. Arbitrarily small positive shifts preserve the strict failure by continuity.

For example m=3, widths (4,1), powers (5/4,1), α=(-2/5,1/2): take gradient tuple (1,-2/3). The exact normalized Laplacian at 0 is −1/15. At p_*=3/2,h=1 the criterion is exactly saturated. This failure is for chosen deterministic offsets, **not** a counterexample in Wang's centered Gaussian Q6.2.

## 4. Consequence for full-Gram Q6.2 (real discrete shapes)

Let the first block A be N×r, all other target widths k_j, centered iid Gaussian rows with arbitrary strictly SPD row covariance, N≥max(r,k_j). Regress the targets as A L_j+E_j with residual arrays independent of A; the proof also permits arbitrary fixed deterministic offsets and shifts. Set m=N−r+1. Whenever the criterion of Section 1 holds, the conditional product expectation given A^TA=S has a continuous Loewner-nondecreasing version.

To see this, compare S and S+t vv^T, t≥0, in the first column space, using an orthogonal basis that puts v along the first coordinate. The Gram of the r−1 other columns, and their cross-inner-products with first, are unchanged. The distribution of those other columns given their Gram is the same Haar Stiefel orientation at both S values: row orthogonal invariance of the centered Gaussian first matrix makes its conditional orientation uniform, independently of its Gram. Conditional on those other columns and S, the first column has a fixed component in their span plus a uniform vector u on the sphere in the orthogonal complement L. Its squared radius is the Schur complement of the common (r−1)×(r−1) Gram and increases by t||v||². Fix all regression residuals (independent of A). Each target is now exactly the deterministic affine form of Section 1. Its product's spherical mean is nondecreasing by subharmonicity. Average the other columns and residuals. Continuity follows by the common Haar representation A=Q S^{1/2} and local dominated convergence. Any PSD difference is a finite sum of rank-one directions, proving full Loewner order.

In particular for ordered blocks (r,k,1) with wide exponent p and scalar exponent h, if m≥3 and k≥m, a new sufficient condition is
```math
h\le(p-\frac12)(m-2).
```
Together with the old k<m requirement this is valid at any admissible N. For instance r=2,k=4,N=4, p=2,h=1 meets it (m=3); arbitrary SPD covariance, not a rank-deficient subclass. The earlier general arbitrary-power row threshold N≥r+k would ask for 6 rows, and Wang's generic total-width-minus-one would also ask for 6. This example reaches the **minimum row count 4** for this ordered exponent tuple. More generally N=max(r,k) works in this range whenever k≥r+2 and the exponent inequality holds with m=k−r+1. The method works for several target blocks, provided at most one is dimension-deficient and its power meets the displayed sum constraint.

Once the first conditional comparison holds, the conditional determinant-value order follows by the eigenvalue comparison proved in the previous Dec 30 project note. For successive separation for a prescribed first block and just two remaining targets, the remaining two-block inequality is Wang's Lemma 5.2. One can also iterate the criterion with changing first width and target set. Do not infer a complete minimum threshold for arbitrary positive exponents; the exact fixed-affine obstruction does not imply a centered counterexample.

## 5. Literature and replay

Haoming Wang, *A subharmonicity principle with applications to product inequalities*, [arXiv:2611.40994v1](https://arxiv.org/html/2611.40994v1), Lemma 4.8–4.9, 5.4 and Questions 6.2/6.3: each logarithmic determinant's effective dimension≥2 is sufficient; the present argument instead keeps the positive square of the total log-gradient and proves a necessary-and-sufficient finite-dimensional PSD test for deterministic affine product subharmonicity. Wang's generic sufficient real count is N≥total width−1. Previous Dec 30 unit-wide results exploit Gaussian averaging and are stronger than this pointwise criterion for p=1, so the benefit here is arbitrary nonunit p and multiple target blocks of unequal widths.

Guangqian Zhao, *Joint Responses and Induced Wishart Orders*, [arXiv:2612.13579v1](https://arxiv.org/html/2612.13579v1), Corollary 3.1 and 3.2: covariance scaling with mixed tests and observed-rank threshold, not the conditional sample-Gram problem. Current targeted search did not identify this curvature balancing criterion, but priority is not established.

The independent script verify_exponent_balance.py uses exact rational principal-minor PSD classification and raw Gram determinant evaluations at u=0,±e_i (each determinant is quadratic along that axis). It tests the sharp negative fixtures and arbitrary shifted affine matrices without relying on numerical differentiation. Numerical/finite replays are safeguards, not the analytic proof.
