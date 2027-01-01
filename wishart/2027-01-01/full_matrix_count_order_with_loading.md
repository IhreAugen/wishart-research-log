# Actual matrix-valued count coupling even when the complementary load is nonzero

January 1, 2027, second research block. This is a new structural result relevant to the remaining adjacent fractional region. It closes the **count-increment positivity** part of the December 31 matrix Laplace program with arbitrary nonzero complementary loading, but not the fixed-count radial monotonicity at exactly one cross-null direction. Distinguish these two orders.

## 1. Setting and the exact transformed measure

After conditioning on a first scalar column of squared norm x and rotating rows to y=sqrt(x)e for a fixed unit e, write a wider width-k block with k<=N and cross-active residual width d<=N-1 as

```math
 B=(E_a+\sqrt x e u_a^T, E_0+\sqrt x e u_0^T),\quad W=Y+\sqrt x e b^T,
```

where the residual marginal of B is whitened, E_0 independent of (E_a,Y), and W is the entire complementary array (possibly many target blocks with arbitrary SPD residual covariance and arbitrary b). Put nu=N/2, z0=x||u_0||^2, and let D_a denote the d-column active Gram determinant of A=E_a+sqrt(x)e u_a^T. For full Gram Laplace variable H>=0, write

```math
 T=2H(I+2\Sigma_Y H)^{-1},\quad V=I_d-C T C^T,\quad P=\det V,
 L_x=\det(I+2\Sigma_Y H)^{-\nu}e^{-xb^T T b/2},\quad y_H=(u_a-C T b)^TV^{-1}(u_a-C T b).
```

Here C=Cov(E_a,Y) row cross-block, V>0. Gaussian tilt of W^TW changes active residual covariance to V and mean to sqrt(x)e(u_a-C T b)^T. With positive determinant power p, the normalized transform of the actual wider-det weighted measure on W^TW is

```math
 \widehat M_x(H)=L_x P^p f_{\nu,p}(xy_H+z_0),\quad f_{\nu,p}(u)={}_1F_1(-p;\nu;-u/2),
```

where normalization is the central wider determinant moment. This is the rank-one noncentral Gram determinant formula (see preceding rank-slack proof and December 31). Splitting independent Poisson counts yields

```math
 \widehat M_x=\mathbb E_{J\sim\mathrm{Pois}(z_0/2)}\widehat K_{J,x},\qquad
 \widehat K_{j,x}=w_j L_x P^p f_{\nu+j,p}(xy_H),\quad w_j=(\nu+p)_j/(\nu)_j.
```

The earlier matrix cofactor proof constructed K_j and K_{j+1}−K_j for b=0. A standalone rank-one noncentral PSD-matrix count convolution was impossible in general (December 31 `full_matrix_transform_no_go.md`). Here avoid that construction completely. We give actual Gaussian orientation-weighted measures for **every b**, including full rank-one mean on W, and prove they increase in j on the full complementary Gram cone.

## 2. Exact positive representation by projecting one row direction

For a unit vector n on the physical row sphere, let Q_n be any N by (N−1) orthonormal basis for n^perp. Define

```math
 D_n(A)=\det(A^T(I-nn^T)A)=\det((Q_n^T A)^T Q_n^T A).
```

A projected d-column residual Gaussian has N−1 rows. This is admissible because d<=N−1. Let Cstar=E[det(G^TG)^p]>0 for G an (N−1) by d standard Gaussian. Independently of actual residuals, give n density proportional to |n dot e|^{2j} on the sphere. The squared projection of e onto n^perp,

```math
 V_j=1-(n\cdot e)^2\sim\mathrm{Beta}((N-1)/2,j+1/2).
```

Given n, the actual rotated projected A under W Gram Gaussian tilt is an (N−1)-row Gaussian with column covariance V and rank-one mean squared noncentrality V_j x y_H. By the noncentral determinant formula its normalized moment is P^p f_{(N−1)/2,p}(V_j x y_H). Crucially **the full W mean remains sqrt(x)e b**, independent of the projection. The Laplace normalization is precisely L_x; there is no fake independent PSD Poisson increment in W. Integrate over n. The elementary Beta identity

```math
 \mathbb E_{U\sim\mathrm{Beta}(\alpha,\beta)} f_{\alpha,p}(U s)=f_{\alpha+\beta,p}(s)
```

follows termwise from the entire hypergeometric series (E[U^m]=(alpha)_m/(alpha+beta)_m). Using (N−1)/2+j+1/2=nu+j gives the exact finite positive measure

```math
 K_{j,x}(dR)=\frac{w_j}{Cstar}\,\mathbb E\big[D_n(A)^p\,\delta_{W^TW}(dR)\big],
```

with n weighted as stated and independent of A,W. This identity holds for all H>=0 and arbitrary b; the actual target W can be singular as a sample Gram, because the construction needs no full density. Laplace uniqueness identifies the projected representation with the count component. For d=0, treat determinant as one; the assertions also hold directly.

## 3. Count monotonicity is pointwise after conditioning on the active matrix

For fixed full-rank A (rank d a.s. at fixed x), its row-space projector P_A=A(A^TA)^(-1)A^T satisfies

```math
 D_n(A)=D_a\,||(I-P_A)n||^2
```

by the rank-one determinant lemma. Note E_sphere |n dot e|^{2j}=(1/2)_j/(nu)_j. Thus the n-weight normalization and w_j cancel exactly:

```math
 w_j\mathbb E_{n,j}D_n(A)^p=D_a^p\frac{(\nu+p)_j}{(1/2)_j}\mathbb E_{n\,\mathrm{uniform}}[|n\cdot e|^{2j}||(I-P_A)n||^{2p}].
```

Introduce g a standard N-dimensional Gaussian independent of A,W. By polar independence g=R n, R^2~chi-square_N, so the last expression equals

```math
 \frac{D_a^p}{2^p(\nu)_p}\frac{\mathbb E_g[|g\cdot e|^{2j}||(I-P_A)g||^{2p}]}{\mathbb E_g |g\cdot e|^{2j}}.
```

Under the scalar tilt |g dot e|^{2j}, write g=s e+g_perp. The sign of s is symmetric, s^2~chi-square_{1+2j}, and g_perp remains independent standard Gaussian on e^perp. Holding A fixed, the conditional distribution of ||(I-P_A)(g_perp+s e)|| is stochastically nondecreasing in |s|: its centered Gaussian term may be degenerate, but every Euclidean ball symmetric convex, so Anderson's translation theorem applies (or nonsingular approximation). The tilted s^2 increases by adding independent chi-square_2 increments in j. Hence the displayed weighted moment is nondecreasing in j for every fixed A, for every p>0. Averaging with the actual complementary measure, for any nonnegative Borel test of W^TW, proves

```math
 K_{j+1,x}-K_{j,x}\succeq0
```

in the order of finite measures, for all x>=0, no restriction whatsoever on b, rank d<=N−1, or p apart from p>0. The proof does not divide by any singular cofactor or assume that a ratio of matrix Laplace transforms is separately positive. It uses a real projection of the available N rows, whose Beta orientation parameter is exactly the denominator needed in the count split. This is strictly stronger than just comparing Laplace transform values; the latter would not suffice for arbitrary determinant powers.

## 4. Why this is meaningful but does NOT finish the radial monotonicity

Let Phi_j(x)=∫f(R)K_{j,x}(dR), with f nonnegative. Coupling J_z increasingly in x proves the count-mixture step if Phi_j(x) is nondecreasing in x for every fixed j. The proof above gives count order for fixed x only. The x-monotonicity with b=0 follows from earlier full matrix theorem; for b arbitrary and f the single smaller determinant power with ell<N, there is also a proof when d<=N−2: hold n fixed, then y ranges over a sphere weighted by |n dot y|^{2j}; projected active B (width d<=N−2 in row dimension N−1) has logarithmically subharmonic determinant power, independent of normal coordinate t. Conditional on active and smaller residual horizontal rows, average the smaller normal row first; smaller full determinant power is log-subharmonic in y for every fixed residual, stays log-subharmonic under integration, and is even/nondecreasing in |t| by Anderson. Product has both properties. Lift t to R^{2j+1} as in `angular_lift_integer.md`, but notice the normalization of the weight divides by x^j. The normalized weighted average is just the lifted ordinary sphere average, nondecreasing. This rederives a slice of the rank-slack theorem and applies to every fixed count, not just the mixture. For d=N−1 at j=0, the unweighted projection expectation is a positive constant times D_a^p; active unprojected block is nonsaturated. But at j>=1 the projected active block is now saturated square in its N−1-dimensional plane; its deterministic logarithm can fail subharmonic. The above argument cannot simply lift the *other* coordinate to cure that. This is the remaining meaningful bottleneck for p<1/2 and full cross rank in adjacent widths. One might combine the positive count contribution with any signed x-response rather than insisting on monotonicity of every component; no result here yet. Do not announce an all-p adjacent proof based solely on the count order.

## 5. Literature and calibration

Compare Wang arXiv:2611.40994v1 Q6.2/Q6.3 and Gaussian regression Lemma 3.1, Anderson 1955/Lemma 5.2. These are the source of target problem and scalar Gaussian shift comparison. The chi-square/Beta identities are classical and also used in the December 27/31 project proofs. Genest–Ouimet–Richards arXiv:2409.14512v1 Thm3.1 is an ordinary central product formula at full shape; Zhao 2612.13579v1 has covariance-scale/full-shape comparisons. No matching real orientation-weighted count coupling identified in the targeted reading on Jan 1. The new point is to construct the *actual* positive full-matrix measures for nonzero W mean without a forbidden standalone matrix Poisson factor, and establish count positivity by pointwise Gaussian projection. It is not the full Q6.2 or a priority assertion. Numerical independent checks of projection Beta identity, Gaussian count weighting, and arbitrary-b full-matrix transforms accompany the result; no numerical sign is needed for the analytic argument.
