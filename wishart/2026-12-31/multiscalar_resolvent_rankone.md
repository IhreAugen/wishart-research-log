# One wide target and many scalar targets: a rank-one residual cross-covariance extension via positive resolvents

2026-12-31 second block. Internal analytic result. This extends the all-real scalar-first theorem to a structured class with multiple scalar targets; it is not arbitrary SPD covariance and not a proof for arbitrary numbers of wide targets.

## Setup and result

Let the first Gaussian column X be scalar, B a target width k with determinant power q>0, and Z an N×s group of scalar target columns with arbitrary powers h_j>0 and shifts ξ_j≥0. After regression on X and whitening B's residual, suppose
```math
B=Xu^T+E,\qquad Z=Xb^T+Y,\qquad
\mathrm{Cov}(E_i,Y_i)=\ell c^T,
\quad \|\ell\|=1,
\quad \mathrm{Cov}(E_i)=I_k,
\quad \mathrm{Cov}(Y_i)=S\succ0.
```
Joint residual SPD is equivalent to η=c^T S^{-1}c<1. Let K=S^{-1}, d_c=Kc, d_b=Kb. After an optional common signature congruence in the scalar variables (leaves their squared norms invariant), suppose K has nonpositive off-diagonal entries. On each connected component of its off-diagonal graph, require the nonzero entries of d_c to have one sign, and independently the nonzero entries of d_b to have one sign. Their signs need not agree with one another or between disconnected components. In particular **if scalar residual columns are mutually independent (S diagonal), no sign restriction on b or c is needed.**

At N≥max(k,2), the function
```math
x\longmapsto E\left[D_B^q\prod_{j=1}^s(\xi_j+\|Z_j\|^2)^{h_j}\,\middle|\,\|X\|^2=x\right]
```
is nondecreasing for all positive real powers. Whenever at least one regression loading is nonzero it increases strictly in values, by the same analyticity/nonconstant argument as in the one-scalar theorem. If the residual cross block is zero, mutual scalar correlations need not satisfy these restrictions: conditional factorization and the scalar circle theorem already suffice. Rank-one first-block active loading compression also transfers this result to a wider conditioning Gram. For a nonzero residual cross block of rank two or more the argument below does not apply.

## 1. Positive resolvent criterion, necessary and sufficient within the M-matrix class

Let K SPD with nonpositive off-diagonal entries. For a real vector d define the transform on diagonal A=diag(a_1,…,a_s)≥0
```math
Q_d(A)=d^T(K+2A)^{-1}d.
```
Then Q_d is the Laplace transform of a positive finite measure on the nonnegative orthant **if and only if** the nonzero d entries have a common sign on every connected component of K's off-diagonal graph.

For sufficiency write K=D−W with D positive diagonal and W entrywise nonnegative, zero diagonal. Since K is SPD and W is nonnegative symmetric, the top eigenvalue and spectral radius of D^{-1/2} W D^{-1/2} are <1. The same holds after replacing D by D+2A (entrywise decrease in the normalized nonnegative matrix). The inverse entries have the absolutely convergent path expansion; a path i_0,…,i_m contributes
```math
d_{i_0}d_{i_m}\prod_{r=0}^{m-1}W_{i_r i_{r+1}}
\prod_{r=0}^{m}(D_{i_r i_r}+2a_{i_r})^{-1}.
```
All weights are nonnegative by the sign condition. Each reciprocal is a one-coordinate exponential measure's Laplace transform ((1/2)e^{-D_{ii}t/2} dt in its coordinate, mass 1/D_{ii}). Their products are multivariate convolution transforms. Summing positive path measures is justified since total mass at A=0 is Q_d(0)=d^TK^{-1}d finite.

For necessity, if a connected component has opposite-sign nonzero entries, choose a pair of such endpoints of **minimum graph distance** L, and a shortest path between them. Its interior d entries vanish: any nonzero interior with either sign gives a closer opposite-sign pair. The induced path is chordless by minimality of path length. Send every Laplace variable outside the selected path to infinity. If Q_d had a positive representing measure, the limiting transform would still be positive (restrict that measure to all outside coordinates zero). By Schur inversion its limit is exactly Q for the principal submatrix K_path with d supported only at its two opposite-sign endpoints. Let u_i=(D_{ii}+2a_i)^(-1) on this path, and expand the resolvent as a convergent power series near all u=0. The mixed derivative in all L+1 coordinates annihilates monomials not visiting every vertex. The lowest surviving degree before differentiation is L+1; its only contributions are the two oriented walks traversing the shortest path once, with coefficient 2d_start d_end ∏W_edges<0. The sign-adjusted mixed derivative of this term is negative when all a_i=R→∞, of order R^{-2(L+1)}. All higher total degrees are smaller by at least a factor O(R^{-1}); termwise differentiated convergence holds in a neighborhood of u=0. This violates complete monotonicity. Therefore the sign condition is necessary for the positive-measure **resolvent** assertion under K's M-matrix assumption. This necessity is not a necessary condition for the final conditional product comparison.

Concrete obstruction: S=[[1,1/2],[1/2,1]], d=(1,−1). At A=0, ∂_{a_1}∂_{a_2}Q_d=8(Sd)_1 S_{12}(Sd)_2=−1<0. Thus a sign-mixed direction fails the positive-measure method even though S itself is an inverse M-matrix. This is related to known infinite-divisibility restrictions of noncentral Gaussian squares; no counterexample to the desired Wishart inequality follows merely from it.

## 2. Path compound-Poisson interpretation

For a nonzero d satisfying the condition, let ρ_d be the positive measure with transform Q_d, mass m_d=d^T S d. Replacing d by |d| in each component leaves the measure unchanged. A sample from ρ_d/m_d can be obtained by a finite killed Markov path: set h=K^{-1}|d|, start at i with probability |d_i|h_i/m_d, then kill at i with probability |d_i|/(D_ii h_i) or jump to j with probability W_ij h_j/(D_ii h_i). These probabilities sum to one by Kh=|d|. At each visited vertex i add an independent exponential hold time of mean 2/D_ii to that coordinate of the jump vector. Components with m_d=0 are not visited. Telescoping the transition weights gives the normalized path measure above; absorption is almost sure by the finite path measure normalization.

For T=2A(I+2SA)^−1=K−K(K+2A)^−1K,
```math
b^TTb=m_{d_b}-Q_{d_b}(A),\qquad
P=1-c^TTc=1-\eta+Q_{d_c}(A).
```
Thus P is a probability Laplace transform (mass 1−η at zero plus ρ_{d_c}). The transform exp(−t b^TTb/2) corresponds to a compound Poisson process with rate m_{d_b}/2 and jumps ρ_{d_b}/m_{d_b}, evaluated at process-time t≥0. If b=0 use identically zero process. Its jumps lie in the nonnegative orthant and it couples coordinatewise increasingly in t.

## 3. Transfer the one-scalar Poisson–Beta proof

Tilt the scalar target columns by exp(−tr(A Z^TZ)). The B residual covariance is I−(c^TTc)ℓℓ^T, determinant P; its loading is u−ℓ c^TTb. The scalar normalization is det(I+2SA)^(-N/2) exp(−x b^TTb/2). Decompose u_∥=ℓ^Tu and L_⊥=||u||²−u_∥². The wide determinant conditional transform divided by its central moment is therefore
```math
\det(I+2SA)^{-\nu}e^{-x b^TTb/2}P^q f_{\nu,q}(y+z),
\quad y=x(u_\parallel-c^TTb)^2/P,\quad z=xL_\perp,\quad \nu=N/2.
```
Exactly the earlier rank-one noncentral determinant and Poisson–Beta dimension splitting apply (the Laplace variable is now multivariate). To define μ_{q,v,x}, take a scalar N-vector G of standard variance jointly with s-vector row residuals H having row covariance S and cross covariance c, then use mean shifts √(vx)u_∥ and √(vx)b in the first physical row. Weight by the norm squared U of shifted G to power q, normalized by its central moment. The scalar-column norm vector T_v consists of the s shifted H squared norms plus the independent compound Poisson vector at process-time (1−v)x. Its transform is
```math
L_{q,v,x}(A)=\det(I+2SA)^{-\nu}e^{-x b^TTb/2}P^q f_{\nu,q}(v y).
```
For q>0,N≥2 the q−1 normalized scalar weight is integrable. The identity −∂_v[v^{-q}L_{q,v,x}]=qv^{-q-1}P L_{q-1,v,x}, unchanged, again gives a **positive multivariate measure difference** by convolution and uniqueness of Laplace transforms, because P is a positive probability transform. Thus v^{-q}∫φ dμ decreases in v for any nonnegative Borel φ.

The exact Poisson mixture and Beta reweighting from the all-real scalar theorem:
```math
\sum_{j\ge0}\Pr(\mathrm{Pois}(xL_\perp/2)=j)
E_{W_j\sim\mathrm{Beta}(\nu+q,j)}[W_j^{-q}\mu_{q,W_j,x}],
\qquad W_0=1,
```
represents the conditional scalar norm vector weighted by the original wide determinant, normalized by its central power moment. For the product of positive shifted scalar powers, the j terms are increasing in j because the Beta coordinates decrease in j. At each fixed W_j the term is increasing in x because the shifted scalar-vector compound process is coordinatewise increasing and, fixing the extra vector, all scalar norm power factors (including effective G) obey the two-circular-direction subharmonic comparison, regardless of the correlations within the Gaussian residual family. Coupling the final Poisson count in x proves the theorem.

## Checks and literature

Path-transform replay uses nonnegative finite sums with explicit geometric tail error, exact rational mixed derivative counterexamples and a nontrivial correlated S with independent simulation of the vector compound Poisson representation. The scalar proof is not restricted to integer q or h. A path condition failure is only failure of this measure argument, not of Q6.2.

Nathalie Eisenbaum, [arXiv:1402.6160](https://arxiv.org/abs/1402.6160), Introduction, reviews the connection of infinitely divisible *centered* squared Gaussian processes with M-matrices and Markov Green functions (Griffiths, Bapat, Eisenbaum–Kaspi, Vere-Jones). Marcus and Rosen, [arXiv:0806.3188](https://arxiv.org/abs/0806.3188), give noncentral Gaussian square infinite-divisibility criteria with nonzero means. Those are closely related to the resolvent/compound-Poisson ingredient; our conditional weighted Beta/Poisson argument combines it with rank-one residual wide Gaussian regression and positive derivative measure. We do not claim that the M-matrix resolvent ingredient itself is unprecedented. Wang [arXiv:2611.40994v1](https://arxiv.org/html/2611.40994v1), Q6.2/Q6.3 concerns arbitrary SPD covariance, so the sign and rank structure of our theorem must be preserved. Zhao [arXiv:2612.13579v1](https://arxiv.org/html/2612.13579v1) discusses grouped covariance comparisons and rank-one observed cross blocks, not the present fixed-covariance conditional norm order. No absolute novelty claim.
