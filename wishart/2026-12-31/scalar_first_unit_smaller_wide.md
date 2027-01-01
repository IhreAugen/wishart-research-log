# Scalar-first with two determinant targets, one of unit power: the unequal-width minimum

2026-12-31 second block, analytic extension subject to independent review. Let first block be scalar X and the other blocks B,C have widths k,l, with positive exponents q,1 respectively, and N independent real Gaussian rows. Assume N≥max(k,l), N≥min(k,l)+1, arbitrary SPD residual covariance and arbitrary regression loading (the proof below was strengthened in block 3 using the additional rank bound). Then the conditional expectation E[det(B^T B)^q det(C^T C)|X^T X=x] is nondecreasing in x≥0. In particular every unequal saturated pair is covered if **either** target exponent is one, including the adjacent case with either smaller or larger unit target. Equal saturated widths are excluded and have the sharp obstructions in the companion note. When both target powers are nonunit the adjacent saturated case (both widths at least two) remains open.

## 1. Exact rank-one covariance scale formula

Write residual row covariance M with marginal blocks V,W and cross X_c, and Gaussian rank-one regression vector (u,b). Put T=X_c^T V^{-1} X_c, R=W−T>0, A=u^T V^{-1}u, δ=b−X_c^T V^{-1}u. Let ν=N/2 and γ_j=(2q)_j/(N falling j), where the numerator is rising, γ_0=1. For a degree≤l polynomial in z define the linear functional ℒ by ℒ(z^j)=γ_j. With H(M)=E[D_B^q D_C], the exact two-target unit determinant moment is, for a positive normalization K independent of V,W,T,
```math
H(M)=K\det(V)^q\,\mathcal L\det(W+zT).
```
Indeed whiten and diagonalize the generalized eigenvalues λ_i of T relative to W. Under the B determinant tilt, its Gram has N+2q degrees of freedom. Conditional C columns are independent residual Gaussian columns of variances 1−λ_i, plus means in mutually orthogonal loading coordinates of B (zero for null λ). Expand the squared exterior product in the subset I of mean columns; cross terms vanish by independent centered noise, and successive independent Gaussian projections contribute (N−|I|) falling (l−|I|). The expected squared volume of the B mean subset is (N+2q) falling |I| times ∏_I λ_i under the tilted Gram. Relative to the N falling l baseline, the resulting symmetric multiaffine polynomial has coefficient γ_j on each degree-j monomial: this is the j-th forward difference at zero of (N+2q) falling r/(N falling r), by the falling factorial Vandermonde identity. For rank T<l use only nonzero subsets; the same formula holds. No distribution for a full (k+l)-wide Gram under N<k+l is needed.

Under rank-one covariance increment s(u,b)(u,b)^T, det V_s=det V(1+sA); W_s=W+sbb^T; the new residual Schur complement is R_s=R+sδδ^T/(1+sA). Thus T_s=T+sbb^T−sδδ^T/(1+sA). Define F(z)=W+zT and D_2(F;v,w)=the coefficient st in det(F+s vv^T+t ww^T), nonnegative coefficientwise in z whenever W,T≥0 (mixed discriminants). Put
```math
\begin{aligned}
P_0&=\mathcal L\det F,&P_1&=\mathcal L(1+z)b^T\mathrm{adj}(F)b,\\
Q_0&=\mathcal L z\delta^T\mathrm{adj}(F)\delta,&
Q_1&=\mathcal L z(1+z)D_2(F;b,\delta).
\end{aligned}
```
Then dividing H(M_s) by K det V^q gives
```math
(1+sA)^q\left[P_0+sP_1-\frac{s(Q_0+sQ_1)}{1+sA}\right].
```
For A>0 define c=P1/A−Q1/A², d=Q0/A−Q1/A². Algebra gives P0(1+sA)^q+c[(1+sA)^{q+1}−(1+sA)^q]−d[(1+sA)^q−(1+sA)^{q−1}].

## 2. Invert the scalar radius mixing and examine each Poisson coefficient

For any r>−ν define f_r(w)=E[(χ²_N(w))^r]/E[(χ²_N)^r] (noncentrality w). Gaussian radius mixing gives E[f_r(s A χ²_N)]=(1+sA)^r. The genuine conditional moment ψ(x), divided by the same K det V^q, has precisely the rank-one scale transform above, since integrating the radius of X with covariance scale s adds the stated rank-one covariance to target rows. By uniqueness of the Laplace transform (gamma radius density, all s>0), and continuity in x of both sides,
```math
\psi(x)=P_0 f_q(Ax)+c[f_{q+1}(Ax)-f_q(Ax)]
          -d[f_q(Ax)-f_{q-1}(Ax)].
```
The r=q−1 function is defined since ν≥1 and q>0. The Poisson mixture derivative f'_r(w)=r/N times the normalized noncentral moment for degrees N+2, power r−1, is valid here for r=q−1 too. Its coefficients after removal of e^{−w/2} follow from the rising factorial moments at Poisson count j. Consequently the sign of the derivative in w=Ax is controlled coefficientwise by the following numbers, each multiplied by a strictly positive normalization:
```math
P_0+\alpha_j c-\beta_j d,\quad
\alpha_j=\frac1q+\frac{(q+1)j}{q(\nu+q)},\quad
\beta_j=\frac1q+\frac{(q-1)j}{q(\nu+q+j-1)}.
```
In fact f'_q(w)=q/N e^{−w/2} Σ_j [(ν+q)_j/(ν+1)_j] (w/2)^j/j!. Both α_j≥β_j>0 for j≥0 with ν≥1. This follows from α−β=j[jq+j+2ν+q−1]/[q(ν+q)(j+ν+q−1)] and β=(ν+q−1+qj)/[q(ν+q+j−1)].

## 3. Reduce to a one-variable rational bound

Whiten W to identity. Set m=X_c^T V^{-1}u/√A, t=b/√A, and T'=T−mm^T≥0, F'=I+zT'. Then mm^T≤I−T', with all eigenvalues λ_i of T' in [0,1). The crucial additional rank bound is rank(T')≤k−1: T'=X_c^T V^{-1/2}(I−ee^T)V^{-1/2}X_c for the unit vector e=V^{-1/2}u/√A. In particular, when the unit-power target has larger width l=N>k, this guarantees enough zero eigenvalues of T' to reach the same minimum row count. By the same rank-two determinant expansion, using D_2(F';t,t−m)=D_2(F';t,m),
```math
\begin{aligned}
P_0&=\mathcal L[\det F'+z m^T\mathrm{adj}(F')m],\\
c&=\mathcal L[(1+z)t^T\mathrm{adj}(F')t],\\
d&=\mathcal L[z(t-m)^T\mathrm{adj}(F')(t-m)-zD_2(F';t,m)].
\end{aligned}
```
The last mixed term in d can be dropped for a lower bound on P0+α c−β d, because its coefficients and β are nonnegative. In the eigenbasis of T' define
```math
A_i=\mathcal L\prod_{r\ne i}(1+\lambda_r z),\quad
B_i=\mathcal L z\prod_{r\ne i}(1+\lambda_r z),\quad
r_i=\frac{B_i}{A_i},\quad P'=\mathcal L\det F'=A_i+\lambda_i B_i.
```
The remaining quadratic is
```math
P'+\sum_i\{B_i m_i^2+\alpha(A_i+B_i)t_i^2-\beta B_i(t_i-m_i)^2\}.
```
Complete the square in t_i (coefficient α A_i+(α−β)B_i>0). It is bounded below by
```math
P'-\sum_i m_i^2B_i\left[\beta-1+\frac{\beta^2r_i}{\alpha+(\alpha-\beta)r_i}\right].
```
We show r_i [β−1+β² r_i/(α+(α−β)r_i)]≤1. First r_i≤q because γ_j is log-convex (the consecutive ratio (2q+j)/(N−j) increases). Holding other eigenvalues fixed, varying one λ makes r_i=(B+λ C)/(A+λ B), with AC≥B² by Cauchy–Schwarz applied to γ's log-convexity and nonnegative polynomial coefficients. Hence r_i maximized when all **nonzero** other eigenvalues are increased to one. Their number j_*=rank(T' without eigenvalue i) is at most min(l−1,k−1). Vandermonde gives the ratio at that point as 2q/(N−j_*)≤q, because N≥min(k,l)+1. (Without using the extra rank bound, this would only give N≥l+1.) The left side is convex in r on [0,q] (r²/(α+(α−β)r) is convex), so its maximum is at 0 or q. At 0 it is 0. At q the gap from 1 factors exactly:
```math
1-q\left[\beta-1+\frac{\beta^2q}{\alpha+(\alpha-\beta)q}\right]
=\frac{j(j+\nu)(q+1)^2}
 {j^2(q+1)^2+j(3\nu q+2\nu+2q^2-1)+(\nu+q)(\nu+q-1)}.
```
The denominator is strictly positive for ν≥1, q>0, j≥0; the gap is nonnegative.

Therefore each B_i bracket ≤ A_i. Since Σ m_i²≤1 (indeed mm^T≤I−T'), and P'≥A_i, the completed-square lower bound is ≥0. Under strict SPD, mm^T<I−T' and in particular ||m||²<1, giving strict positivity. Thus every coefficient is positive, proving strict increase when A>0. For A=0, B is unshifted and C has rank-one mean; fix B and average the sign of centered residual law. The squared exterior product of C with the update is quadratic in the scalar amplitude, and its averaged x coefficient is the squared norm of the linear exterior-product derivative weighted by D_B^q≥0; monotonic, strict if b≠0. All events of rank deficiency have probability zero for these widths under SPD.

## 4. Consequences and scope

This extends the scalar-first arbitrary powers (1,k,1) theorem in the second target width for one unit exponent, and improves the unequal-saturated unit-unit polynomial inference. In block 3 the rank(T')≤k−1 refinement extended the earlier unit-smaller argument to **either** unit target at unequal saturated widths. Together with rank compression (if k≥l+2, the max-width target's cross covariance to first scalar and smaller target has rank ≤l+1≤k−1; project unlinked columns first to factor an independent positive central minor moment), all two-target scalar-first unequal widths are resolved except adjacent widths differing by one, both widths ≥2 and both target exponents nonunit. Rank compression proof must track N correctly: factor inactive *last* columns by conditioning active columns and using their independent isotropic Gaussian law; this contributes a constant depending on N and active width, and does not reduce the active rows. Then N=k≥active max width+1, apply subharmonic comparison.

Compare Genest–Ouimet–Richards arXiv:2409.14512v1 two-minor formula and Wang arXiv:2611.40994v1 Q6.2/6.3; our rank-one scale inversion and positive Poisson coefficient bound go beyond the ordinary joint-moment formula. No general proof for both nonunit adjacent widths is claimed here. This note requires independent mathematical verification before any public claim.
