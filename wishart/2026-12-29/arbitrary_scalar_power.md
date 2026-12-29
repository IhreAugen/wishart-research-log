# A wide-first separation theorem for arbitrary scalar powers

> **Later result on the same date:** See [the full unit-wide-target theorem](full_unit_wide_target.md) for arbitrary positive real first and scalar exponents, including saturated rows. The restricted results below and the failed stronger criteria are retained as derivation history.

29 December 2026, block 2. The main endpoint below resolves the question left by the first block that had unit powers on both wide determinants but an arbitrary positive power on the scalar block. The additional parameter ranges are sufficient conditions, not optimal thresholds.

Let N>=max(r,k,2) iid centered real Gaussian rows have SPD full row covariance partitioned into (r,k,1). Put D_A,D_B for wide determinants and R for squared length of scalar column. Then
```math
E[D_A D_B R^h]\ge E[D_A] E[D_B R^h]\qquad(h>0).
```
This gives all successive separations in the same fixed wide-first order, since the remaining two-block inequality is already known. In particular for equal widths (k,k,1), k>=2, two unit wide exponents and **every** positive real scalar exponent, the exact nondegenerate row count for existence of an order (Wang Question 6.3) is k. The 14 December result proves that scalar-first fails universally at that count. The theorem is about fixed ordering, not universal conditional Loewner monotonicity (Question 6.2).

We also establish the first separation with D_A^alpha instead of D_A, D_B exponent still one, h arbitrary, in the explicit ranges in Section 5. No arbitrary alpha and arbitrary h theorem for all dimensions is claimed.

## 1. Scalar Schur reduction and mixed determinant

As in block 1, let C>0 be the conditional residual covariance of the k+1 targets given the first block, K>=0 the Gram of its regression loading, B=C+K. Normalize the marginal scalar variance B_{**}=1, put rho=C_{**} in (0,1], tau=1-rho. Initially assume tau>0. Define eta=B_{0*}, xi=C_{0*}/sqrt(rho), S=C_0-xi xi^T>0, V=B_0-eta eta^T-S. The Schur complement of the scalar entry in K gives
```math
V\succeq ww^T,\qquad w=(\xi-\sqrt\rho\,\eta)/\sqrt\tau,
\qquad V_0=V-ww^T\succeq0.
```
All these are k-dimensional matrices/vectors; the subscript 0 means the leading wide target.

Let z denote a polynomial indeterminate and s the scalar Laplace variable. Write u=(1+2s)^{-1}, v=(1+2rho s)^{-1}, g=rho+tau u, so u=gv=rho v+tau u v. Block determinant reduction as in block 1 gives conditioned leading covariances C(s)=S+v xi xi^T, B(s)=S+V+u eta eta^T. For the first-block determinant tilt alpha>0, put d=2alpha and let L_d be the linear map on polynomials in z of degree <=k defined by
```math
L_d(z^j)=a_j(d)=(N-j)_{\underline{k-j}}(N+d)_{\underline{j}},
\qquad a_0=N_{\underline k}.
```
The already proved mixed determinant formula gives the scalar Laplace measure
```math
E_\alpha[D_B e^{-sR}]=F_\alpha(s)L_d\det((1-z)C(s)+z B(s)),
\qquad F_\alpha(s)=u^{N/2}g^\alpha.
```
Here E_alpha is normalized tilt by D_A^alpha. See block 1 proof via Cauchy-Binet mean-column expansion; no assumption of positive coefficients of a determinant Laplace ratio.

Define polynomials using M(z)=S+z V_0:
```math
P(z)=\det M(z),\quad A(z)=\eta^T\mathrm{adj}M(z)\eta,
\quad C_w(z)=w^T\mathrm{adj}M(z)w,\quad E(z)=\eta^T\mathrm{adj}M(z)w.
```
Let W(z) be the two-direction minor (coefficient of x y in det(M+x eta eta^T+y ww^T)); for k=1 set W=0. P,A,C_w,W have nonnegative coefficients. For each j the coefficient E_j obeys |E_j|^2<=A_j C_j. Proof: whiten S>0 and diagonalize its PSD V_0 by congruence; adjugate coefficient matrices are PSD since the resulting adjugate is diagonal with products of positive linear polynomials. W has the pairwise wedge-square expansion times products of the remaining positive linear polynomials. These statements include singular V_0.

The crucial cancellation uses two rank-one updates. Relative to M(z), the update in the (eta,w) basis has coefficients eta^2: rho(1-z)v+z u, w^2: z+tau(1-z)v, cross: sqrt(rho tau)(1-z)v. Its 2-by-2 coefficient determinant is exactly z u because u=rho v+tau u v. Therefore
```math
\det((1-z)C(s)+zB(s))=
P+zuW+(\rho v+\tau zuv)A+(z+\tau(1-z)v)C_w
+2\sqrt{\rho\tau}(1-z)vE.\qquad (1)
```
No sign assumptions on eta,w or their overlap. At d=0 all L_0 weights equal a_0, so the baseline is F_0(s)a_0[P(1)+C_w(1)+u(A(1)+W(1))].

## 2. General scalar moment certificate reduced to a scalar 2-by-2 matrix

Define X_alpha,U_alpha,V_alpha,W_alpha as the h-th moments of the scalar random variable with Laplace F_alpha, of that variable plus independent Exp(mean 2), plus independent Exp(mean 2rho), and plus both exponentials, respectively. These are genuine probability transforms for alpha>=0: g^alpha is a positive Laplace transform, since minus log g is the integral of the positive difference of exponential Levy densities (the ratio of two gamma transforms). Equivalently, with v=(1+2rho s)^(-1), F_alpha=rho^(N/2+alpha) v^(N/2)(1-tau v)^(-(N/2+alpha)), a negative-binomial mixture of gamma shapes. Thus one can use either the convolution order in alpha>=0 or the NB mixture. The identity U_alpha=rho V_alpha+tau W_alpha follows from u=rho v+tau uv. For the untilted row shape z0=N/2, U_0/X_0=(z0+h)/z0.

For each degree j<=k-1 put p_j=a_0/a_j(d) in (0,1], lambda_j=(a_{j+1}(d)-a_j(d))/a_j(d)=d/(N-j). Let epsilon_j=1-p_j. Coefficientwise in (1), the P and W contributions to E_alpha[D_B R^h]-E_0[D_B R^h] are nonnegative by convolution in alpha (also a_j(d)>=a_0). The other contributions are weighted by a_j(d) with the matrix certificate
```math
\begin{pmatrix}
X_\alpha-p_j X_0+\rho\lambda_j X_{\alpha-1} & -\sqrt{\rho\tau}\lambda_j V_\alpha\\
-\sqrt{\rho\tau}\lambda_j V_\alpha & U_\alpha-p_j U_0+\tau\lambda_j W_\alpha
\end{pmatrix}.\qquad (2)
```
The entries X_{alpha-1} remain genuine probability moments when alpha>0, N>=2 (if alpha<1, F_{alpha-1}=u^(N/2+alpha-1) v^(1-alpha), a sum of independent gammas with positive shapes). The identity X_alpha=rho X_{alpha-1}+tau V_alpha follows from F_alpha=g F_{alpha-1} and F_alpha v=F_{alpha-1} u. To see (2), collect the coefficients of C_j,A_j,E_j: the former is (a_{j+1}X_alpha-a_0X0)-tau(a_{j+1}-a_j)V_alpha, the second is a_j U_alpha-a0 U0+tau(a_{j+1}-a_j)W_alpha, and the cross is -2sqrt(rho tau)(a_{j+1}-a_j)V_alpha. Because |E_j|<=sqrt(A_j C_j), PSD of (2) proves their nonnegative combination. This is a sufficient per-coefficient condition, not a necessary condition in the original matrix problem.

## 3. A gamma moment inequality

For G with gamma shape z0>0 and scale one and a nonnegative random independent offset Y, let f(x)=E[(x+Y)^h], h>0. Define t=E f(G+Exp(1))/E f(G), s2=E f(G+Gamma(2,1))/E f(G), independent exponentials. Then
```math
t\ge1,\qquad
s_2\ge t[1+\gamma(t-1)],\qquad \gamma=z_0/(z_0+1).\qquad (3)
```
For f(x)=x^h equality in the second formula holds. Proof: positive integration preserves log-convexity of f(e^x) (Hölder), since each (e^x+Y)^h is log-convex. Thus q(x)=x f'(x)/f(x) is nondecreasing, and f itself nondecreasing. Under density proportional to f(x)x^(z0-1)e^-x, gamma integration by parts gives E_f G=z0+E_f q, Var_f G=E_f G+Cov_f(G,q)>=E_f G. The identity follows by the two integrations by parts with test 1 and G; boundary terms vanish by z0>0 and finite moments, also at Y=0. Size-biased gamma shapes give t=E_f G/z0 and s2=E_f G²/[z0(z0+1)]. This proves (3). Scale changes handle gamma scale two.

## 4. Proof with alpha=1 and an interval above it

For alpha>=1, F_{alpha-1}=F_0 g^(alpha-1) is a convolution of Gamma(z0,2) and a nonnegative independent Y. Write x=X_{alpha-1}, t=V_alpha/x, s2=W_alpha/x. Then (3) applies; X_alpha=x(rho+tau t), U_alpha=x(rho t+tau s2), and X0<=x, U0<=x t. Therefore (2) divided by x is bounded below in Loewner order by the matrix with diagonals
```math
\epsilon+\rho\lambda+\tau(t-1),\quad
t\epsilon+\tau(s_2-t)+\tau\lambda s_2,
\qquad \text{off-diagonal }-\sqrt{\rho\tau}\lambda t.
```
Set y=t-1>=0; replacing s2 by its lower bound t(1+gamma y) lowers the second diagonal only. The normalized determinant divided further by t is
```math
\epsilon^2+\epsilon\lambda
+\tau y[\epsilon(1+\gamma(1+\lambda))+\tau\lambda+
\rho\lambda(\gamma(1+\lambda)-\lambda)]
+\tau^2\gamma(1+\lambda)y^2.\qquad (4)
```
So the matrix is PSD if, for every j,
```math
\epsilon_j(2N+2+N\lambda_j)\ge \lambda_j(2\lambda_j-N)_+.\qquad (5)
```
This scalar inequality is independent of h and the covariance.

For alpha=1, lambda_j=2/(N-j). When lambda_j<=N/2 condition (5) is automatic. The only remaining possibilities are N=2,j=1 (epsilon=1/2, lambda=2) and N=3,j=2 (epsilon=7/10, lambda=2). Direct substitution gives strict inequality. Hence alpha=1 works for all N,k,h. Strict separation for tau>0 and h>0 already follows from the j=0 P contribution: P_0=det S>0 and X_alpha>X_0 when the scalar loading variance tau>0. If tau=0 then the scalar loading is zero and all target cross columns agree; the mixed determinant formula reduces to C(s)=S+u eta eta^T, K(s)=K0>=0. Its polynomial coefficients in u have nonnegative differences when alpha>0 and one strictly positive constant if K0 nonzero (mixed term of degree 1 in K0, S>0). Thus the result is strict for K nonzero and equality iff no loading. This handles tau=0 without a singular division.

## 5. Further rigorous parameter regions (not sharp)

(a) For any alpha>=1 satisfying (5) the above proof applies unmodified. A simple sufficient condition using d=2alpha is
```math
2\le d\le\min\{N^2/2,\sqrt{(N^2+2N+2)/2}\}.
```
Indeed j=0 then lambda=d/N<=N/2; for j>=1 epsilon>=d/(N+d), lambda<=d, and lambda(2lambda-N)/(2N+2+N lambda) is increasing when lambda>=N/2. Substitution at lambda=d reduces to 2d^2<=N^2+2N+2. This is deliberately only a sufficient interval, excluding many positive cases of the matrix (2).

(b) If alpha=m is a positive integer, expand g^m as a binomial mixture. With scalar shape z0=N/2 and R_l=(z0+h)_l/(z0)_l, R_0=1, and weights w_l=binomial(m-1,l)rho^(m-1-l)tau^l, we have
```math
X_{m-1}/X_0=\sum_l w_lR_l,\ V_m/X_0=\sum_l w_l R_{l+1},\ W_m/X_0=\sum_l w_l R_{l+2}.
```
Also by the binomial recurrence
```math
(X_m-X_0)/X_0=\sum_l w_l\frac{m\tau}{l+1}(R_{l+1}-1),
\quad
(U_m-U_0)/X_0=\sum_l w_l\frac{m\tau}{l+1}(R_{l+2}-R_1).
```
It suffices in (2) to put p_j=1. The l-th summand of its normalized matrix has A diagonal >=rho lambda R_l, B diagonal tau lambda R_{l+2}+m tau/(l+1)(R_{l+2}-R1), and off-diagonal magnitude sqrt(rho tau)lambda R_{l+1}. Since R_{l+2}-R1>=R_{l+2}-R_{l+1} and
```math
R_{l+1}^2/R_l-R_{l+2}=R_{l+1}h/[(z_0+l)(z_0+l+1)],
```
it is PSD whenever ((N-j)/2)(z0+l)>=l+1. This holds for every j<=k-1,l<=m-1 if k<=N-1. At k=N it also holds if m<=N/2-1 (the alpha=1 result handles N=2,3 separately). Thus arbitrary integer first exponents and arbitrary scalar h are proved in these additional cases, including any r with N>=max(r,k+1). The criterion need not be necessary.

(c) A separate fractional interval alpha in (0,1] follows by negative-binomial tail comparison. Set c=rho^{-alpha}-1. For NB shape z0+alpha versus z0 with common probability rho, the generating function of the nonnegative difference of upper tails at count j is
```math
G_{z_0+\alpha}(v)\frac{(1+b(1-v))^\alpha-1}{1-v},
\qquad b=\tau/\rho.
```
For 0<alpha<=1 the second factor is alpha b times the integral from 0 to 1 of (1+b t(1-v))^(alpha-1). Its power-series coefficients are nonnegative, constant term c. Thus the tail differences dominate c times the NB(z0+alpha) probability masses. Multiplying by positive gamma h-moment increments yields X_alpha-X0>=c(V_alpha-X_alpha). Applying the same argument at scalar shape z0+1 gives U_alpha-U0>=c(W_alpha-U_alpha). Now F_{alpha-1}=u^(z0+alpha-1) v^(1-alpha) is the sum of two positive gamma variables; use (3) with base shape z_*=z0+alpha-1 and additional gamma of scale 2rho. Set x=X_{alpha-1}, t=V_alpha/x, s2=W_alpha/x, gamma_*=z_*/(z_*+1). Taking p_j=1 in (2), its diagonals are at least x rho[lambda+c(t-1)] and x[tau lambda s2+c rho(s2-t)]. Expanding the determinant and using s2>=t[1+gamma_*(t-1)], c>=alpha tau, and s2/t>=1, gives the lower bound
```math
x^2\rho\lambda t(t-1)\frac{\alpha\tau}{z_*+1}
\left[z_*+\tau-\frac{2}{N-j}\right].
```
Hence a covariance-independent sufficient condition is (N-k+1)(N+2alpha-2)>=4. This proves, for example, all 0<alpha<=1 at saturated k=N>=6, and a part of the interval for N=5. It is not a complete fractional-power theorem. At tau=0 use the separate zero-scalar-loading argument of Section 4; strictness for tau>0,h>0 follows from P's positive constant term.

## Sources and scope

H. Wang, *A subharmonicity principle with applications to product inequalities*, arXiv:2611.40994v1, Questions 6.2/6.3, Lemmas 3.1 and 5.2–5.6; G. Zhao, *Joint Responses and Induced Wishart Orders*, arXiv:2612.13579v1, Corollaries 3.1–3.2. Both official records remain v1 at this check. These establish the surrounding regression, two-block inequality, or grouped interpolation under other thresholds; this equal-width critical-row fixed order with both wide exponents unit and arbitrary scalar power is the specific extension, not a new proof of ordinary WPI. The shape-tilted mixed determinant formula is the first research block result today; the scalar Schur rank-two identity, coefficient PSD and gamma variance argument give the new extension. Dec14 proves scalar-first failure at equal widths for all powers; Dec24/25 already give unequal-width scalar-first subfamilies, so unequal-width existence-of-order is not claimed as universally new. The stronger gamma-mixture coefficient test failed in block 1; (2)–(4) replace it, not a claim of positive signed-mixture coefficients or all increasing scalar tests.

## 6. A stronger reduction: all powers of the first determinant whenever the unit target determinant is not saturated

There is a simpler structural resolution of (2) for **every** alpha,h>0 if N>=k+1. It supersedes the narrower integer / fractional sufficient comparisons of Section 5 for this nonsaturated target range. It also reduces the remaining saturated problem to a single coefficient j=N-1.

Fix j<=k-1 with M=N-j>=2. In (2), decreasing p_j to its actual value from one can only increase the two diagonals. To prove the matrix for p=1 and lambda=2alpha/M, apply the one-wide-all-scalar theorem from block 1 to a standard one-column M-row conditioning Gaussian (so its determinant is its squared length), two scalar targets (powers 1,h), and an extra independent Gamma(j/2,scale 2) added to the second target norm squared. This is an allowed random nonnegative offset: condition on the offset, apply block 1, then average.

For arbitrary real eta,w and any epsilon>0 take the 2-by-2 residual/marginal covariance matrices from the Schur construction of Section 1 with scalar S=epsilon and V0=0:
```math
C=\begin{pmatrix}\epsilon+\xi^2&\sqrt\rho\,\xi\\\sqrt\rho\,\xi&\rho\end{pmatrix},\quad
B=\begin{pmatrix}\epsilon+w^2+\eta^2&\eta\\\eta&1\end{pmatrix},
\quad \xi=\sqrt\rho\,\eta+\sqrt\tau\,w .
```
Their difference K is PSD of rank one by the Schur identity. It can therefore be produced by regression on just the first standard Gaussian column. C is strictly PD. The block 1 theorem gives the nonnegative wide-first separation for these two scalar targets. The independent added gamma multiplies both scalar Laplace measures by u^(j/2), giving exactly the full scalar shape N/2 in (2), while the target determinant of width one has weights a0=M,a1=M+2alpha, ratio lambda=2alpha/M. In (1) P=epsilon, A=eta², C_w=w², E=eta w, W=0. The inequality is epsilon(X_alpha-X_0) plus the quadratic form of (2) with p=1 in (w,eta), multiplied by M. Let epsilon decrease to zero, and vary arbitrary eta,w. This proves the matrix PSD. The argument uses only the already proved affine scalar theorem, not a new unproved moment comparison.

Consequently **for any N>=max(r,k+1,2), first determinant exponent alpha>0, one unit wide target exponent, arbitrary scalar h>0 and all SPD covariances**, the fixed wide-first separation holds. The rest of the tail remains the classical two-block separation. Strictness follows as before from the P constant when tau>0 and the nonzero scalar-free loading when tau=0. Q6.3 existence-of-order overlaps earlier unequal-width results in many cases, but this is the fixed wide-first order and covers all exponents in the stated range. When N=k>=2, all coefficients j<=N-2 are similarly covered; only the last coefficient, effective M=1 and p_N-1=N_(falling N-1)/(N+2alpha)_(falling N-1), remains. Its p factor is essential: setting p=1 in that last coefficient matrix does have negative examples. The endpoint alpha=1 and explicit intervals from Sections 4–5 cover a portion of this last coefficient; no complete saturated arbitrary-alpha result is asserted.

## Replays and negative controls

The proof above has been checked by independent truncated determinant-MGF series differentiation with exact rationals for small widths and integer scalar exponents, and gamma binomial moments with rational noninteger scalar exponents in integer-alpha cases. The gamma series (and exact raw moments from block 1) are independent of the rank-two polynomial Schur calculation. 351 exact full matrix certificate / normalized moment comparisons obtained in [verify_scalar_powers.py](../../reproduce/2026-12-29-minimal-rows/block2/verify_scalar_powers.py). An initial unit weight J=0 error in the *test code* was a Python int/int float conversion at a zero-length rising factorial; fixed to Fraction before counting or reporting the exact audit. The main proof is analytic, not inference from tests. [reader_power_example.py](../../reproduce/2026-12-29-minimal-rows/block2/reader_power_example.py) replays the earlier same-SPD (2,2,1) example at h=1/2,1,5/3,4, yielding negative scalar-first normalized covariances and positive wide-first normalized covariances. In particular at h=1/2, normalized by E R^h, the scalar-first difference=-384055793/500000000000 and wide-first=1936464754763/100000000000. The actual covariance multiplies the indicated normalized value by the positive gamma moment. The user can attempt this example before reading the values.

[probe_general_power.py](../../reproduce/2026-12-29-minimal-rows/block2/probe_general_power.py) checked (2) numerically on a fixed 24,624-certificate grid (N up to 16, alpha/h small to large, tau near endpoints, all j) using hypergeometric scalar moments; no negative actual matrices with the correct p_j. This is exploration, not proof for the last coefficient. A false stronger test setting p=1 even at j=N-1 fails on many grid points (one example N=2, alpha=.01, h=30, tau=.001). Do not extend the lower-dimensional scalar argument to M=1. The general first determinant h=1 result of block 1 continues to cover every alpha, including saturated.
