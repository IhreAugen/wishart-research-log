# A finite symbolic conditional-value order at two rows

2026-12-29, third-block diagnostic. This is a determinant-*value* conditional comparison, stronger than the upper-tail statement but only established in this exact finite scalar-exponent range. It is distinct from conditioning on a full Gram matrix (Wang Q6.2).

For N=r=k=2, f not specified, first wide determinant D=det(A^T A), second wide determinant D_B of exponent one, and scalar exponent integer h in {0,1,2,3,4,5,6}, the conditional moment E[D_B R^h | D] has a continuous nondecreasing version as a function of D (all SPD row covariances). This is proved by a finite exact symbolic certificate rather than a covariance fixture scan. The arbitrary-real h extension of this conditional-value statement remains open. It is not necessary for the more general integrated comparison in increasing_first_test.md.

Use the two-row Gaussian gap representation, with D=G², G~Exp(1), and under normalized D^alpha tilt G~Gamma(1+2alpha,1). Any integer power scalar target and the unit wide target yield a conditional polynomial in G: expand the complex mean columns (including residuals) and average their two independent phases, then integrate the independent minimum T and ordering. The total degree is at most k+h. See verify_increasing_first.py for an independent direct computation including arbitrary residual correlations.

Let d=2alpha and J be the linear mapping taking a polynomial in d to its gap-value polynomial, uniquely defined by the gamma moment basis. Since E_d[G^l]=(1+d)_l, each polynomial has a unique preimage; multiplication by d obeys

```math
J[d p(d)](x)=(x-1)J[p(d)](x)-x\partial_x J[p(d)](x).
```

This identity follows by gamma integration by parts, and can also be verified on each monomial x^l. Use the mixed determinant formula with weights a_0=2,a_1=2+d,a_2=(2+d)(1+d), with J(a_0)=2,J(a_1)=x+1,J(a_2)=x². For integer h>=0 define X,U,V,W as the scalar h-moments of the gamma convolution measures described in the earlier coefficient proof; X_minus denotes X with d replaced by d-2. They have the polynomial forms

```math
X=2^h\sum_{l=0}^h \binom hl (1+d/2)_l(-d/2)_{h-l}\rho^{h-l},
```

and U,V,W shift the first shape, second shape, or both by one, respectively. This is a formal expansion of the Laplace transform at zero, valid also when an individual gamma shape in this expression is negative (the actual scalar measure is positive as in the earlier proof).

For each j=0,1 and da=a_{j+1}−a_j, define the derivative coefficient matrix using the rank-two decomposition:

```math
C_j=\partial_x J[a_j X+\rho {\rm da}X_{\rm minus}],\quad
A_j=\partial_x J[a_j U+\tau {\rm da} W],\quad
E_j=\partial_x J[{\rm da} V],\quad \tau=1-\rho.
```

The 2-by-2 derivative matrix has diagonal C_j,A_j and off-diagonal -sqrt(rho tau) E_j. The script [gap_derivative_certificate.py](../../reproduce/2026-12-29-minimal-rows/block3/gap_derivative_certificate.py) computes its polynomials exactly for the seven h values, and proves positivity on x>0, 0<rho<1 as follows. In each coefficient of each power of x, factor out its maximal nonnegative powers of rho and 1−rho. Express the remaining polynomial in rho in the Bernstein basis of its intrinsic degree. All resulting Bernstein coefficients for A_j and C_j A_j−rho tau E_j² are nonnegative, with A_j strictly positive in the interior (at least one positive coefficient). Thus both matrices are PSD. A stronger requirement that every Bernstein coefficient of C_j itself be nonnegative fails already at h=1, while the PSD criterion still succeeds. This is a failure of a sufficient representation, not of positivity. For P and W terms the same coefficient test on the derivatives of J(a_j X) (j=0,1) and J(a_1 U) succeeds; rank V_0<=1 when scalar loading nonzero. All conditional derivative contributions are then nonnegative by the Schur coefficient PSD bounds. Endpoints x=0 are by continuity. When rho=1, no scalar loading, all J(a_j) are nondecreasing polynomials and the scalar-Laplace expansion simplifies with positive coefficients, so the conclusion follows directly. Hence E[D_B R^h | G=x] nondecreasing, and D=x² is monotone in x>=0.

The script checks all polynomial coefficients symbolically, not sample points; exact fractions are in gap_derivative_certificate.json, including the failed C-only test. The theorem holds for the stated finite set of h values independently of the arbitrary-f upper-tail result. We have not proven a coefficient pattern for all powers h or all dimensions. Do not infer general pointwise conditional order from the integrated general theorem.
