# Positive elementary-minor heat recurrence for integer noncentral determinant powers

2027-01-01 first block. A reusable exact symbolic method discovered while replacing brute-force Wick expansion in adjacent-width proofs. This computes ordinary noncentral determinant moments; it does not by itself prove a conditional product inequality.

Let M be an N by l deterministic real matrix, G independent standard-normal entries, N>=l, and e_i=e_i(M^TM), e_0=1, e_{>l}=0. Let Delta be the ordinary Euclidean Laplacian over all N*l entries. For integer p>=1, Gaussian convolution on a polynomial is the finite heat expansion

```math
E\det((G+M)^T(G+M))^p=\exp(\Delta/2)e_l^p.
```

The following identities close the computation entirely in elementary symmetric polynomials:

```math
\Delta e_i=2(N-i+1)(l-i+1)e_{i-1},
\qquad
\nabla e_i\cdot\nabla e_j
=4\sum_{b=0}^{\min(i,j)-1}(i+j-1-2b)e_{i+j-1-b}e_b.
```

For i=0 the derivative is zero. The Laplacian of e_i follows directly from Cauchy-Binet: it is a sum of squared i-minors of M. The determinant of each submatrix is separately affine in every entry, so the Laplacian of its square is twice a sum of squared (i-1)-cofactors. A particular (i-1)-minor occurs once for each choice of an additional row and column, giving the factor (N-i+1)(l-i+1).

For the second identity use orthogonal bi-invariance and evaluate at a rectangular diagonal M with squared singular values lambda_r. The first derivatives along diagonal entries are 2 sqrt(lambda_r) e_{i-1}^{(r)}, where the superscript removes lambda_r, and all off-diagonal derivatives vanish. This proves the gradient product equals 4 sum_r lambda_r e_{i-1}^{(r)}e_{j-1}^{(r)} on the dense positive distinct-singular-value locus, and hence everywhere as a polynomial. Put E(t)=prod_r(1+t lambda_r). The double generating series of that sum without the factor 4 is

```math
E(t)E(s)\sum_r\frac{\lambda_r}{(1+t\lambda_r)(1+s\lambda_r)}
=\frac{tE'(t)E(s)-sE'(s)E(t)}{t-s}.
```

Grouping a>b in the numerator gives (a-b)e_a e_b times (t^a s^b-t^b s^a)/(t-s); this difference quotient is a finite sum of monomials with unit coefficients. Matching t^{i-1}s^{j-1} gives the displayed identity. In particular the coefficients are nonnegative.

For a product of p elementary factors, apply the product Laplacian over each single factor and each unordered pair of factors (with the factor 2 for the pairwise gradient). On an index multiset I=(i_1,...,i_p), the transition rules are therefore

- replace i_r by i_r-1 with coefficient 2(N-i_r+1)(l-i_r+1);
- for each unordered pair r,s, replace (i_r,i_s) by (a,b) with a=i_r+i_s-1-b, 0<=b<min(i_r,i_s), and coefficient 8(a-b). Discard a>l.

Every transition decreases sum of indices by one; after k transitions divide successively by 2k to implement the heat expansion. All coefficients are nonnegative, and after p*l transitions there is no remaining degree. Sorted multisets give a finite canonical dictionary indexed by at most binom(l+p,p) states; this removes entrywise Wick blow-up. For p=2 there are only (l+1)(l+2)/2 states. For all integer p the central constant is the known product of Bartlett moments prod_{j=0}^{l-1}prod_{i=0}^{p-1}(N-j+2i). For p=1 and N=l this reduces to sum_i (l-i)!e_i, exactly Appendix A.3, Lemma A.1 of Mathias Drton, Helene Massam and Ingram Olkin, [Moments of minors of Wishart matrices, arXiv:math/0604488](https://arxiv.org/pdf/math/0604488), Ann. Statist. 36 (2008). That paper also references Muirhead Theorem 10.3.7 for general noncentral determinant powers in matrix-hypergeometric language; the recurrence provides a concrete elementary basis and positive transition implementation, not a claim to first evaluation of the moments. The correction [Drton–Goia arXiv:1208.3360](https://arxiv.org/pdf/1208.3360) concerns Theorem 5.7 off-diagonal minor variances, not the cited Lemma A.1.

Validation: recurrence agrees exactly with independent raw Gaussian Wick polynomials for four active widths, p=2, with N=l+1; zero-degree constant and positivity checked through l=20 for p=2, and 40 N=l+1/p=1..4 cases through l=10, plus 48 direct noncentral chi-square integer polynomial checks. See noncentral_heat_recurrence.py and noncentral_heat_integer.py.

## Specialization: arbitrary integer wider p and arbitrary real smaller q at width 2

This yields another simple symbolic tool directly relevant to the remaining critical (1,3,2) problem. Take any integer p>=1 on the wider Gaussian block and q>0 real on the width-two smaller block. Use canonical reduction to active width 2. After tilting the smaller Gram by its determinant power q, its shape is d=N+2q. Each term of the noncentral moment polynomial is e_1^a e_2^b with a+b<=p. With mean matrix equal to C times diag(sqrt(lambda_i/(1-lambda_i))), expand e_1^a by the binomial theorem. Its term with powers i,j (i+j=a) has joint Gram readout G_{11}^i G_{22}^j det(G)^b. Tilt again by det(G)^b, shifting to degrees d+2b. The two diagonal entries under identity-scale Wishart are independent chi-squares even for real degrees; hence

```math
E[G_{11}^iG_{22}^j\det(G)^b]
=\left[\prod_{h=0}^{1}\prod_{k=0}^{b-1}(d-h+2k)\right]
\left[\prod_{k=0}^{i-1}(d+2b+2k)\right]
\left[\prod_{k=0}^{j-1}(d+2b+2k)\right].
```

Multiplying back prod(1-lambda_i)^p cancels denominators and gives finite normalized central joint polynomial for every integer wider p and arbitrary real q, including at the three-row singular combined sample shape. The homogeneous elementary-basis expansion is straightforward by triangular elimination. The script central_integer_l2.py constructs exact symbolic q formulas through p=6, directly checks q=0 independence, q=1 known unit-target formula for each p, and p=2 full previous independent central polynomial equality. It is not a proof of scalar-conditioned order for p>=3. At p=3 the inactive-loading difference contains a quartic in active loadings in its first-order term, rather than the quadratic Schur test solved at p=2; this is a precise next discriminator for research rather than another broad exponent grid.
