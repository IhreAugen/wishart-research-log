# Asymptotic diagnostic for the remaining Q6.2 derivative
29 December 2026. This is a limiting theorem only, suggesting where to look for negative derivative examples; it does not give the finite-power inequality.

Use four-row derivative representation for n=2 scalar targets. Fix SPD 2-by-2 row covariance C, means scaled as sqrt(T) M with fixed 4-by-2 M (its last two rows may be zero as in the real derivative criterion), and p=1+Ta,q=1+Tb with a,b>0. In the tilted law by R^(p-1)S^(q-1), set X_scaled=X/sqrt(T),Y_scaled=Y/sqrt(T). The density is proportional to exp(T Phi) with
```math
\Phi(U)=a\log\|U_1\|^2+b\log\|U_2\|^2-
\frac{1}{2}\mathrm{tr}[(U-M)C^{-1}(U-M)^T].
```
At any global maximum U, both column norms are positive and the Hessian is nonpositive. There is a unit row-space vector v orthogonal to both columns U1,U2 since row dimension four>2. For the matrix direction v w^T with w any real pair, the Hessian inequality gives exactly
```math
C^{-1}-\mathrm{diag}(2a/\|U_1\|^2,2b/\|U_2\|^2)\succeq0,
\qquad\text{hence}\quad
\mathrm{diag}(\|U_1\|^2/(2a),\|U_2\|^2/(2b))\succeq C.
```
No sign of cross covariance required. Phi tends to -infinity at either column zero or at infinity. Its maximizing set is compact; Laplace concentration (compare a small open neighborhood of a maximizer with a compact sublevel complement and the Gaussian tails) and uniform integrability of squared column norms show that any subsequential limit of the scaled moment vector is a mixture of values at its maxima. The diagonal matrix inequality is affine in the squared norms, hence holds for every such moment limit. Consequently all limiting derivative matrices satisfy
```math
\liminf_{T\to\infty}\lambda_{\min}(\mathrm{diag}(E_*R/(2p), E_*S/(2q))- C)\ge0.
```
For unit marginal variances this is exactly the normalized limiting PSD derivative criterion (up to congruence and rearranging the two diagonal factors). A negative finite derivative can still approach zero from below. No strict finite bound follows, and this argument does not cover one exponent fixed while the other grows, covariance tending to singularity with T, or negative-power tilted exponents. The lesson is that simply making both positive powers large with proportionally scaled means may lead to limiting PSD, so the informative search targets delicate asymptotic degeneracy or the mixed-power case. Earlier integer binary form proof remains the actual finite result.

Compare Wang Q6.2, arXiv:2611.40994v1, and our Dec27 exact 4-row derivative identity. This diagnostic uses only Laplace concentration and Hessian positivity at the saddle, not a new finite-scale proof.
