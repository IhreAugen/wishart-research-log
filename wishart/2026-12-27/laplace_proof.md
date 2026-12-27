# Rank-one loadings: a scalar Laplace reduction and two fractional-power theorems (2026-12-27, first block)

**Historical route:** the later [Poisson-split theorem](elementary_theorem.md) supersedes the limited cases of this note. Retained to document the failed/restricted approach.

Independent Dot free exploration. This is a partial answer to Wang, arXiv:2611.40994v1, Questions 6.2 and 6.3, not a claim to have solved the full open problems. Real Gaussian rows, not a continuous-shape extension. All widths below refer to nondegenerate Gram determinants.

## Claim and normal form

Let n≥k≥2. After conditioning on a scalar block of squared length x and applying row rotations, block whitening and a column rotation, the two remaining blocks can be represented as

- A = V + sqrt(x) e l^T, with independent standard normal entries V in R^(n×k), ||l||² = a²+c², l parallel component a along its first column and orthogonal component of length c;
- B = rho V_1 + sqrt(v) E + b sqrt(x) e, E independent standard normal in R^n, 0≤rho<1, v=1-rho², and e a fixed unit row-space direction.

The determinant exponents are p,q>0, with p on det(A^T A), q on ||B||². Positive marginal scales do not matter. Set alpha=n/2, d=b-rho*a, A0=(a²+c²)/2. We establish:

1. For arbitrary loadings and residual covariance, **0<p≤1 and 0<q<1**, the conditional product moment is nondecreasing in x (also q=1 by the constant-generator limit). In particular this covers the two-row (2,1,1) problem over the full fractional unit square, not only the earlier special covariance families.
2. For **all p,q>0**, if |d|≤sqrt(v)|b|, the conditional moment is nondecreasing. Also for all p,q>0, the same holds if (a-rho*b)*rho*b≥0 (including b=0 and rho=0). With b>0,rho>0, the union of these two regions covers a≥rho*b/(1+sqrt(v)). Simultaneously flipping a,b gives the corresponding opposite sign convention.
3. Additional aligned case: for 0<p≤1 and q≥1, a*rho*b≥0 suffices. In all cases a nonzero perpendicular load c is allowed, including genuinely full-rank augmented loadings. These are not all arbitrary SPD/all positive real exponents.
4. Scalar-first successive separation follows in each proved range for any positive exponent of the scalar conditioner: use independent-copy covariance between x^h and the nondecreasing conditional product, followed by Wang Lemma 5.2's two-block comparison. Other orderings and all exponents remain unresolved.

## Exact transform

Put L=(1+2s)^(-1), v_s=v+rho² L, beta=b² s L, beta_d=d² s/(1+2*v*s), and eta=(c²+(a-rho*b+rho*b*L)²/v_s)/2. In particular

    eta = A0 - beta + beta_d >= 0.

Define C_{alpha,p}(s)=v_s^p (1+2s)^(-alpha), H_{p,alpha}(z)={}_1F_1(-p;alpha;-z), and N=E det(V^T V)^p = product of the central chi-square moments with n,n-1,...,n-k+1 degrees of freedom.

The exact normalized Laplace transform of the determinant-weighted B-square law is

    M(s,x) = N^(-1) E[det(A^T A)^p exp(-s ||B||²)]
           = C_{alpha,p}(s) exp(-beta*x) H_{p,alpha}(x*eta).

Proof: tilt the joint Gaussian by exp(-s||B||²). The Gaussian normalization is (1+2s)^(-alpha) exp(-beta*x). The wide residual covariance becomes diag(v_s,1,...,1) and the rank-one mean after whitening has squared length x*(2 eta). Rotate the wide columns so only the first is loaded. Gram-Schmidt gives the product of the independent remaining central chi-square powers and the noncentral chi-square moment of the first column. Its Poisson mixture gives H=e^{-z} sum_{j>=0}(alpha+p)_j/(alpha)_j * z^j/j!. In particular H≥1 and H'=(p/alpha) H_{p-1,alpha+1}. This derivation validates the continuation to the singular joint Gram case n=k: no density on the full (k+1)×(k+1) SPD cone is used.

Let C=C_{alpha,p}. Let J be Exp(mean 2) and J_d Exp(mean 2v). Define beta and beta_d as the Laplace exponents of independent compound Poisson processes of rates b²/2 and d²/(2v). Let Bgen g(y)=(b²/2) E[g(y+J)-g(y)]. The multiplier -beta on a Laplace transform is precisely Bgen acting on test functions.

For lambda in [0,1],

    exp[-x(beta+lambda eta)] =
       exp(-lambda A0 x) exp[-x((1-lambda)beta+lambda beta_d)],

a positive subprobability law with a compound-Poisson smoothing. This matters even outside the special loading regimes.

## Arbitrary loadings, p,q in the fractional unit square

For 0<p<1 the hypergeometric derivative has the Euler beta integral

    H'_{p,alpha}(z)=(p/alpha) E exp(-Lambda z),
    Lambda ~ Beta(1-p, alpha+p).

For p=1 take Lambda=0. Differentiate M:

    M_x = -beta M + (p/alpha) E_Lambda[C eta exp(-x(beta+Lambda eta))].

We need a lower bound on the signed source C eta. Write w=a-rho*b,z=rho*b, r0=alpha+p-1>0, Cminus=C_{alpha,p-1}. Then

    C eta = (c²/2) C + (1/2) Cminus (w+z L)^2,
    C = Cminus (v+rho² L).

For p≤1, Cminus is the Laplace transform of Gamma(r0,scale 2)+Gamma(1-p,scale 2v) independent (omit zero-shape term at p=1). Include any positive independent smoothing T, in particular the killed CP law above after conditioning on survival. Define m_j=E g(Y+J_1+...+J_j), Y=Gamma(r0,2)+independent positive variable, j=0,1,2 and g(y)=y^q.

**Gamma ratio inequality, any q>0:**

    m1²/m0 - m2 <= (m2-m1)/r0.

For a fixed independent offset u, take R~Gamma(r0,2). Gamma size bias gives m1=E[R g(u+R)]/(2r0), m2=E[R² g(u+R)]/(4r0(r0+1)). Integration by parts gives
r0(m1-m0)=E[R g'(u+R)] and (r0+1)(m2-m1)=E[R² g'(u+R)]/(2r0).
The proposed inequality is equivalent to nonnegative covariance of R and R*g'(u+R)/g(u+R)=qR/(u+R) under the g-weighted law of R; both are increasing. Boundary terms vanish for r0>0,q>0. For random independent u, integrate this pointwise inequality and use Cauchy-Schwarz (E m1)^2/E m0≤E(m1²/m0), obtaining the same statement.

Completing the square in w yields

    (1/2)(w² m0+2 w z m1+z² m2)
      >= -(z²/(2r0)) (m2-m1).

On the other hand, Bgen g averaged against C times the same smoothing equals
(b²/2)[v(m1-m0)+rho²(m2-m1)] >= (z²/2)(m2-m1).
Consequently C eta against g after any such smoothing is bounded below by -1/r0 times Bgen g against C and the same smoothing. Killing mass multiplies both sides.

For q in (0,1), Bgen g(y) is completely monotone, because
g(y) = q/Gamma(1-q) integral_0^infty (1-exp(-sy)) s^(-q-1) ds,
so Bgen g is a positive mixture of exp(-sy) weighted by (b²/2)(1-L). Since for every s≥0

    M(s,x)=C e^(-beta x) H(x eta) >= C e^(-x(beta+Lambda eta)),

the expected Bgen g against the smoothed source base is no greater than against M. (This inference uses complete monotonicity; a Laplace inequality alone does not compare arbitrary increasing functions.) Hence

    d/dx [N^(-1) E det(A^T A)^p ||B||^(2q)]
       >= (1-p/(alpha*r0)) integral Bgen g dM >= 0,

since alpha≥1 and r0=alpha+p-1≥p. At n=2 the factor is zero, but both inequalities hold, so it is a genuine proof at the endpoint.

For 0<q<1 strictness at nonzero x: when b ≠0 and eta not identically zero, the Laplace comparison is strict on an open set of s>0 and the positive exponential mixture of Bgen g has full support. If eta≡0, source vanishes and Bgen g>0. If b=0, the signed quadratic becomes a² m0/2 plus c² part and is positive if loading is nonzero. The q=1 version uses the constant Bgen g, giving weak monotonicity (strictness separately known, not needed here). Zero load gives a constant. The Gaussian score supplies differentiation on x>0 and continuity at zero; on the RHS all signed measures have finite moments (gamma/CP factors and finite signed polynomials in L), so the Laplace identity identifies their moments by uniqueness, and finite-moment domination justifies the Lambda integral.

## All powers on the rate-dominance region

Suppose d²≤v*b². Write eta as the scalar Laplace transform of a finite signed measure

    mu = eta_infty delta_0 + nu_b - nu_d,
    eta_infty=(c²+(a-rho*b)²/v)/2,
    nu_b(dy)=(b²/4) exp(-y/2) dy,
    nu_d(dy)=(d²/(4v²)) exp(-y/(2v)) dy.

Its total mass is A0. For u≥0, mu((u,infty))=(b²/2)e^(-u/2)-(d²/(2v))e^(-u/(2v))≥0. The measure can have negative density near zero. For A0>0 define normalized signed convolution P=mu/A0, Laplace symbol eta/A0 in [0,1]. For every differentiable increasing function f of polynomial growth, P f(y)≥f(y) by the nonnegative tail integral of f'. This does not assert positivity on arbitrary functions.

Moreover P preserves the class of Bernstein functions: apply it to f(y)=c0+c1 y+integral(1-e^(-sy))nu(ds). The new linear slope is unchanged, new spectral measure multiplies by eta/A0≥0, and new constant is nonnegative because the first moment of P and 1-eta/A0 are nonnegative. Finiteness follows from the finite signed exponential moments. For g(y)=y^q, take m=floor(q); its derivatives through m are nonnegative increasing (order m is Bernstein, constant for integer q). P preserves this derivative class by commuting derivatives on y>0, applying P f≥f to lower derivatives, and Bernstein preservation to the top derivative. Thus P^j g is nonnegative, increasing in y and nondecreasing in j.

Use the Poisson expansion of H. Since beta+eta=A0+beta_d,

    M = C e^(-beta_d x) e^(-A0 x)
        sum_{j>=0} ((alpha+p)_j/(alpha)_j) (A0*x)^j/j! * (eta/A0)^j.

C is the Laplace transform of a positive probability (its central tilted law), with exponential moments. Equivalently its law is Gamma(alpha,2) plus the CP law with Levy density p[e^(-y/2)-e^(-y/(2v))]/y, positive and finite for v>0. Signed powers of P have total variation at most ||P||^j; polynomial moments are bounded by that exponential times polynomial factors of j; the Poisson series converges in weighted variation for fixed x. Laplace uniqueness gives the normalized moment exactly as

    E[ ((alpha+p)_{N_x}/(alpha)_{N_x}) (P^{N_x} g)(X0+S_d(x)) ],

where X0 has Laplace C, N_x standard Poisson process rate A0, and S_d(x) independent compound-Poisson process of exponent beta_d. Both stochastic processes are increasing; the displayed function of the count and argument is increasing because the P-iterates and positive ratio are increasing. Hence all positive p,q. If A0=0, eta(0)=0 and tail dominance together with eta>=0 forces eta≡0; the remaining CP exponent yields monotonicity. Strictness follows from a Poisson jump and the strictly increasing ratio when A0>0, or the nonzero remaining CP if A0=0,b≠0.

The stronger d²≤v²b² would make mu a positive measure outright. The proof above deliberately uses the wider region with signed measure, and only its preserved function class. Do not apply a stochastic-order claim to mu itself.

## All powers for aligned direct regression, and extra p≤1 aligned-sign range

Suppose (a-rho*b)*rho*b>=0. Every coefficient of (w+zL)^(2i) is nonnegative (if w,z both negative, the total exponent is even), including zero factors. For j≤ceil(p),

    C eta^j = sum_{i=0}^j choose(j,i) (c²/2)^(j-i) 2^(-i)
                C_{alpha,p-i} (w+zL)^(2i).

Each C_{alpha,p-i} is a positive Laplace transform: for p-i≥0 use the central tilt law or gamma+CP form; when -1<p-i<0, use Gamma(alpha+p-i,2)+Gamma(i-p,2v). Thus C eta^j is a positive finite measure. The exponent ceiling is essential; arbitrarily high powers of eta cannot be treated this way.

For integer p the derivative H'(z) is a polynomial with nonnegative coefficients up to degree p-1. For noninteger p with m=floor(p)≥1, Taylor's integral formula for H' gives nonnegative terms z^(j-1), j≤m, plus z^m times the integral of the completely monotone H^{(m+1)} evaluated at u z, 0≤u≤1. This derivative is a positive constant times {}_1F_1(m+1-p;alpha+m+1;-uz), a positive beta mixture of exponentials. For 0<p<1 the derivative itself is the beta mixture above. Thus the source C e^(-beta x) eta H'(x eta) is a positive measure using the C eta^j result and the killed CP identity. The other term -beta M acts nonnegatively on increasing g. This proves conditional monotonicity for every positive wide and narrow exponent and indeed all nonnegative increasing g of polynomial growth, not solely powers.

For 0<p≤1,q≥1 and a*rho*b≥0, choose sign convention b≥0 (simultaneously reflect the shared column); z≥0,a≥0 if rho>0. Then w>=-z. Since m1≥m0, the minimum of w²m0+2w z m1+z²m2 over w≥-z is attained at -z, where it equals z²(m2-2m1+m0)≥0 by convexity of g. Thus the signed source is nonnegative against g after any killed CP smoothing. This yields the additional aligned-sign region without requiring a≥rho*b. The rho=0 case is independent blocks and already covered.

## Validation and limits

See verify_laplace.py and verification.json for exact rational and independent numerical checks. The primary comparison is Wang, *A subharmonicity principle with applications to product inequalities*, arXiv:2611.40994v1, Lemmas 5.1–5.4 and Questions 6.2–6.3. For widths (1,2,1), the sufficient general real row condition k_rows≥3 excludes the two-row case; the broad WPI Theorem 2 is not the target. Zhao, *Stochastic Operator Algebras*, arXiv:2606.29292v7, §12, Theorem 12.1 and Lemmas 12.2–12.3, uses full-admissible shapes and beta>q_dim (here 2>3 fails). His radial derivative and Poisson coupling are related methods, not a proof of the above minimal-row conditional result. Zhao arXiv:2612.13579v1 likewise does not directly cover this singular shape. This transform argument derives the needed scalar identities from Gaussian tilting/Gram-Schmidt; the new step is the signed generator/gamma-ratio comparison at the saturated endpoint, not the noncentral chi-square Poisson formula.

Limit: this is not arbitrary SPD with all real positive powers. The hard range includes p>1 noninteger with q noninteger and opposite-sign parallel loadings, or 0<p<1<q with opposing loadings. The first power-square theorem is arbitrary covariance but only the specified exponent rectangle. The special-region theorems cover all powers but not all loadings. No publication priority asserted. Next check proof with independent algebra and try extending the gamma comparison to higher p or q, and test the stronger radial-factor conjecture (do not assume general exponential-density dominance).

## Checks and candidate next direction

On 400 frozen rational instances, the identity eta=A0-beta+beta_d, killed-CP decomposition and polynomial-test gamma ratio inequality all verify exactly. Four independent raw Gaussian Sobol transform tests (n,k)=(2,2),(3,3),(4,2), with 4 scrambles of 2^17 points, max relative difference 0.0013847636. Fourteen deterministic n=2 polar vs one-dimensional fractional-Laplace integrations (including p>1 controls outside the general fractional-square theorem) agree on values and x derivatives to maximum relative discrepancy 2.766589e-8, with no negative derivative among this panel. These checks support formulas, not proof of untested exponents. In 1,500 frozen radial density derivative probes, all finite numerical scores positive; smallest after refinement 2.5675098639e-5. This is a conjectural stronger property, not established (see screen_radial.py and radial_screen.json). The radial score is the log derivative of the angular average of exp(b sqrt(x) R cos theta) times the conditional determinant moment given narrow radius R, with the narrow central Gaussian density removed. A proof of its sign could give a useful gamma convolution interpretation.
