# Scalar-first Wishart conditional monotonicity at the minimum row count: Poisson splitting of the perpendicular loading

2026-12-27, independent Dot exploration, first research block. Candidate principal theorem, to be independently re-audited during the next block before publication. This supersedes the restricted exponent/covariance proofs earlier this morning. It addresses the scalar-first ordered family (1,k,1), not every ordering or the entire Wang Questions 6.2/6.3. No priority or publication claim pending audit.

**Later status:** the principal candidate was independently re-derived in the [second-block proof](elementary_theorem.md) and passed the [internal review](independent_audit.md). The remainder of this historical record retains the first-block wording.

## Theorem

For real Gaussian rows, n≥k≥2, any strictly positive definite joint covariance of a width-k block A, a scalar column B, and another scalar column Z, and **every** p,q>0, the conditional expectation

    x ↦ E[ det(A^T A)^p (B^T B)^q | Z^T Z = x ]

has a continuous nondecreasing version on x≥0. It is strictly increasing if the regression loading of either target block on Z is nonzero. Here A,B,Z denote n-row Gaussian data blocks. Gaussian rows are independent, centered, and identically distributed. No density of an entire full-rank joint Wishart matrix is required.

At n=k the Gram determinants of both targets are nondegenerate, although the combined width is k+2>n. In particular this solves the minimum nondegenerate two-row scalar-first ordering (1,2,1) of Wang arXiv:2611.40994v1 Question 6.2 for arbitrary strictly positive definite covariance and **all positive real target powers**. It gives a covariance-independent scalar-first permutation for Question 6.3 of the same width family and every positive exponent h on Z^T Z, by independent-copy covariance and the known two-block result (Wang Lemma 5.2 and Question 6.3 discussion). This is the exact minimum in the question's nondegenerate row-count domain. It does not establish first removing the wide block or general triples of wide blocks.

## 1. Conditional normalization

Condition on the full vector Z and regress the remaining blocks on Z. The residual row covariance is strictly positive definite. Rotate the rows so Z lies on a fixed unit direction e. Then rotate/whiten the target columns, which alters the determinants only by fixed positive factors. Normalize the narrow variance to 1, and choose the first wide column along its whitened cross-covariance with B. Thus, writing t=sqrt(x),

    A = [V_1+a t e, V_2+c t e, V_3, …, V_k],
    B = rho V_1 + sqrt(v) E + b t e,
    v = 1-rho²,    0≤rho<1,

where V_i,E are independent standard n-dimensional real Gaussian vectors. Choose c≥0 by a further rotation orthogonal to the shared column; if rho=0 choose any basis and interpret c likewise. The direction of Z is immaterial by simultaneous row rotational symmetry, so this indeed conditions on its squared length. Scaling of Z can be absorbed into a,b,c. The wide mean has rank one in row space, and c gives its component perpendicular to the wide-to-narrow regression direction. This form is general, not a further assumption on covariance or loading.

Let alpha=n/2≥1 and d=b-rho*a. For s≥0 write

    L = (1+2s)^(-1),
    v_s = v+rho² L,
    beta = b² s L,
    beta_d = d² s/(1+2*v*s),
    h_a = (a-rho*b+rho*b*L)²/(2v_s),
    h_a = a²/2 - beta + beta_d >= 0.

In this notation c does not occur in h_a.

## 2. Exact Laplace transform of the determinant-weighted narrow law

For real r≥0, define

    C_r(s) = L^alpha v_s^r,
    H_{r,alpha}(z) = {}_1F_1(-r;alpha;-z),
    N_r = E det(V^T V)^r,    V=[V_1,…,V_k].

N_r>0 and equals the product of central chi-square moments with n,n-1,…,n-k+1 degrees of freedom; N_0=1. The noncentral chi-square Poisson identity is

    H_{r,alpha}(z) = e^(-z) sum_{m>=0} [(alpha+r)_m/(alpha)_m] z^m/m!,

with rising Pochhammer symbols. This is immediate by mixing chi-square_(n+2m) with Poisson mean z and dividing by its central r-moment.

Define a positive finite measure M_{r,x} on [0,infty) by weighting the law of B^T B by det(A^T A)^r/N_r (conditional on the scalar length x). Its Laplace transform is exactly

    Mhat_{r,x}(s) =
       C_r(s) exp(-beta*x) H_{r,alpha}(x*h_a + c²*x/2).       (1)

To check (1), complete the square in the B Gaussian density tilted by exp(-s B^T B). The normalization is L^alpha exp(-beta*x); the tilted B has mean L b t e and covariance L I. The conditional shared wide column given B retains variance v I and mean rho B+(a-rho*b)t e. Thus the tilted wide columns are independent, with first-column variance v_s and mean (a-rho*b+rho*b L)t e; the others have variance 1 and the perpendicular loaded column mean c t e. Whiten this shared column: determinant scaling gives v_s^r. Then rotate wide column space to put the rank-one mean in the first column. Gram-Schmidt factors the determinant into that noncentral chi-square and independent central chi-squares for the remaining columns. This gives (1), including at n=k. When x=0, C_r is a probability Laplace transform (the central tilted law).

## 3. A base case with no perpendicular loading, including additive offsets

Let c=0; use a superscript 'parallel' on (1) for this model. Integrating the k-1 unloaded independent columns conditionally on the first wide column factors their determinant moment into a positive constant times ||V_1+a t e||^(2r). With normalization N_r, this is a normalized scalar norm product.

For each fixed u≥0 and q>0, the expectation

    integral (y+u)^q M_{r,x}^parallel(dy)

is nondecreasing in x, for every r≥0. To see this, vary the common shift vector z in R^n, instead of t e. For fixed V_1,E, regularize both squared norms by epsilon>0. The logarithms of the factors (||V_1+a z||²+epsilon)^r and (||rho V_1+sqrt(v) E+b z||²+u+epsilon)^q are subharmonic in z: for n≥2,

    Delta_z log(||m+A z||²+w)
      = 2 A² [(n-2)||m+A z||²+n w]/(||m+A z||²+w)² >= 0,

where A is a real scalar and w>0. (If r=0 the first factor is 1.) The product is subharmonic because the exponential of a subharmonic log is subharmonic, and so is its Gaussian expectation by polynomial-growth domination on bounded z. The average is radial by row rotational symmetry. A radial subharmonic function is nondecreasing in radius (spherical mean inequality or radial Laplacian integration). Let epsilon decrease to zero using dominated convergence. This base case applies not only to u=0 but to any independent additive offset to the narrow square, which is crucial below.

## 4. Exact Poisson split of the perpendicular loading

Set p>0 and w_j=(alpha+p)_j/(alpha)_j. Split the Poisson variable in (1) into independent counts with means x h_a and c² x/2. The former is part of the Laplace transform, the latter is independent of s. Group by the second count:

    Mhat_{p,x}(s) = E_{J_x} Khat_{j,x}(s)|_{j=J_x},
    J_x ~ Poisson(c²*x/2),
    Khat_{j,x}(s) = w_j C_p(s) exp(-beta*x)
                               H_{p,alpha+j}(x*h_a).       (2)

This follows from w_{j+m}=w_j(α+j+p)_m/(α+j)_m and the noncentral Poisson identity. We now show two monotonicities for actual finite measures K_{j,x}: their power moments increase in x at fixed j, and the measures themselves increase in j. Both are needed; the mere pointwise monotonicity of their Laplace transforms in j would be insufficient.

### 4a. Fixed j: positive measure and monotone moments in x

For j>0 take U_j ~ Beta(alpha,j), and U_0=1 deterministically. The beta moment identity and absolutely convergent hypergeometric series yield, for any real r and z≥0,

    H_{r,alpha+j}(z) = E H_{r,alpha}(U_j z).

Define S_b(z) as a compound-Poisson process at time z≥0 with rate b²/2 and exponential jumps of mean 2. Its Laplace transform is exp(-z beta). For any r≥0 this gives a positive finite measure identity

    C_r(s) exp(-beta*x) H_{r,alpha+j}(x*h_a)
      = E_{U_j}[ Mhat^{parallel}_{r,U_j*x}(s)
                     exp(-(1-U_j)*x*beta) ].

The right-hand side is a mixture of positive finite parallel-loading tilted laws convolved with independent laws of S_b((1-U_j)x). In particular each K_{j,x} is a positive finite measure.

For any fixed j, its q-moment F_j(x)=integral y^q K_{j,x}(dy) is nondecreasing in x. Couple S_b at the two increasing times for every fixed U_j. The parallel measure tested on (y+u)^q is nondecreasing in its loading squared U_j x for each fixed offset u by Section 3, and increasing in u for each fixed parallel measure. Therefore increasing both variables preserves the inequality; finally average U_j. The factor w_j>0 is constant at fixed j.

This step does **not** increase the narrow Gaussian noise row count. It uses only an explicit beta mixing of the squared loading and a positive independent CP increment.

### 4b. Fixed x: K_{j+1,x}-K_{j,x} is a positive measure

The decisive identity is, for every z≥0,

    w_{j+1} H_{p,alpha+j+1}(z) - w_j H_{p,alpha+j}(z)
      = [p*w_j/(alpha+j)] H_{p-1,alpha+j+1}(z).             (3)

Indeed expand both sides in the Poisson variable m. The coefficient difference is
w_{j+m+1}-w_{j+m}=p*w_{j+m}/(alpha+j+m).
Use (alpha+j+m)(alpha+j)_m=(alpha+j)(alpha+j+1)_m and Kummer's transformation e^(-z){}_1F_1(A;B;z)={}_1F_1(B-A;B;-z). This proves (3) with no sign assumption on a,b,c or the mean residual d.

Combine (3) and (2):

    (K_{j+1,x}-K_{j,x})hat =
      [p*w_j/(alpha+j)] C_p(s) exp(-beta*x)
                                H_{p-1,alpha+j+1}(x*h_a).

- If p≥1, use C_p=v_s C_{p-1}. The factor v_s=v+rho² L is a positive probability Laplace transform (a mixture of a point mass at zero and an Exp(2) jump). For exponent r=p-1≥0 the remaining C_{p-1} exp(-beta*x) H_{p-1,alpha+j+1} is a positive finite measure by the beta mixture/CP identity in Section 4a, with j+1. This includes p=1.
- If 0<p<1, use the Euler integral
  H_{p-1,alpha+j+1}(z) = E exp(-Lambda z),
  Lambda ~ Beta(1-p,alpha+j+p).
  No negative determinant moment is invoked (which could diverge at the saturated row count). For lambda in [0,1],

      beta+lambda*h_a = lambda*a²/2 + (1-lambda)*beta + lambda*beta_d.

  Thus exp[-x(beta+lambda h_a)] is a positive subprobability Laplace transform: killing factor exp(-lambda*a²*x/2) times a compound-Poisson law of exponent (1-lambda)beta+lambda beta_d (the latter jumps have mean 2v and rate d²/(2v)). C_p is the positive central tilted law. Their convolution and the beta mixture are positive finite measures.

In both cases the right side is the Laplace transform of a positive finite measure. Uniqueness of the Laplace transform of finite signed measures on [0,infty) now identifies it with K_{j+1,x}-K_{j,x}. So this difference is a positive measure, *not just a nonnegative value for individual s*. In particular F_{j+1}(x)≥F_j(x) for every x and power q>0. Its strictly positive mass is obvious from (3) at s=0; support avoids zero since the central tilted base has a continuous positive narrow-radius distribution (or, for p≥1, the parallel tilted narrow law has no atom at zero).

## 5. Complete conditional monotonicity

The series (2) represents the actual tilted measure as a positive Poisson mixture: for fixed x the masses are bounded by w_j H_{p,alpha}(x a²/2), of polynomial order in j; hence finite. Uniqueness of Laplace transforms establishes equality of measures. For positive q, Tonelli identifies its moment with E F_{J_x}(x), finite by the original Gaussian polynomial moments.

Choose J_x as a Poisson process of rate c²/2. For 0≤x1≤x2, pathwise J_{x1}≤J_{x2}, and Sections 4a and 4b give

    F_{J_{x1}}(x1) ≤ F_{J_{x1}}(x2) ≤ F_{J_{x2}}(x2).

Average and multiply by the positive normalization N_p. This proves the theorem. For c>0 and x2>x1 there is positive probability of a Poisson jump, and F_{j+1}(x)>F_j(x) as explained above, giving strictness. If c=0 use the parallel base: Gaussian convolution along the nonzero loading is real analytic for t>0 and unbounded as t→∞ whenever a or b is nonzero (scale the nonzero-loaded norms and use dominated convergence or Fatou). A nondecreasing analytic nonconstant function cannot be constant on an interval, hence strict. If a=b=c=0, the function is constant. Continuity at zero and all x follows directly by dominated Gaussian moments for bounded t. Since the conditional normal form is general, the proof is uniform over all SPD covariances.

Finally, if h>0 is the exponent on Z^T Z, independent-copy covariance between x^h and the nondecreasing function just proved yields the scalar-first separation. The remaining two-block separation follows from the known two-block theorem. The order is independent of Sigma.

## Status, scope, and external comparison

This proof is simpler than the earlier restricted proofs: the perpendicular load appears as a separate noncentral chi-square Poisson count; the shift in the count is a positive measure even for 0<p<1 because of the killed compound-Poisson identity. The shared loading is handled by two-norm subharmonicity and beta mixing without changing the noise dimension. All p,q>0, all a,b,c, all 0≤rho<1 have been included. It is not a claim about conditioning on the wide block, non-discrete shape, k_rows=1, or general narrow widths >1.

Closest source: Haoming Wang, *A subharmonicity principle with applications to product inequalities*, arXiv:2611.40994v1, Lemmas 5.1–5.4 and Questions 6.2–6.3. His generic real sufficient k_rows≥total width-1 gives k+1, so does not cover n=k for (1,k,1). The two-block result and log-subharmonic method are due to Wang (and classical ingredients), not new claims here; the proof above uses a scalar-specific Gaussian tilt and positive Poisson-count increments to reach the missing row. Ordinary unrestricted three-block product inequality is not our novelty claim, since Wang already proves it. Guangqian Zhao, *Stochastic Operator Algebras: Intrinsic Cumulant Geometry*, arXiv:2606.29292v8 (Dec 1; latest on Dec 27), §14 Theorem 14.1 explicitly includes Loewner-nondecreasing conditional means under his full-admissible row-shape α_Zhao > total dimension−1; the present n=k has total dimension k+2 and is excluded. His Lemmas 14.2–14.3 use beta>complement dimension (here k>k+1 fails); v7 §12 Theorem 12.1 and Lemmas 12.2–12.3 are the earlier related versions. Zhao, *Joint Responses and Induced Wishart Orders*, arXiv:2612.13579v1 Corollary 3.1 permits rank-one observed cross condition at α_Zhao≥d+1, where d is largest width; here n=d=k fails. Corollary 3.2 requires α_Zhao≥total width−1. These conditions do not directly cover the saturated low-rank case. Targeted search found no directly matching theorem, not a priority certificate. Need independent proof audit, precise versioned comparison and human-readable reconstruction before any arXiv plan. No external submission or GitHub write.

Use earlier restricted proof as research history and for negative controls, but do not present it as the strongest result. Numerical checks of (1) already passed; independent test of (2)-(3), the beta equality, mixture and positivity of count increments to be added in this block.

## First independent computational replay (same research block)

- 200 exact rational count-difference identities for integer wide powers; four full raw Gaussian Wick calculations checked against exact derivatives of (1): 26937/100 (78 monomials), 184292763/160000 (950 monomials), 235632/25 (836 monomials), 632259639/1280 (588 monomials). The first SymPy test run introduced float c²/2 for integer c, causing exact-comparison failure; fixed by explicit rational conversion, all exact equalities then pass.
- 24 independent 55-decimal Poisson split, count increment, beta-mixture evaluations across fractional p; relative discrepancies <=2.05e-54. Exact formula proofs in Sections 2–4 are the evidence; these are transcription checks.
- Eight independent direct polar Gaussian moment versus QMC count/Beta/compound-Poisson samples, including opposed loadings and p>1, q>1 fractional powers formerly outside all covariance results. Four scrambles each of 2^17, relative discrepancies max 0.0058394 on p=3.25 test, the next maximum 0.000343. Two fixed-count panels tested j=0,1,2,4 and x=.15,.6,1.6, all monotone along both axes. These are not necessary for the analytic proof.
- The unrelated radial-factor conjecture was screened aggressively (two 6,370-evaluation differential-evolution searches). A coarse quadrature found apparent score -0.0159472 at p=.0346335,a=-5.89126,c=3.66037,b=.0333656,rho=.952499,t=2.02251,R=.383643. Resolution 128/64, 256/112, 512/176 gives +.00511845, +.00513390, +.00513390. The apparent negative is numerical and the conjecture remains unproved; the main theorem does not use it.

## Why a matrix narrow block is not an automatic extension

The scalar beta-splitting uses exp(-t beta(s)) as a positive measure with zero initial central degrees of freedom. The literal matrix analogue exp[-e1^T S(I+2S)^(-1)e1] on PSD 2×2 S cannot be the Laplace transform of a PSD 2×2 random matrix X: along S=diag(0,s), the transform equals 1 for all s≥0, forcing X22=0 almost surely, hence X12=0 by PSD. Then the transform would depend only on S11, contrary to its actual dependence on off-diagonal S12 for fixed diagonal entries (take S=[[1,r],[r,1]], r=0 vs r=1/2). This is consistent with the classical noncentral Wishart existence restrictions (Graczyk–Malecki–Mayerhofer, arXiv:1607.00206; Mayerhofer arXiv:1709.08045). Therefore do not simply claim the Poisson coupling transfers to adjacent widths (k,k-1,1) with k≥3. This is an obstruction to that proof ingredient, not a counterexample to the desired inequality.

Higher-sample replay of the largest QMC discrepancy (8 scrambles of 2^19) reduced the relative discrepancy to 0.001559894, consistent with Monte Carlo fluctuation. See poisson_refined.json.
