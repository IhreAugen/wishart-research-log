# Two-row anisotropic determinant regressions: a log-geometric convexity mechanism

2026-12-31 second block. Internal analytic result. This extends the first block isotropic wide-residual theorem from equal canonical correlations to **arbitrary anisotropic loading matrices**, in a positive real power range, while retaining the conditional independence of wide residuals from scalar residuals.

## Statement

Let A be a standard real 2×2 matrix. Any finite collection of width-two targets B_j=A L_j+G_j may have arbitrary real 2×2 loadings L_j, with mutually independent standard residual matrices G_j independent of A. Individual positive definite residual covariance can be whitened by a deterministic right transformation (which rescales the determinant). Add arbitrary affine scalar/trace targets, with fixed offsets or jointly correlated Gaussian residual offsets independent of A and all wide residuals. For all wide powers q_j≥1/2 and arbitrary positive scalar/trace powers h_i, the conditional expectation of the product of det(B_j^TB_j)^{q_j} and scalar shifted norm powers is nondecreasing in g=|det A|. For isotropic/conformal L_j the previously proved independent mode theorem covers smaller q_j>0 as well. The theorem permits any number of independently regressed anisotropic wide targets. It gives a covariance-independent **first determinant-value comparison** in this structured class, not full Q6.2 or arbitrary-SPD monotonicity (wide residual dependence with scalar residuals is not allowed).

## 1. Symmetrized real power is log-geometrically convex at exponent at least one

For a≥1 and t≥0 put
```math
F_{a,j}(t)=\frac{|j+t|^a+|j-t|^a}{2},\qquad j\ge0.
```
This is even convex, nondecreasing in t, and log-geometrically convex: log F_{a,j}(e^v) is convex in v. For j=0 it is affine. Otherwise rescale j to 1 and set t=e^v. Apart from a linear term and an additive constant, log F equals
```math
\log\big(\cosh^a(v/2)+|\sinh(v/2)|^a\big).
```
For v≥0, w=\tanh(v/2)∈[0,1), its derivative with respect to v/2 is a(w+w^{a-1})/(1+w^a). Differentiating this in w gives
```math
\frac{a[(1-w^{2a-2})+(a-1)w^{a-2}(1-w^2)]}{(1+w^a)^2}\ge0.
```
For a>1 the derivative at zero is 0 (one-sided limit); for a=1 the function has the ordinary convex corner at v=0. Evenness handles negative v. Therefore composition with the modulus of an affine holomorphic function of one complex circle coordinate is log-subharmonic—in the distributional extended sense if there is a zero—and remains so under nonnegative mixtures. The closure under mixtures follows from log-mean subharmonicity and generalized Hölder (convexity of log-integral-exp); equivalently finite logarithmic sums followed by local approximation and regularization.

## 2. A single anisotropic wide target in complex modes

As in the earlier proof, for real A define α=(z_1+iz_2)/2 and β=(z_1−iz_2)/2, z_j the complex physical-row columns. They are independent proper complex standard normals of variance 1; abs(det A)=||α||²−||β||² in absolute value. At fixed g, their squared radii are U+g,U with fair swap, U independent Exp(rate 2), and phases independent uniform.

Absorb the right orthogonal factor of a singular value decomposition of L into B (does not alter its determinant magnitude), and rotate the A column basis to diagonalize L with λ_1≥λ_2≥0. An orthogonal A-column rotation only multiplies the two complex modes by phases, or exchanges them and multiplies by phases; it never conjugates them. In the aligned basis the B complex-mode means are
```math
\mu_\alpha=a\alpha+b\beta,\qquad \mu_\beta=b\alpha+a\beta,
\quad a=(\lambda_1+\lambda_2)/2,\ b=(\lambda_1-\lambda_2)/2.
```
Their noise modes are independent proper complex standard normal. At conditional g the two squared mean magnitudes differ in absolute value by Δ=|det L| g. The smaller mean complex number z is an affine holomorphic function of the *larger* A-mode complex coordinate when the smaller A mode is fixed (after absorbing the phase rotations). In particular z need not depend solely on U; this is the anisotropic case.

Poisson splitting of the two independent noncentral squared moduli represents abs(det B) as
```math
|D_z+J_\Delta|,\qquad
D_z=|G_1+z|^2-|G_2+z|^2,
```
where G_1,G_2 are independent proper complex variance-1 normals, and J_Δ is independent compound Poisson of rate Δ and jumps Exp(mean1). The sign of the larger B-mode squared mean is immaterial under absolute value. Setting P=(G_1+G_2)/√2, Q=(G_1−G_2)/√2 gives
```math
D_z=2\mathrm{Re}((P+\sqrt2 z)\overline Q).
```
Fix a realized compound value j≥0, P and magnitude of Q. The phase of Q is uniform. Its sign pair in the real projection gives precisely F_{2q,j}(t), where t=2|P+√2 z| |Q||cos θ|. For q≥1/2, by Section 1 averaging over Q phase/magnitude and P proves that z↦E|D_z+j|^{2q} is log-subharmonic in the complex plane. Also for fixed z it is nondecreasing in j≥0, because D_z is symmetric (exchange G_1,G_2) and the absolute power 2q is convex, so the expected shifted absolute power is even convex.

This argument works with arbitrary finite L, including singular L (then Δ=0).

## 3. Scalar products and common circle averaging

At fixed U, sign choice for the larger A mode and smaller-mode phase, fix each independently coupled compound Poisson value for the wide targets. Their conditional moment factors are log-subharmonic in the larger complex mode α by Section 2, even if their individual L_j require different basis rotations; the coordinate transformations only multiply/exchange the two complex modes, so the smaller B mean remains holomorphic-affine in the larger A coordinate for each target. Wide residual independence gives the product of these factors. Every shifted scalar/trace norm power is log-subharmonic in α after fixing its residual offsets by the previous affine norm argument; their residuals may be mutually correlated. Thus the product has nondecreasing circle mean as the larger radius √(U+g) increases. The compound Poisson variables are also nondecreasing under their independent couplings as Δ_j=|det L_j|g increases, and the integrand is increasing in each compound shift. Apply both comparisons and then integrate U, fair sign, phases and scalar offsets. This proves the theorem, without trying to prove a full Loewner order in the first Gram. If L_j is conformal, the baseline μ at fixed U is independent of the larger radius, so use the earlier log-concave baseline shift argument to admit all q_j>0 without the q≥1/2 condition.

## 4. Why the exponent and other hypotheses are not silently removed

When 0<a<1, F_{a,j}(t) decreases for small positive t<j; even after Gaussian averaging the baseline moment can decline in the common noncentrality for a large fixed positive shift j (concavity around j). Thus the log-subharmonic step above requires a≥1. It is not a counterexample to the final determinant-level comparison for small q when the shift itself also changes with g. Likewise, correlations between wide residuals and scalar residuals prevent the conditional factorization and are not covered. General arbitrary-SPD two-wide conditional determinant power order remains open.

The exact identities and positive geometric curvature formula are replayed in verify_anisotropic_detvalue.py, with separate randomized quasi-Monte Carlo (QMC) conditional g checks of noninteger anisotropic q≥1/2 and two correlated scalar residual targets. The numerical checks are not the proof.

Literature: Wang [arXiv:2611.40994v1](https://arxiv.org/html/2611.40994v1), Lemma 5.3 and Questions 6.2/6.3, provide the circle-subharmonic principle and general product inequality framework, not this asymmetric mode/determinant conditioning comparison. Yu [arXiv:1106.5241](https://arxiv.org/pdf/1106.5241), Theorem 1(i), explains noncentral degree-2 log-concavity used in the earlier conformal special case; the new ingredients here are the log-geometric convexity of symmetrized real powers and treatment of the anisotropic common mean. Zhao [arXiv:2612.13579v1](https://arxiv.org/html/2612.13579v1) studies grouped covariance paths, not single determinant conditioning. No exact matching theorem found in targeted literature check; no priority claim.
