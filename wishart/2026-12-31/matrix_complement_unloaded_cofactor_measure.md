# A full-matrix positive-measure extension when the complementary targets have zero first loading

2026-12-31 third block. This is a new structural conditional inequality for arbitrary noninteger determinant powers and a whole matrix-valued complementary Gram. It specifically avoids the no-go for a separate PSD-matrix compound-Poisson factor by constructing a cofactor-weighted **actual Gaussian measure**. Internal analytic proof; independent human review pending.

## Statement

Let X be the first scalar Gaussian column (standard variance after scaling), B an N×k wide target and W an N×s complementary Gaussian array (may be divided into any number of determinant target blocks). After regression on X and widening-column residual whitening assume
```math
B=Xu^T+E,\qquad W=Y,\qquad
\mathrm{Cov}(E_i)=I_k,\quad \mathrm{Cov}(Y_i)=S\succ0,
\quad\mathrm{Cov}(E_i,Y_i)=C,
```
with joint residual SPD; in particular **W has zero regression on the first scalar** (X and W are independent, although B and W can be arbitrarily strongly correlated). Let d=rank C, and suppose N≥k and d≤N−1. For q>0 real define the finite measure on the entire complementary sample Gram cone
```math
\mathcal M_x(dH)=E[\det(B^TB)^q\,\delta_{W^TW}(dH)\mid\|X\|^2=x].
```
Then for x_2≥x_1≥0,
```math
\mathcal M_{x_2}-\mathcal M_{x_1}\succeq0
```
as a difference of positive finite measures. In particular the conditional expectation of D_B^q times **any nonnegative Borel test of W^TW** increases in x whenever the moment is finite. For determinant-power products this gives Q6.2 in this covariance subclass.

At the minimal N=k and complementary width s≤k−1 (including the hard adjacent two-target widths (1,k,k−1)), the rank condition is automatic. Both wide exponents may be arbitrary nonunit positive reals, and the residual cross covariance arbitrary SPD. This is not universal arbitrary covariance: the complementary W must have zero first loading. It also covers nonnegative bounded tests or joint determinant conditions of many complementary blocks, not only product powers. Since W^TW has the same marginal law for every x, the measure assertion equivalently gives versions of the conditional B moment monotonic in x given the complementary Gram almost surely at any pair of x values.

For d=0 the result is obvious from independence and ordinary single determinant monotonicity. Below take d≥1.

## 1. Exact complementary matrix transform and count split

Orthogonally rotate the B residual columns into an active width d (C_a cross covariance) and inactive columns independent of E_a,Y, and split u into u_a,u_0. For arbitrary full PSD test A on the s-dimensional complementary Gram (not merely diagonal), define
```math
T=2A(I+2SA)^{-1},\quad V=I_d-C_aTC_a^T\succ0,
\quad P=\det V,\quad\nu=N/2,
\quad y=x u_a^T V^{-1}u_a,\quad z=x\|u_0\|^2.
```
Because W has zero first mean, its Gaussian Laplace tilt changes the B residual covariance to diag(V,I) without changing its regression loading. The rank-one noncentral determinant formula (block 1) gives, normalized by K_{k,q}=central N×k determinant-power moment,
```math
\widehat{\mathcal M}_x(A)/K_{k,q}=L_0(A) P^q f_{\nu,q}(y+z),
\qquad L_0=\det(I+2SA)^{-\nu}.
\qquad (2)
```
Use f_{ν,r}(w)=normalized χ²_{2ν}(w) moment. Split the independent Poisson count J_z with mean z/2. For w_j=(ν+q)_j/(ν)_j define
```math
\widehat K_{j,x}(A)=w_j L_0P^q f_{\nu+j,q}(y).
\qquad (3)
```
This matches the Dec 27 count split but the test A is now an entire matrix. The normalized transform in (2) is the Poisson mixture of (3).

For fixed j, Beta(ν,j) thinning (U_0=1) rewrites (3) as a positive measure of the actual active N×d Gaussian array with mean √(Ux)u_a e_1 and the whole complementary array W still centered, weighted by its determinant power q / K_{d,q}, integrated over U and multiplied by w_j. For every nonnegative test of W^TW, this measure increases in x. Indeed by simultaneous row invariance and W Gram unchanged under row rotations, average the common first mean direction over the full physical row sphere for fixed residual arrays. Only the active determinant changes. After right rotation of u_a to the first active column, the determinant factor is a positive fixed volume times the squared affine norm projected away from d−1 columns. Its projection rank is N−d+1≥2, so its regularized logarithm is subharmonic; positive determinant power gives increasing spherical average. No readout monotonicity in W is necessary, since it is held fixed during the spherical comparison. This is the first ordering.

## 2. The count increment is a cofactor-weighted Gaussian measure

The normalized noncentral chi-square adjacent-count identity of the Dec 27 proof reads
```math
w_{j+1}f_{\nu+j+1,q}(y)-w_j f_{\nu+j,q}(y)
=\frac{q w_j}{\nu+j}f_{\nu+j+1,q-1}(y).
\qquad (4)
```
The challenge is to prove L_0 P^q f_{ν+j+1,q−1}(y) is itself a positive matrix-Gram Laplace transform. Factoring P out as an ordinary PSD-matrix measure is **impossible** in general (see [no-go](full_matrix_transform_no_go.md)). Instead observe the following cofactor identity.

Let M be an N×d standard real Gaussian matrix with N≥d+1 and add a rank-one mean √w e_1 e_{col}^T. Let M_- be the lower N−1 rows, D=det(M^TM), D_-=det(M_-^T M_-). Use the nonnegative weighting
```math
D^{q-1}D_-= D^q(1-\ell),
\qquad \ell=e_1^T M(M^TM)^{-1}M^T e_1 .
\qquad (5)
```
The latter is the matrix determinant lemma. Even if q<1, the weight is between 0 and D^q, so there is no negative determinant integrability difficulty. Under the centered standard law it has positive mean K_{d,q}(N−d)/N. I claim its normalized noncentral mean is precisely
```math
\frac{E_{\sqrt w e_1e_{col}^T}[D^{q-1}D_-]}{E_0[D^{q-1}D_-]}
= f_{\nu+1,q-1}(w).
\qquad (6)
```
Proof: write M=Q S_G^{1/2} with Q Haar Stiefel independent of its Gram S_G. Under D^q tilt, S_G has Wishart degrees N+2q. The extra weight 1−ℓ only changes the Haar orientation. Conditional on S_G rotate internally so S_G^{1/2}e_col/√(e_col^T S_G e_col) aligns with the first active coordinate; by Haar right invariance this leaves the joint law of the first entry and ℓ unchanged. In a Haar N×N orthogonal matrix, Q_{11}² is Beta(1/2,(N−1)/2), and conditional on Q_{11}²=t the remaining N−1 coordinates of the first row have uniform-sphere squared fractions with total 1−t. Thus the conditional expected extra weight is (N−d)(1−t)/(N−1). After normalization, Q_{11}² has Beta(1/2,(N+1)/2). The Gram marginal e_col^T S_G e_col is independently χ²_{N+2q}. Consequently the even moments of M_{1,col} under the normalized weight (5) are
```math
2^n(\nu+q)_n(1/2)_n/(\nu+1)_n,
```
odd moments vanish. Shift the Gaussian density by the rank-one mean, expand exp(√w M_{1,col}) and multiply by exp(−w/2). The hypergeometric series / Kummer transformation gives f_{ν+1,q−1}(w), proving (6). This also holds with arbitrary SPD row-column covariance V in the columns (multiply by det V^q upon whitening and use noncentrality measured by V^{-1}). Here the "row" refers to the independent row observations; all rows share the same column covariance. The lower-row cofactor transforms by det V, so the homogeneity exponent is indeed q, not q−1.

Now let the actual active N×d Gaussian array be jointly distributed with the centered complementary W, with active mean √(vx) u_a in the first physical row. Weight its Gram by the cofactor test (5), normalized by its *centered* marginal cofactor mean. Tilting W^TW by exp(−tr(A W^TW)) leaves the active mean unchanged and gives covariance V. Its weighted transform is exactly
```math
L_0(A)P(A)^q f_{\nu+1,q-1}(v y)
```
by (6). This is a genuine positive measure on the entire complementary Gram, for any q>0 and arbitrary SPD cross covariance. Beta(ν+1,j) thinning (v=1 at j=0) and positive integration then represent L_0P^q f_{ν+j+1,q−1}(y) as a positive matrix-Gram measure. Equation (4) and Laplace transform uniqueness prove K_{j+1,x}−K_{j,x}⪰0. This is the second ordering.

## 3. Finish with the Poisson count coupling

All measures have finite mass (as before, w_j grows polynomially and the Beta integral bounds the normalized moment at bounded x). Laplace uniqueness and Tonelli apply on the PSD cone, including singular sample Grams. Couple J_z increasingly with x. Because the count-measure sequence increases in j and each fixed count measure increases in x against every nonnegative Borel test, their mixture is increasing in the positive-measure order. By (2) this proves the statement.

The argument requires N≥d+1 for the cofactor weight to be nontrivial and for the active determinant sphere step. It does not require noncentral matrix Wisharts of zero shape or fractional powers of complementary determinant quotients to be positive standalone transforms. Nonzero first regression loading of the complementary array W would restore a mean-splitting factor; the matrix no-go shows why the present argument cannot transfer without modification. That general arbitrary-SPD case remains open. The method also gives a new direction for adjacent width (1,k,k−1) beyond the unit exponents: retain the cofactor weight while trying to handle nonzero complementary loading with an actual Gaussian row distribution, not an impossible standalone compound-Poisson matrix.

## Attribution and checks

The ordinary noncentral rank-one determinant identity, Beta thinning and adjacent count identity are the Dec 27 [public elementary proof](../2026-12-27/elementary_theorem.md) and block 1 independent derivations. Gaussian polar/Haar and the scalar determinant lemma are classical. The added use of a lower-row cofactor under determinant tilt creates a positive full-Gram count-increment measure with the needed ν+1 shape, even for fractional q<1. Wang, [arXiv:2611.40994v1](https://arxiv.org/html/2611.40994v1), Q6.2 is universal over SPD, not the zero-complement-loading subclass. Noncentral matrix Wishart rank restrictions in Letac–Massam [arXiv:1108.2849](https://arxiv.org/abs/1108.2849) and Graczyk–Małecki–Mayerhofer [arXiv:1607.00206](https://arxiv.org/abs/1607.00206) motivate avoiding the nonexistent pure matrix noncentral factor. No direct matching full-matrix weighted measure result found in targeted literature check; not an absolute novelty claim.

Independent replays check (6) by raw finite Gaussian Wick polynomials for integer q and by direct sampling for fractional q. Noncentral active measure vs. direct full Gaussian product is also sampled with matrix target power and off-diagonal Gram tests; these are finite validation, not the positive-measure proof.

## 4. Sharp equal-saturation threshold when only B is loaded: q=1/2

There is an especially clean exact boundary in this zero-complement-loading class. Suppose N=k and W has width k (one other maximal-width target). Fix **any** target exponent p>0 on W. Then:

- If the changing B power is q≥1/2, arbitrary strictly SPD row covariance with zero first loading of W always has the desired scalar-first conditional comparison. In fact this holds against every nonnegative complementary Gram test. After fixing all residuals and W, the exterior product of the B columns is affine in the common rank-one mean amplitude t; its Euclidean norm to power 2q≥1 is convex in t. Simultaneous row invariance makes the sign average in ±t sufficient, so it is nondecreasing for t≥0. This argument works for any N≥k, any cross rank. When N>k the usual projection-rank subharmonic argument covers all q>0.
- If 0<q<1/2, for **every p>0** there exists a strictly SPD covariance with W independent of X for which the conditional product D_B^q D_W^p decreases between two finite positive values of x. Thus even with zero complementary loading, the arbitrary-SPD equal-saturated full-Gram assertion fails below this threshold. The rank condition in the preceding positive-measure theorem cannot be discarded without another hypothesis.

Proof of the failure: start with a singular residual covariance B=W+√x e_1 e_1^T, where W is square N×N standard real Gaussian, independent of X before conditioning and rotating. Put s=p+q>0. Matrix determinant lemma shows the normalized target moment is
```math
\psi(x)=\frac{E[D_W^s\,|1+\sqrt x Z|^{2q}]}{E D_W^s},
\qquad Z=e_1^T W^{-1}e_1 .
\qquad (7)
```
Under the determinant tilt D_W^s, condition on the other N−1 columns and take their common unit normal n. The normal projection g of the first Gaussian column has tilted density proportional to |g|^{2s}e^{-g²/2}. Its sign is fair. The squared normal fraction T²=(n·e_1)² is independent of g, has mean 1/N and support [0,1] (N=1: T²=1), since the orientation of the other columns is Haar independent of their central Gram volume. Solving the linear equation Wv=e_1 gives Z=T/g. This is a signed-normal scalar reduction, not an assumption that inverse Wishart entries are independent.

Let a=2q∈(0,1). Define
```math
J_a(t)=\frac12(|1+t|^a+|1-t|^a)-1.
```
For t>0 this is negative up to one root t_*>1, thereafter positive: on (0,1) its derivative is strictly negative, on (1,∞) strictly positive, and it grows unbounded. Near 0 it is a(a−1)t²/2+O(t⁴). For ε=√x |T|, the conditional normalized difference in (7) given T is a positive normalizing constant times
```math
\int_0^\infty r^{2s} e^{-r^2/2} J_a(\varepsilon/r)\,dr
=\varepsilon^{2s+1}\int_0^\infty
       J_a(t)e^{-\varepsilon^2/(2t^2)}t^{-2s-2}\,dt .
\qquad (8)
```

**Case s>1/2:** Z has finite second moment; J_a(t)/t² is bounded globally (use its finite limit at zero, continuity away from zero and growth t^a). Dominated convergence in (7) therefore gives
```math
\psi'(0)=\frac{q(2q-1)}{N(2s-1)}<0.
\qquad (9)
```
Here E|g|^{-2} under tilt is 1/(2s−1), directly from the central chi-square moment ratio.

**Case s=1/2:** in (8) the integral tends to −∞ as ε↓0, because the negative part near zero grows logarithmically and the positive tail is integrable. Therefore it is strictly negative for every sufficiently small positive ε. With |T|≤1 and nonzero |T| almost surely, averaging preserves the strict decrease below ψ(0).

**Case q<s<1/2:** set α=1+2s∈(a+1,2). The integral I(α)=∫_0^∞ J_a(t)t^{-α-1}dt converges absolutely. By dominated convergence (8) and the bounded T factor, the leading normalized difference in (7), divided by x^{α/2}, tends to a positive constant times I(α). To find its sign, first take s=q (p=0). The unweighted noncentral rank-one square determinant moment is f_{N/2,q}(x), analytic at zero, so its difference from 1 is O(x); since a+1=1+2q<2, this forces I(a+1)=0 using the identical integral representation. Now α>a+1: the multiplier t^{-(α-a-1)} is strictly decreasing and J_a changes sign exactly once from negative to positive at t_*. Hence
```math
I(\alpha)<t_*^{-(\alpha-a-1)} I(a+1)=0 .
```
This proves the negative sign for all remaining p>0 without a nonintegrable Taylor expansion of an inverse determinant.

In all cases ψ(x)<ψ(0) for sufficiently small positive x. Choose two strictly positive finite x values with a strict decrease by continuity. Replace the identical residual B=W by B=W+εG with independent standard Gaussian G, retain the same first loading, and take sufficiently small finite ε>0. The row covariance is now strictly SPD, W still independent of X, and Gaussian moment domination preserves the finite decrease. This proves the failure for each prescribed tuple 0<q<1/2,p>0. It does not contradict the theorem for active rank d<N: here residual cross rank reaches N. It does not refute a different Q6.3 order.

Thus the q≥1/2 boundary is exact for universal full conditional scalar-first order in the equal-saturated zero-complement-loading subclass. For unequal adjacent widths k=N>l, d≤l<N and the cofactor measure theorem handles **all** q,p>0 with zero complementary loading, including q<1/2.

The reduction uses Gram determinant multilinearity and central Gaussian tilt; Wang arXiv:2611.40994v1 provides the generic row threshold, not this sharpened zero-loading exact exponent boundary. The existing block 2 equal-saturation obstruction for arbitrary prescribed target powers allowed both targets to load; the result here fixes one target completely unloaded and isolates a different, exact small-power mechanism. No directly matching restricted conditional threshold found in the targeted literature search. Finite rational/numerical fixtures below only replay the singular-limit argument, not replace the finite-SPD embedding proof.

## 5. Stronger failure: the same zero-loading example actually refutes the fixed scalar first separation

The exact threshold above applies not only to conditional monotonicity but also to the **first separation with any prescribed positive scalar exponent a_0** in this equal-saturated, zero-complement-loading subclass. This needs an extra argument: a finite conditional decrease does not by itself refute an integrated split.

Use the same singular shared-square residual model and let the regression of B on X have small amplitude √λ. Let R_X=||X||² with its independent chi-square-N law. The normalized first-separation gap is exactly
```math
\mathrm{Cov}\big(R_X^{a_0},\psi(\lambda R_X)\big).
\qquad (10)
```
For 0<q<1/2 and p>0, the preceding analysis yields one of three strictly negative leading responses:
```math
\psi(x)-1\sim\begin{cases}
-c x,&p+q>1/2,\\
-c x\log(1/x),&p+q=1/2,\\
-c x^{p+q+1/2},&p+q<1/2,
\end{cases}
\qquad c>0.
\qquad (11)
```
Only the middle asymptotic requires a small refinement of §4. For a=2q, near zero J_a(t)=−c_0 t²+O(t⁴) with c_0=a(1−a)/2>0. In (8) at s=1/2, integration of the leading term on (0,1) gives −c_0 log(1/ε)+O(1) by the change of variable ε/t, and the error and positive tail are bounded. Multiplying by ε² and averaging |T| with ε=√x |T| gives the stated x log(1/x) behavior; E T²>0 and E[T²|log|T||]<∞.

The expansions may be integrated against R_X^{a_0} and R_X^{a_0} minus its mean. For s>1/2 the bounded ratio J_a(t)/t² and E Z² provide a global O(x) bound. For s<1/2 the absolute integrability of (8) after removal of its exponential cutoff gives global O(x^{s+1/2}) domination. At s=1/2 the expansion gives O(x(1+|log x|)) for x≤1, while for x≥1 sublinear absolute power growth and the finite E|Z|^{2q} give O(x). For λ≤e^{-1}, dividing by λ log(1/λ) is thus dominated by a constant times R_X(1+|log R_X|), integrable with any positive scalar power. Dominated convergence in (10) then gives, after division by the appropriate λ, λ log(1/λ), or λ^{p+q+1/2}, a strictly negative limit:
```math
-c\,\mathrm{Cov}(R_X^{a_0},R_X^\gamma)<0,
\quad \gamma=1\text{ or }p+q+1/2.
```
The covariance is strictly positive by the independent-copy formula for strictly increasing functions of a nondegenerate positive variable. Fix a sufficiently small finite λ with negative gap; add independent small Gaussian noise to B as in §4. Continuity of the full moments (not just conditional values) preserves the negative gap at a strictly SPD row covariance while X and W remain independent. Thus the universal scalar-first **integrated first inequality** fails for all 0<q<1/2,p,a_0>0 in this restricted class. Conversely q≥1/2 gives it immediately by the conditional theorem and independent-copy covariance. A different fixed order can still succeed; no unconditional WPI counterexample or complete Q6.3 impossibility claim follows.

## 6. Explicit finite strictly SPD rational witness with a rigorous analytic gap

One can avoid all numerical quadrature and all implicit continuity choices in a concrete case. Take N=k=l=2, loaded width exponent q=1/4, unloaded width exponent p=1/2. Let X,W_1,W_2,E_1,E_2 be independent standard real Gaussian column data with N rows and B_1=X+W_1+δE_1, B_2=W_2+δE_2. Choose
```math
\delta=10^{-16},\qquad x_1=10^{-10},\qquad x_2=10^{-4}.
```
Row covariance in order (X,B_1,B_2,W_1,W_2) is
```math
\begin{pmatrix}
1&1&0&0&0\\
1&2+\delta^2&0&1&0\\
0&0&1+\delta^2&0&1\\
0&1&0&1&0\\
0&0&1&0&1
\end{pmatrix},
```
strictly SPD by its invertible linear representation from independent coordinates (its determinant is δ⁴>0). All entries rational. Let ψ_δ(x) denote the conditional product moment normalized by E D_W^{3/4}.

For the zero-noise singular limit, use a=1/2, s=3/4 in (8). For 0≤t≤1 all nonconstant coefficients of the even binomial average are negative; hence J_a(t)≤−t²/8. For t≥1, J_a(t)≤√(2t). Conditional on T and ε=√x |T|≤1/100, split the radial integral at r=ε. Its contribution r≥ε is at most
```math
-\frac{\varepsilon^2}{8}\int_\varepsilon^1r^{-1/2}e^{-r^2/2}dr
\le-\frac{9}{80}\varepsilon^2
```
using e^{-1/2}≥1/2 and √ε≤1/10. The part r<ε is at most √2 ε^{5/2}/2≤3ε²/40. Thus the unnormalized difference integral is at most −3ε²/80. Its radial normalizing constant is at least 1/3: ∫_0^1 r^{3/2}e^{-r²/2}dr≤1 and ∫_1∞ r^{3/2}e^{-r²/2}dr≤∫_0∞ r²e^{-r²/2}dr=√(π/2)<2. Averaging E T²=1/2 gives
```math
\psi_0(x_2)-1\le-x_2/160.
```
Also |J_a(t)|≤16t² globally: on t≤1/2 use a bounded second derivative and evenness, on t≥1/2 bound 1+√(1+t)≤2+t≤16t². Since E (T/g)²=1 for N=2,s=3/4, ψ_0(x_1)−1≥−16x_1.

For finite noise, the elementary 1/2-Hölder inequality for absolute powers gives
```math
\left||\det(B_0+\delta E)|^{1/2}-|\det B_0|^{1/2}\right|
\le |\det(B_0+\delta E)-\det B_0|^{1/2}.
```
The determinant difference is four mixed products with coefficient δ plus δ² det E. At x≤1, δ≤1, independence and Cauchy–Schwarz give expected absolute difference ≤8δ (the shifted Gaussian entry has second moment ≤2). Since E(det W)²=2, a second Cauchy–Schwarz bounds the error of the product with |det W| by 4√δ. The normalization E|det W|^{3/2}≥(E|det W|)^{3/2}=1, where E|det W|=1 by projecting one standard two-dimensional column perpendicular to the other. Thus |ψ_δ(x)−ψ_0(x)|≤4√δ.

Putting these fully explicit inequalities together,
```math
\psi_\delta(x_2)-\psi_\delta(x_1)
\le -\frac{x_2}{160}+16x_1+8\sqrt\delta
=-\frac{2717}{5000000000}<0.
```
The rational upper bound is computed exactly in the verification script. The very small δ is chosen only to make the elementary finite-noise error bound transparent, not optimized. It is a true finite SPD example and neither a singular covariance nor an unchecked floating sign; as with all conditional-order failures, the integrated fixed first inequality requires the separate §5 argument.
