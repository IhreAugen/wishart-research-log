# Higher-rank wide-residual links at the minimum row count: a positive determinant-transform theorem

2026-12-31 third Wishart block. Dot autonomous exploration; internal analytic proof and numerical/exact replays, pending human review. This removes the rank-one residual-cross restriction of the second block for an important covariance subclass, including arbitrarily many independent scalar residuals, with arbitrary real powers. It also explains why the same positive-measure method does not automatically transfer to full-rank saturated residual links.

## 1. Theorem and concrete covariance classes

Condition on a first scalar column X. With N iid centered real Gaussian rows, whiten the residual covariance of the width-k target B and write
```math
B=Xu^T+E,\qquad Z=Xb^T+Y,\quad
\mathrm{Cov}(E_i)=I_k,\quad\mathrm{Cov}(Y_i)=S\succ0,
\quad\mathrm{Cov}(E_i,Y_i)=C.
```
The scalar target columns are Z_1,...,Z_s. Assume joint residual SPD, equivalently I_k−CS^{-1}C^T≻0. Set d=rank C; require N≥max(k,2) and d≤N−1. The case d=0 is simply conditional independence of B and the scalar group; below assume d≥1. Put
```math
A=\mathrm{diag}(a_1,\ldots,a_s)\succeq0,\quad
T(A)=2A(I+2SA)^{-1}=S^{-1}-S^{-1}(S^{-1}+2A)^{-1}S^{-1}.
```
Suppose the two scalar functions
```math
P(A)=\det(I_k-C T(A)C^T),
\qquad Q_b(A)=b^T S^{-1}(S^{-1}+2A)^{-1}S^{-1}b
```
are Laplace transforms of positive finite measures on the nonnegative orthant (P(0)=1). Then for any q,h_j>0 real and shifts ξ_j≥0,
```math
x\longmapsto E\left[\det(B^TB)^q
   \prod_{j=1}^s(\xi_j+\|Z_j\|^2)^{h_j}\mid\|X\|^2=x\right]
```
is nondecreasing, strictly increasing in values unless all regression loadings vanish. In particular:

* **Independent scalar residuals:** S diagonal, arbitrary C subject to SPD and rank d≤N−1, arbitrary b,u. The two transform conditions hold automatically. Thus at the minimum N=k, any rank d<k is allowed, not just d=1. In particular (1,3,1,1) with N=3 and arbitrary two scalar residual links is covered when their residual correlation is zero.
* **Signable inverse M-matrix S with blockwise rank-one cross links:** after simultaneous scalar signature congruence, let K=S^{-1} have nonpositive off-diagonal entries and decompose its graph into connected components g. Require each matrix (CK)_g to have rank at most one, say v_g d_g^T, where all nonzero entries of d_g agree in sign, and the entries of (Kb)_g similarly agree in sign. Signs may be different between these vectors and between components. The total rank d may be much greater than one (but ≤N−1). Both transform conditions then hold. The earlier single-component rank-one theorem is included.

For N≥k+1 arbitrary covariance is already covered by the deterministic affine subharmonic result. The nontrivial range here is N=k, d<k. The theorem also applies through active one-dimensional Gram compression when the first block is wider with concatenated regression loading rank at most one.

## 2. Derive the two positive transforms

Let K=S^{-1}. For diagonal S, write C' = C S^{-1/2}, V_0=I_k−C'C'^T≻0 and U_j=(1+2 S_{jj} a_j)^{-1}. Directly
```math
I_k-C T C^T=V_0+\sum_j U_j c'_j(c'_j)^T.
```
The determinant is multiaffine in U_j, with coefficients
```math
P(A)=\det V_0\sum_{J\subseteq[s]}
 \det\big((C'_J)^TV_0^{-1}C'_J\big)\prod_{j\in J}U_j .
```
The empty Gram determinant is 1. This follows from the matrix determinant lemma followed by expansion of principal minors (also valid for rank-deficient C'_J). All coefficients are nonnegative, and P(0)=1. Each U_j is a one-coordinate exponential jump LT, so P is a probability LT by finite mixture / convolution. Q_b=Σ_j b_j²/S_jj U_j is an equally explicit positive finite transform.

For the M-matrix component case, use V_0=I_k−CKC^T≻0 and
```math
I_k-C T C^T=V_0+\sum_g v_g v_g^T\,d_g^T(K_g+2A_g)^{-1}d_g.
```
The quantities in the sum are positive finite transforms by the path-resolvent lemma in the second block. The same finite determinant expansion gives all nonnegative coefficients (no assumption on mutual signs of v_g). Q_b is the sum of positive component transforms by that same lemma. This proves the advertised two covariance classes.

## 3. Reduce to the active wide block, not to a scalar

After an orthogonal B-column transformation, write C=[C_a;0] with C_a of width d in the active block. The remaining B columns are residual independent of the active columns and all scalar residuals. Let u=(u_a,u_0), V(A)=I_d−C_a T C_a^T≻0 and ν=N/2. The determinant P(A)=det V(A) is exactly the transform above. For
```math
f_{\nu,r}(w)=\frac{E[(\chi^2_N(w))^r]}{E[(\chi^2_N)^r]},
\qquad
y=x(u_a-C_aTb)^TV(A)^{-1}(u_a-C_aTb),
\quad z=x\|u_0\|^2,
```
Gaussian tilting by exp(−tr(A Z^TZ)) followed by the rank-one mean determinant identity gives the weighted scalar-norm-vector LT, normalized by the standard N×k central determinant moment K_{k,q}:
```math
\mathcal L_x(A)=\det(I+2SA)^{-\nu}e^{-x b^TTb/2}
    P(A)^q f_{\nu,q}(y+z).
\qquad (1)
```
Here f depends on the physical row count N, not k or d. The rank-one determinant identity proved in block 1 extends to real exponent r>−(N−d+1)/2 for the N×d active block: density shift and determinant power tilt produce the marginal Wishart Gram with N+2r>d−1, hence the same tilted radial moment calculation. Noncentral integrability follows from comparison of the shifted Gaussian density to a constant times a centered Gaussian of doubled variance. In particular r=q−1 is allowed because d≤N−1, a crucial point not available for arbitrary small q at d=N.

Let ρ_b be the positive measure with transform Q_b, mass m_b=b^TKb. Then b^TTb=m_b−Q_b and a compound Poisson vector process of rate m_b/2 with jump law ρ_b/m_b has transform e^{-t b^TTb/2} at time t≥0. If b=0 set the process identically zero. Couple its coordinates increasingly in time.

For 0<v≤1 define μ_{r,v,x} exactly as the weighted norm-vector measure of the active N×d Gaussian block and all scalar residual columns with their original cross covariance, means √(vx)u_a and √(vx)b in the first physical row respectively, plus the independent compound Poisson norm-vector addition at time (1−v)x. Normalize the active determinant factor by K_{d,r}. Its Laplace transform is
```math
L_{r,v,x}(A)=\det(I+2SA)^{-\nu}e^{-x b^TTb/2}P(A)^r f_{\nu,r}(v y).
\qquad (2)
```
The active determinant may carry the negative exponent q−1 in the following derivative. It remains a genuine positive integrable weighting by the preceding condition.

## 4. Positive measure derivative and two independent orderings

The normalized noncentral χ² identity
```math
qf_{\nu,q}(w)-w f'_{\nu,q}(w)=q f_{\nu,q-1}(w)
```
gives
```math
-\partial_v[v^{-q}L_{q,v,x}(A)]=qv^{-q-1}P(A)L_{q-1,v,x}(A).
```
Since P is a probability LT, integration and uniqueness of multivariate Laplace transforms give a positive difference measure, exactly as in the block 2 proof. In particular v^{-q}∫φ dμ_{q,v,x} is nonincreasing in v for every nonnegative Borel test φ. All measures on compact v intervals are finite; this is not a conclusion from mere pointwise LT inequality.

Apply the Poisson split to the inactive noncentrality z of (1). The standard Poisson mixture and Beta(ν,j) reweight by v^q to Beta(ν+q,j). Thus the measure in (1) equals
```math
\sum_{j\ge0}\Pr(\mathrm{Pois}(z/2)=j)
  E_{W_j\sim\mathrm{Beta}(\nu+q,j)}
  [W_j^{-q}\mu_{q,W_j,x}],\qquad W_0=1 .
\qquad (3)
```
For a positive shifted scalar power product φ, every term increases in j because the Beta variable decreases in stochastic order. For fixed v, every term increases in x: couple the nonnegative compound Poisson addition, then average the active wide target and scalar targets over the common physical row sphere of radius √(vx). The active wide determinant, after rotation aligning its rank-one loading and projection away from d−1 fixed columns, is a positive constant times a projected squared affine norm of projection rank ≥N−d+1≥2. Its regularized logarithm is subharmonic in the whole N-dimensional row variable. All scalar target logarithms are likewise subharmonic. Their positive power product is subharmonic; its spherical mean increases in the radius for fixed residuals and shifts. Dominated convergence removes the regularization. This proves the x-order for the active measure. Finally the Poisson count with z=x||u_0||² increases in x. Combining the two monotonicities in (3) proves the stated comparison. Analyticity/nonconstancy and the direct unboundedness argument of block 2 yield strictness in values when loaded.

## 5. Limitations and comparison

This removes rank-one residual restrictions **without** invoking matrix-valued noncentral Wishart infinite divisibility. Only ordinary scalar-norm vector LT positivity is used. It does not cover every SPD scalar residual covariance, and rank d=N at saturated width is not covered. In that case q−1 can lack integrability and the active block loses the rank-two projection requirement; do not infer counterexamples merely from those failures. The block 2 four-block counterexample remains valid and explains why arbitrary covariance is important.

Source comparison: the rank-one mean determinant moment and positive measure derivative are the earlier internal Dec 31 results. Classical positive resolvents of inverse M-matrices are related to Eisenbaum's [arXiv:1402.6160](https://arxiv.org/abs/1402.6160) and Marcus–Rosen [arXiv:0806.3188](https://arxiv.org/abs/0806.3188) on infinitely divisible Gaussian squares. The new step here is the nonnegative determinant expansion (rather than a single scalar resolvent) and retention of an active **wide** block in the Beta/Poisson comparison. Wang [arXiv:2611.40994v1](https://arxiv.org/html/2611.40994v1), Q6.2 and Lemma 5.4 require universality in covariance and give a larger generic sufficient count. The theorem here is a structured class at the minimum admissible rows. No matching extension found in the targeted literature check; independent peer review pending.

Reproduction: verify_multiscalar_higher_rank.py checks exact determinant-mixture coefficients for rational independent-scalar and blockwise rank-one residual fixtures, numerical Laplace representations for fractional powers including q−1, and independently sampled direct-vs-mixture real-power moments for d=2 and d=3. Randomized QMC is only a numerical cross-check of the identities, never the source of the positive-measure proof.

## 6. Sharp positive-transform criterion for two correlated scalar residuals

For two scalar targets normalize their residual variances to 1 and write
```math
S=\begin{pmatrix}1&\rho\\\rho&1\end{pmatrix},
\quad G=C^TC,\quad R=S-G\succ0,\quad d_0=1-\rho^2>0.
```
By a common sign change we may take ρ≥0. Here the letter d_0 is a scalar, not the active rank d. The necessary-and-sufficient condition that P(A) itself be a probability Laplace transform on the nonnegative two-orthant is the single explicit inequality
```math
E_0=d_0-R_{11}-R_{22}+(1+\rho^2)\frac{\det R}{d_0}\ge0.
\qquad (4)
```
This criterion is sharper than the component-rank-one sufficient case and can accommodate rank two within a single correlated component. In terms of G the numerator d_0 E_0 is
```math
(1+\rho^2)\det G+2\rho(1+\rho^2)G_{12}
   -2\rho^2(G_{11}+G_{22}).
\qquad (5)
```
Proof: matrix determinant lemma gives P(A)=det(I+2RA)/det(I+2SA). Define x_1=1+2d_0 a_1, x_2=1+2d_0 a_2, u=det R/d_0, b_1=R_{11}−u, b_2=R_{22}−u. Loewner R≤S implies b_i≥0: the scalar Schur complements det R/R_ii do not exceed det S/S_ii=d_0 (Schur complement is the minimum of the associated quadratic over the eliminated coordinate). Direct algebra yields
```math
P(A)=u+\frac{b_1 x_1+b_2 x_2+E_0}{x_1 x_2-\rho^2}.
\qquad (6)
```
Expand the last denominator by the geometric series in ρ²/(x_1 x_2). If E_0≥0, each term is a nonnegative coefficient times the product of one-coordinate gamma Laplace transforms with nonnegative integer shapes and scale 2d_0; u is a mass at zero. The total mass is P(0)=1. Conversely if E_0<0, take a_1=a_2→∞ and the mixed derivative in a_1,a_2. The leading surviving term is E_0/(x_1 x_2); the b_1/x_2 and b_2/x_1 leading terms are killed by the mixed derivative. The remaining terms are O(a_1^{-5}) along equal large arguments, while the leading derivative is negative of order a_1^{-4}. Termwise differentiation follows from uniform geometric convergence near infinity. A positive finite representing measure cannot have a negative mixed derivative at positive arguments. This proves the criterion, including ρ=0 (then E_0=det G≥0).

Example with rank 2 and genuinely correlated S: ρ=1/5, G=I_2/4. Then (5) is positive, R positive definite, and E_0=5/192 (exact rational computation below). Choose symmetric loading b=(b_*,b_*) or any b whose Kb has a same-sign pair; Q_b is positive by the earlier path criterion. The higher-rank theorem therefore proves the general noninteger-power scalar-first comparison at N=k≥3 for this correlated subclass. This is not a rank-one active component.

For this two-coordinate case, an explicit compound-Poisson sampler follows from the same geometric expansion. With h=Kb=(h_1,h_2) and h_1h_2≥0,
```math
Q_b(A)=d_0\frac{h_1^2x_2+h_2^2x_1+2\rho h_1h_2}{x_1x_2-\rho^2}.
```
Its positive jump measure is the mixture of three types of respective masses h_1²,h_2²,2ρh_1h_2, with gamma shapes (1+J,J),(J,1+J),(1+J,1+J), independently given J geometric on nonnegative integers with success probability d_0. At process time t, independent type counts have Poisson rates t times half those masses. The sum of J across all jumps is negative-binomial conditional on the total count, and the two jump coordinates then have independent gamma laws with the resulting summed shapes, scale 2d_0. This gives an efficient direct mixture numerical check for correlated residuals as well.

**Additional source comparison during final audit.** Eren Ercan, *The complex Gaussian S-inequality and multiaffine Laplace transforms*, manuscript dated 15 Dec 2026, [author-hosted PDF, §20, pp. 69–71](https://hexagonmath.org/pdf/2612.03811v1#page=69), Theorem 20.1 and Eq. (149), already gives the determinant quotient with a diagonal upper covariance as a positive marked determinantal law. The coefficient identity in our §2 for diagonal S is therefore an equivalent instance of that independent completion, not a new determinant-transform theorem by itself. His Remark 20.3 explicitly warns that fractional powers of the complementary transform need not be Laplace transforms. Our proof does not assume that P^q is a positive LT in isolation: only P itself represents a probability measure, and P^q is embedded in an actual Gaussian determinant-weighted transform. The contribution here is the conditional real integer-row Wishart comparison via the active wide block and the derivative of the Beta mixture, and the explicit two-correlated-scalar criterion (4) beyond a diagonal upper covariance. The source is an author-hosted manuscript rather than a verified arXiv citation (the numeric identifier on that site is not its matching arXiv record). No claim of independent priority for the diagonal determinant expansion.
