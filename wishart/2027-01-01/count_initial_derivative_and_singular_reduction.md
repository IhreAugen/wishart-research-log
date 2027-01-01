# Two additional structural reductions for the remaining adjacent fractional case

2027-01-01 second research block. These are analytic partial results/candidate reductions for the next block, not full radial monotonicity of each projected count component.

## A. No negative first derivative at x=0 for any count, single nonsaturated smaller target

Use the actual projected-row representation of `full_matrix_count_order_with_loading.md`. For fixed j, after projection and row rotation the Beta variable a has law Beta((N-1)/2,j+1/2). Conditional on a, the active B is an (N-1)-row Gaussian with shared first-row mean sqrt(a x) u; C is a full N-row Gaussian with shared first-row mean sqrt(a x) b and extra independent last-row mean sqrt((1-a)x)b. Active B and C residuals on the retained rows are jointly centered Gaussian iid, and the extra C row is independent of them. The determinant moment normalized by the central projected B constant (and count weight omitted) is a function L(s,t) of the shared shift amplitude s and extra shift amplitude t. It is analytic near (0,0) by Gaussian density shifting on the SPD retained joint Gaussian and independent extra C row. It is separately even in s and t by independent sign reflections of these physical rows (Gram determinants invariant under simultaneous row sign). Thus

```math
 L(\sqrt{ax},\sqrt{(1-a)x})=L(0,0)+x(a c_H+(1-a)c_\perp)+O(x^2)
```

uniformly in a∈[0,1]. For the *single* complementary smaller determinant test of arbitrary positive power q, c_perp>=0: hold the retained rows fixed, B determinant unaffected, C Gram is M+(g+t b)(g+t b)^T and monotonicity in t follows from Anderson; then integrate retained rows. For j=0, the uniform hyperplane orientation moment of D_n(A)^p is a positive constant times D_A^p. Hence Phi_0(x) equals the unprojected active determinant product mean up to normalization. Active B width d<=N−1, smaller C width ell<N, so both nonsaturated and ordinary logarithmic subharmonicity proves Phi_0 nondecreasing, giving

```math
 a_0 c_H+(1-a_0)c_\perp\ge0,\qquad a_0=(N-1)/N.
```

For any j, a_j=E[a]=(N-1)/(N+2j)<=a_0. The first derivative (divide out positive w_j) is exactly

```math
 a_j c_H+(1-a_j)c_\perp=
 (a_j/a_0)[a_0 c_H+(1-a_0)c_\perp]+(1-a_j/a_0)c_\perp\ge0.
```

Thus **a counterexample to fixed-count radial monotonicity cannot be exposed by its first derivative at zero**, even at full rank d=N-1 and any p>0. This proof holds for arbitrary residual SPD and nonzero complementary regression. It is stronger than simply testing a numerical derivative near zero. It does not establish monotonicity at finite x. More than one complementary target may not have c_perp>=0, since extra-row product comparison can fail in the real case; do not generalize indiscriminately.

A concrete reason not to bypass the Beta weighting: in N=2, d=ell=1, take perfect common residual on the retained row (limit of SPD), u=0, b=1 and force a=1 instead of the random Beta. The retained B factor is |Z|^{2p}, C factor ((Z+sqrt x)^2+W^2)^q. Under the centered product tilt, R^2=Z^2+W^2~chi-square_{2+2p+2q}, the squared cosine is Beta(p+1/2,1/2). Its normalized coefficient of x is

```math
 c_H=\frac{q}{2(p+q)}\left[1+2(q-1)\frac{p+1/2}{p+1}\right],
```

which is negative when 0<q<p/(2p+1). This exact calculation is valid by integrability of the second derivatives in the 2D C norm when p+q>0 (or change variables in the Gaussian density), and extends to strictly SPD correlation close to 1 by continuity at a fixed pair of x values. The orthogonal extra row coefficient is positive and the Beta-averaged derivative at zero is nonnegative as above. This is **not** an original scalar-first or fixed-count counterexample; it refutes the tempting stronger claim that each deterministic projected orientation can be compared separately for p<1/2. Frozen QMC optimizer also produced small negative discovery scores for N=2 j=1 and j=4; independent larger scrambles and smaller finite differences did not confirm them. N=3 j=1,4,16 positive in all confirmation runs; no theorem inferred from sampled results.

## B. Gaussian smoothing reduces arbitrary SPD residual to a score-deficient boundary

Let target array Z have N iid centered real Gaussian rows of SPD covariance K, and deterministic concatenated first regression loading w. We seek radial monotonicity in x of

```math
 F(x)=E h(Z+\sqrt{x}e w^T)
```

where h is a product of determinant powers, invariant under common row rotations. If w=0, constant. Otherwise eta^2=w^T K^{-1} w>0. Define g=Z K^{-1}w/eta (a standard N-dimensional normal) and Z_0=Z-g w^T/eta. Gaussian regression gives independence of g,Z_0 and row covariance

```math
 K_0=K-ww^T/\eta^2\succeq0,\quad\mathrm{rank}K_0=\mathrm{rank}K-1.
```

Then by row isotropy,

```math
 F(x)=E\psi_0(||g+\eta\sqrt{x}e||^2),\qquad
 \psi_0(r)=E h(Z_0+\sqrt r e w^T/\eta).
```

Noncentral chi-square radius is stochastically nondecreasing in x (Anderson). Hence *for any fixed dimension/exponents*, it suffices to prove the desired conditional monotonicity for all rank-one-deficient residual covariances K_0 whose null direction has nonzero pairing with loading w. Conversely a strict counterexample in such a singular limit gives strictly SPD counterexamples by adding epsilon I to K_0 and comparing two fixed radii, by dominated convergence. This is Gaussian smoothing/conditional regression, not a general claim that adding arbitrary noise preserves every putative monotonicity; the added noise here is exactly parallel to the mean loading.

For two targets, if their residual marginals under K_0 are both SPD, standard canonical whitening reduces the rank-one deficiency to **one common residual scalar column**: exactly one canonical correlation has magnitude one, all others less than one. The two loadings on the shared coordinate have unequal signed means (after aligning sign), because the kernel vector has nonzero pairing with w. If one residual marginal instead loses rank, that target has one deterministic loaded column, which can be handled separately (or by limits). Thus for the remaining adjacent widths (1,k,k-1), p<1/2, it is useful to focus on an exact shared residual column rather than blindly optimize arbitrary SPD correlations. No proof yet for this boundary. Whitening and rotation must be applied to K_0, not the original K; the load norm inequalities in transfer arguments may change.

Special fully shared active rank limit: if all k-1 active residual columns are shared, rotate active columns so differences of the two load vectors occur only in one column. The remaining k-2 columns H coincide, with their common rank-one mean. Conditional on H, both targets factor a Gram determinant D_H and project onto a 2D complement. The residual active and inactive parts then form the previously solved two-row scalar-smaller problem with effective conditioning norm z=||P_H^perp y||². Thus the full conditional moment reduces to

```math
 E[D_H^{p+q} f(||P_H^\perp y||^2)],
```

with f the two-row positive nondecreasing conditional moment (valid also in perfect common residual limit by continuity). This does not automatically prove monotonicity: D_H and the projection norm both depend on y. Writing y=sqrt(x)e_1, condition on the other N-1 rows H_-; D_H=D_- (1+Q_x), ||P_H^perp y||²=x/(1+Q_x), Q_x=(g+sqrt x a)^T(H_-^T H_-)^{-1}(g+sqrt x a). If one can prove that f's elasticity z f'(z)/f(z) never exceeds p+q, then the integrand (1+Q)^((p+q)) f(x/(1+Q)) is nondecreasing in Q for fixed x and in x for fixed Q. Anderson says Q_x increases stochastically in x and would prove this fully shared boundary subclass. The elasticity condition is a separate test, not assumed. See `two_row_elasticity_probe.py` for the planned numerical falsification. Without that condition the stochastic comparison in Q is insufficient.

## Literature attribution and limitations

Wang arXiv:2611.40994v1 Lemma 3.1 conditional regression and Lemma 5.2 Anderson single determinant comparison, Q6.2/Q6.3 fixed order. Gaussian projection decomposition is elementary and not claimed novel; it pinpoints a more useful boundary for this project. The first derivative Beta argument uses the new orientation count representation and standard radial symmetry. The negative fixed-orientation coefficient is an algebraic obstacle to a proposed proof shortcut, not to Q6.2. Near-zero and low-resolution numerical signs were tested and independently rechecked, not used as evidence of universal monotonicity. For matrix full-shape results see same literature audit as other block2 notes.

Independent rational replay at p=1/4,q=1/10 gives c_H=-2/175 and c_perp=1/25 exactly. More generally in the N=2 perfect common-residual model, the normalized first-order quadratic averaged over j=0 orientation is exactly (p u+q v)^2/[2(p+q)]. The j>=1 quadratic is a positive combination of this and c_perp v², as above. The j=0 flat direction p u+q v=0 is therefore a useful near-singular stress baseline (not a negative response). The next-derivative behavior may be nonanalytic at perfect residual singularity because the determinant vanishes; avoid interchanging singular limiting derivatives without proof. For the fully shared active-column projection idea in section B, two-row f elasticity optimization over p<1/2 and large mean scales gave small apparent negative discovery values (four restarts), all of which became positive in six independent 2^20-point scrambles; no proof or counterexample. The crude elasticity route remains only a candidate, not an established induction. When the two active load vectors are collinear so the k−2 shared remaining columns can both be chosen unloaded, Q_x in section B is independent of x and the established two-row f monotonicity proves that particular perfectly shared residual boundary subclass (arbitrary inactive loading). No conclusion for full arbitrary SPD from this alone.
