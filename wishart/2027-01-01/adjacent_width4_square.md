# A second adjacent width: scalar-first (1,4,3), wider power 2

> **后续公开基线核对（2027-01-01 第二研究块）：** 仓库 [2026-12-25 整数宽幂证明](../2026-12-25-gram-tilt-lift.md) 已覆盖任意不等宽、整数宽端幂及任意正实窄端幂的最少行数；[12-14](../2026-12-14-width-threshold.md) 已覆盖宽差至少二的任意正幂。以下保留早间探索原貌和独立精确证书/失败记录，**不将平方幂这一指数域作为新的行数门槛**。尤其某些方便的系数正性条件失败并非原条件单调失败。新的更一般邻宽解析证明见 [half_power_general.md](half_power_general.md)。


2027-01-01 first Wishart block. Internal finite algebraic extension of adjacent_square_all_real.md. Verified scope: q in (0,4], arbitrary SPD row covariance, four real Gaussian observations. The low-power signed-count certificate completed after the high-power simplex certificate. Do not extrapolate to all real q at width four or arbitrary wider powers.

## 1. General central polynomial construction for one power two

For N>=k>=l and a centered Gaussian pair of widths k,l, after whitening and canonical rotation the first k-l columns orthogonal to the cross-covariance factor out via independent central residual determinant moments. Thus the normalized two-target moment depends on N,l, the canonical correlations lambda_i in [0,1), and the two powers, but not k. In particular for the wider power two, use the active width-l Gaussian marginal and tilt the other width-l determinant by q. Its centered Gram then has degrees d=N+2q.

For an N by l real standard Gaussian matrix G and an arbitrary deterministic mean M, the moment E det[(G+M)^T(G+M)]^2 is a symmetric polynomial in the eigenvalues of M^TM, with each variable of degree at most two. Orthogonal invariance permits evaluation with a diagonal mean in the first l rows. Expansion of the squared determinant via Cauchy-Binet gives a finite exact Gaussian polynomial. Each raw entry with diagonal mean m has expectation E(g+m)^k= sum_{j=0}^k binom(k,j)m^j E[g^{k-j}]. The final even powers give the eigenvalue polynomial. We use the symmetric basis e_i e_j (0<=i<=j<=l,e_0=1), whose elements form a basis of the symmetric polynomial space with individual degrees at most two: the products are triangular with respect to monomial symmetric functions indexed by partitions with parts at most two, using the elementary-symmetric expansion. The linear system can also be explicitly solved and checked for the sizes here.

Conditional on the determinant-tilted Gaussian C marginal, scale active B columns to unit residual variance. The deterministic noncentral Gram is diag(sqrt(lambda_i/(1-lambda_i))) C^TC diag(sqrt(lambda_i/(1-lambda_i))). Products of e_i,e_j expand as pairs of principal minors. With subsets I,J of sizes i,j and overlap r, their expectation in the standard d-degrees Wishart Gram is exactly

```math
E[D_I D_J]=
\prod_{h=0}^{r-1}(d-h)(d-h+2)
\prod_{h=0}^{i-r-1}(d-r-h)
\prod_{h=0}^{j-r-1}(d-r-h).
```

For integer degrees this is conditioning on the common columns and projecting the two independent remaining sets. It also follows for real d>l-1 by the standard Wishart Schur-complement independence, or by polynomial equality on unbounded integer d (moment polynomiality follows from the Wishart determinant moment generating function). The denominators (1-lambda_i) cancel upon restoring the factor prod_i(1-lambda_i)^2. Thus the normalized central determinant product is exactly a polynomial in elementary symmetric functions e_i e_j. This construction does not use a full nonsingular joint Gram, and gives the wider-width-3 formula independently, as well as a new wider-width-4 formula.

For N=4,l=3, the polynomial normalized by the independent determinant-power moments has matrix M_q in the basis (1,e1,e2,e3). Its upper-triangle entries are:

```math
\begin{aligned}
M_{00}&=1,& M_{01}&=q/2,& M_{02}&=q(8q+7)/18,&M_{03}&=q(2q+1)(2q+3)/6,\\
M_{11}&=q(q-1)/6,&M_{12}&=q(q-1)(2q+1)/18,&
M_{13}&=q(q-1)(2q+1)(7q+9)/90,\\
M_{22}&=q(q-1)(2q-1)(2q+1)/90,&
M_{23}&=q(q-1)(q+1)(2q-1)(2q+1)/90,\\
M_{33}&=q^2(q-1)(q+1)(2q-1)(2q+1)/180 .
\end{aligned}
```

See central_squared_general.py for the direct Gaussian moment construction, no fitting in q. At q=1 it independently reduces to the Dec 31 unit-target formula with coefficients 1,1,5/3,5 on e_0,e_1,e_2,e_3. On q>=1 it is entrywise nonnegative; for smaller positive q that convenience disappears.

## 2. Inactive loading reduction in any adjacent width N=l+1

Use the same canonical whitening as the width-three proof, with active u=(u_1,...,u_l), inactive squared loading a_0>=0, and the smaller-target regression v with ||v||=1 (common loading scale absorbs the general nonzero norm). Denote a_i=r_i^2 and let f_i(z)=prod_{j!=i}(1+a_j z), f_{ij}(z)=prod_{k notin {i,j}}(1+a_k z). Use bold symbols to denote coefficient vectors in z, in degrees 0 through l.

For var(X)=s, let

```math
U_s(z)=\det V_s\det(W_s+z K_s^TV_s^{-1}K_s).
```

The coefficients of U_s are det V_s det W_s times the elementary symmetric functions of the squared canonical correlations. This identity follows directly from invertible positive residual marginals and the matrix determinant lemma. At a_0=0 set U_s=V_0+sV_1+s^2V_2, with

```math
\begin{aligned}
V_0(z)&=\prod_i(1+a_i z),\\
L(z)&=(1+z)\sum_i v_i^2 f_i(z),\\
V_1(z)&=\sum_i (u_i^2+v_i^2+2 z r_i u_i v_i) f_i(z),\\
V_2(z)&=(1+z)\left[\|u\|^2\sum_i v_i^2 f_i(z)
-z\sum_{i<j}(r_jv_i u_j-r_iv_j u_i)^2 f_{ij}(z)\right].
\end{aligned}
```

To see the last two identities, put T=diag(a_i), delta=v-K^T u, F=I+zT and use
T_s=T+s vv^T-s delta delta^T/(1+s||u||^2).
Expanding det[(F+s(1+z)vv^T)-s z delta delta^T/(1+s||u||^2)] via the rank-one determinant lemma gives the formulas. The degree in s is at most two; all coefficients of V_2 as a polynomial in z are nonnegative, because they are limits of s^{-2} U_s(z), whose coefficients are positive Gram-normalization times elementary symmetric functions of PSD canonical correlations. Restoring a_0 adds a_0 s(V_0+sL). In particular the transformed conditional difference after inactive loading is again (1+s)^(q-2) sum_{j=1}^4 d_j s^j, with the same formulas for d_j in the width-three note, now in an (l+1)-dimensional coefficient space.

The a_0=0 base is nondecreasing at all positive q by rank compression followed by the ordinary spherical subharmonic argument: both active target widths equal l=N-1. For N=4, nu=2 and h=nu+q-2=q>0. Thus the previous inverse radius and signed-Poisson derivative argument works for all q>0 once the coefficient signs are certified. For q>=1 it suffices to show each d_j>=0 because j+q-2>=0, so x^j f_{nu+j,q-2}(x) is nondecreasing. This latter fact follows from the Poisson moment identity w f'_{mu,r}=r(f_{mu,r}-f_{mu,r-1}); if r>=0 use ordinary noncentral moment monotonicity, if -1<=r<0 the derivative of w^j f is w^{j-1}[(j+r)f-r f_{r-1}]>=0. The moments involved exist under the stated row/shape conditions.

## 3. Exact simplex coefficient certificate for q in [1,4]

Because M_q is entrywise nonnegative and V_0,V_2,L have nonnegative coefficients, d_1,d_4 and quadratic-in-a_0 terms in d_2,d_3 are nonnegative for q>=1. It remains to prove
V_1^TM_qV_0+V_0^TM_qL>=0 and V_1^TM_qL+V_2^TM_qV_0>=0.

A useful alternative to an enormous Schur determinant with simplex coordinates is to homogenize the quadratic form in the weights w_i=v_i^2>=0, sum_i w_i=1. Write u_i=r_i v_i t_i (first consider all r_i and v_i nonzero, then pass to limits). The formulas in §2 yield, for generic linear functionals m_1,m_2 on the coefficient space and constant k0,

```math
\begin{aligned}
\mathcal G&=V_1^Tm_1+V_2^Tm_2+k_0\\
&=\sum_i w_i[g_i(a_i t_i^2+1)+2a_i h_i t_i]+k_0
+\left(\sum_i w_i a_i t_i^2\right)\left(\sum_i w_i C_i\right)
-\sum_{i<j}w_iw_j D_{ij}(a_j t_j-a_i t_i)^2,
\end{aligned}
```

where g_i=m_1 dot f_i, h_i=m_1 dot (z f_i), C_i=m_2 dot [(1+z)f_i], D_ij=m_2 dot [z(1+z)f_ij]. For d_2 use m_1=M V_0,m_2=0,k0=V_0^TM L. For d_3 use m_1=M L,m_2=M V_0,k0=0. Each functional and k0 is constant or linear in the w's. Homogenize to degree three by multiplying lower degree combinations by sum w=1. Group each unordered triple of indices, so each coefficient is a quadratic form in the t_i's for indices in that triple plus constant. For l=3 the possible index patterns, up to simultaneous relabeling of the a variables, are (0,0,0), (0,0,1), (0,1,2).

More explicitly put L_k=(1+z)f_k, write m_1=sum_k w_k m_{1k}, m_2=sum_k w_k m_{2k}, k0=sum_k w_k k_{0k}; define g_{ik},h_{ik},C_{jk},D_{ij,k} using these indexed functionals. The ordered triple (i,j,k) contributes

```math
g_{ik}(a_i t_i^2+1)+2a_i h_{ik}t_i+k_{0k}
+a_i t_i^2 C_{jk}
-\frac12\mathbf1_{i\ne j} D_{ij,k}(a_jt_j-a_it_i)^2.
```

Sum over distinct permutations of each unordered triple. To certify its PSD matrix in coordinates (1,t_i), use leading principal minors, first stripping a positive monomial in the bounded variables on the interior. For every resulting polynomial and both choices d_2,d_3, the tensor Bernstein coefficients on a_1,a_2,a_3 in [0,1], q=1+3Q in [1,4], Q in [0,1], are nonnegative and at least one strictly positive. Hence all leading minors are strictly positive on the interior, giving positive definiteness by Sylvester's criterion; continuity gives PSD on the closed box. This is a stronger sufficient comparison than positivity of the weighted sum alone. The certificate is exact finite rational arithmetic (see l3_simplex_exact.py and its JSON/log), not a sampled exponent grid. It yields the scalar-first Q6.2 theorem at widths (1,4,3), N=4, wider power 2, arbitrary real q in [1,4]. Q6.3 for the fixed scalar-first ordering follows by the preceding ordinary two-block argument. Strictness and continuity follow as in the width-three proof.

## 4. Low-power count certificate and general extension status

For 0<q<=1, M is not entrywise positive and individual scale coefficients need not suffice. Instead use the exact full Poisson derivative z_j coefficients of the width-three note with nu=2 and h=q. Set
m_1=z_2 M V_0+z_3 M L,
m_2=z_3 M V_0+z_4 M L,
k0=z_1 V_0^TM V_0+z_2 V_0^TM L.
The scalar quadratic Q in the inactive loading is a homogeneous simplex degree-two polynomial with ordered pair coefficient
z_2 V_0^TM V_0+z_3 V_0^TM(L_i+L_j)+z_4 L_i^TM L_j.
Use the same unordered triple PSD certificate as above for G and direct nonnegative Bernstein check for the two pair patterns (i=i and i!=j). n=0 is positive by the actual central moment. For n>=1 split n=1,2,3 and n=4+t with t>=0. All four count cases passed exact rational Bernstein/power coefficient certification, including the unbounded n=4+t case. The full 4x4 leading minor at n>=4 required 286,720 exact coefficients and had minimum 1152 after stripping its positive monomial factor. Thus the scalar-first theorem extends to q in (0,1] with the same arbitrary-SPD scope. Merely checking a few n would not have been sufficient. The slow SymPy-only proof of n>=4 was stopped at its time budget; the exact FLINT multiplication and integer-basis conversion backend completed it without changing the polynomial, and matched the rational extrema and coefficient counts of the completed pure-Sympy n=1,2,3 replays exactly.

For q>4, the simpler nonnegative incremental coefficients or separate simplex monomial PSD conditions can genuinely fail. Discovery-only full Schur scans for l=3 across q=.05..100 found no negative complete Poisson response; the stronger individual simplex coefficient matrices fail for e.g. large q. That mismatch is not a counterexample to Q6.2 and warns against chasing convenience proxies. A future proof of the unrestricted width-four result should preserve the full weighted quadratic form (endogenous weights) rather than requiring each summand PSD in isolation.

## 5. Source comparison and novelty boundary

Wang arXiv:2611.40994v1 §6 Q6.2/Q6.3 supplies the question and generic bound N>=sum widths-1=7 for this triple; the minimum admissible N=4 with both nonunit powers in the hard adjacent dimension was not covered by our Dec 31 results unless the complementary loading vanished. Genest–Ouimet–Richards arXiv:2409.14512v1 Thm 3.1, matrix hypergeometric central moment at alpha>combined width-1, motivates the finite polynomial but cannot be invoked at the singular sample shape here. The elementary determinant-square noncentral Gaussian computation and the Poisson/simplex reduction are our method. Zhao arXiv:2612.13579v1 Cor 3.1/full-admissible covariance path order is different. Searches on Jan 1 revealed no directly matching ordered adjacent nonunit minimum theorem; not an exhaustive priority claim. Independent human audit remains mandatory before publication.
