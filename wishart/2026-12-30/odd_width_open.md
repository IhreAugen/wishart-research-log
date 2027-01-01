# Odd saturated width: a conditional QR diagnostic, not a general theorem

2026-12-30, block 3. After proving the [even-width determinant-value order](even_width_detvalue.md), the next issue is how to handle the unpaired singleton in odd saturated width. A simple fixed-offset singleton radial claim is false, so we did not reuse it. This note records a sharpened first candidate test at N=r=3 and the exact finite diagnostics.

## 1. Model and intermediate conditioning

For centered scalar regression targets, write the three-column first loading row-wise as (a,L) with a a row vector and L of width two. Regress scalar targets on standard A; their residual row covariance C is strictly SPD. Use QR with a singleton followed by one pair. Let R be the squared norm of the singleton (chi-square with 3 degrees of freedom), and g the absolute determinant of the 2×2 square diagonal block (unit exponential). They are independent and D_A=Rg². Conditional on R,g the first target row has mean sqrt(R)a, covariance S=C+L^TL. The two other rows arise from a two-by-two Gaussian determinant-conditioned factor multiplying L plus independent residual noise C.

For a diagonal target MGF variable T near zero put P=I−2ST, Q=I−2CT. Gaussian integration in the first row, then the two remaining residual rows, yields the exact conditional generating function

```math
\Phi(T;R,g)=\det(P)^{-1}\det(Q)^{-1/2}\exp\big(R\,\delta(T)+g\,\psi(T)\big),
\qquad
\delta(T)=aT P^{-1} a^T,\quad \psi(T)=1-\sqrt{\det(P)/\det(Q)}.
```

For the two-row pair calculation, the conditional Gram transform of a standard 2×2 C_0 given abs(det C_0)=g is

```math
\mathbb E[e^{\mathrm{tr}(C_0^T C_0 K)}\mid g]
=\det(I-2K)^{-1/2}\exp[g(1-\sqrt{\det(I-2K)})].
```

To verify this identity, change the row Gaussian precision to I−2K. The unnormalized Gaussian integral is det(I−2K)^−1; the absolute determinant variable of the tilted matrix is an exponential of rate sqrt(det(I−2K)). Taking its density at g and dividing by the Exp(1) density gives the expression. The matrix determinant lemma gives det(I−2K)=det(P)/det(Q) after integrating the pair's original residuals. These formulas are local MGF identities, not an inference from transform sign to general positive real moments.

At g=0 the conditional target law reduces to two Gaussian rows with covariance S (one shifted) plus one independent row with covariance C. The known two-row radial argument handles R there. For g>0 the formal increment exp(g psi) cannot blindly be regarded as an independent PSD Gram increment: for rank-two orthogonal loadings and C=0 the mixed coefficient of psi is negative. This is another occurrence of the prior zero-shape matrix increment obstruction. The law Φ itself is valid. A proof of nonnegative R derivative of the complete product moments would let Efron's theorem finish determinant-value comparison since the pair comparison in g already follows from the critical two-row lemma. We do not have such a proof.

## 2. Bounded exact checks and a remaining gap

Two independent expansions were implemented:

- [Direct Gaussian row plus complex-phase pair polynomial](../../reproduce/2026-12-30-critical-rows/block3/probe_odd_width_pair_condition.py), centered regression loadings with zero residual; a discovery model rather than strictly SPD joint covariance. 888 finite integer-power fixtures (up to total degree 5) had no negative derivative detected on the selected rational R,g grid.
- [Square-free MGF coefficient recursion](../../reproduce/2026-12-30-critical-rows/block3/probe_odd_width_centered_residual.py) with strictly SPD residual C constructed by a Gram factor plus a positive rational diagonal shift. 980 finite fixtures with up to 7 scalar unit targets had no negative coefficient of a positive R power and no negative R derivative on the test grid. Integer target powers can formally be represented by repeated scalar factors, but these computations did not establish an all-power theorem. The separate [cross-check](../../reproduce/2026-12-30-critical-rows/block3/verify_odd_width_mgf_crosscheck.py) compares 32 exact full polynomials in the zero-residual model against the direct parallel-row/phase construction.

The strongest remaining question is whether the full R derivative sign holds in this centered model for arbitrary positive real target powers and covariance. Even a proof here would not automatically include fixed noncentral offsets in odd saturation. No negative result or theorem about the original full determinant order is claimed. The failed factorwise nonnegative increment route is retained because it can misdirect a proof search.

Compare Haoming Wang [arXiv:2611.40994v1](https://arxiv.org/html/2611.40994v1) Sections 3–5 and Q6.2/Q6.3; his full-Gram comparison does not give the proposed singleton-conditioned saturated order. Efron's independent-sum theorem (Saumard–Wellner [arXiv:1404.5886](https://arxiv.org/pdf/1404.5886), Theorem 6.1) is the final aggregation step **if** the intermediate R order is proved. The previous [one-wide integrated separation theorem](../2026-12-29/one_wide_separation.md) already handles odd r without this stronger conditional assumption. No novelty claim from finite searches.
