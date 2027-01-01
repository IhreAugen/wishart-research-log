# Critical coefficient diagnostic from the older gap proof (superseded as main route)

The Dec 29 [gap derivative finite certificate](../2026-12-29/gap_derivative_finite.md) already proves determinant-value monotonicity for N=r=k=2 and integer scalar powers h=0,...,6 via the rank-two coefficient PSD tests. The present Dec 30 QR/GIG certificate extends the proved integer range to h=1,...,16, including overlap with h≤6; it is independent of the older gap inversion approach. Do not count the overlap as new.

Before finding the QR/GIG route, we tried the critical j=1 coefficient matrix of the older gap proof at larger h. Let t be the formal half squared-norm moment variable, $`u=(1-t)^{-1}`$`, `$`v=(1-\rho t)^{-1}`$`, `$`\tau=1-\rho`$`, `$`\kappa=\sqrt{v/u}`$`, `$`w=1-\kappa`$`, g the first absolute determinant value. In the rotated basis `$`(\sqrt\tau,\sqrt\rho),(\sqrt\rho,-\sqrt\tau)`$, the generating matrix before g differentiation is

```math
L_0\left[v(1+g\kappa)ee^T+g^2 pp^T\right],
\quad L_0=\sqrt{uv}e^{gw},\quad e=(1,0)^T,\quad p=(-\sqrt{\rho\tau}\,tv,1)^T.
```

Its derivative is

```math
\begin{pmatrix}J+\rho\tau t^2v^2F&-\sqrt{\rho\tau}\,tvF\\-\sqrt{\rho\tau}\,tvF&F\end{pmatrix},
\quad F=g(2+gw)L_0,\quad J=vL_0+g v^2 w e^{gw}.
```

Extract the h-th coefficient before computing the determinant. The homogeneous exact polynomial replay uses $`u=(1-(\rho+\tau)t)^{-1}`$, equivalent at rho+tau=1. For h=1,...,18 the determinant polynomial has only nonnegative coefficients in (rho,tau,g), with the diagonal coefficients nonnegative from the generating recurrences. At h=18 there are 703 nonzero determinant terms. A wider floating exploration for h≤100 finds no negative determinant normalization on its fixed grid (see JSON). The exact range concerns **one critical j=1 matrix only**: j=0 and P/W terms were not extended by this method. Hence it does not on its own prove the determinant-value comparison beyond h=6. The QR/GIG theorem is the separate complete proof for h≤16. No general positive-coefficient proof for j=1 was found.

The probe records are retained as discovery and failed-route history, not a claim from finite floating sampling.
