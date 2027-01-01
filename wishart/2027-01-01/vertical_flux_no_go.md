# An analytic obstruction to the vertical-flux completion shortcut below half power

January 1, 2027 block 2. This is a rigorous no-go for a stronger proposed local sufficient condition, **not** a negative conditional Wishart example. It explains the high-precision finite integration failures recorded in `audit_vertical_flux_failure.py` and prevents repeating the same shortcut in the next block.

Let 0<r<1, b>0, J(b,t)=E|bU+t(V+mu)|^r with U,V independent standard real normals. For p=r/2<1/2 the pointwise asymmetric differential condition from our half-power theorem fails. A natural repair was to integrate the residual along each vertical line at fixed b:

```math
 A_b(T)=\int_0^T\left[J_{bb}+J_{tt}-\frac{J_b^2}{J}\right]dt\overset{?}{\ge}0.
```

If this held, one could try to integrate the completed-square product argument on a ball, using nondecreasing t-weight G. We show it too fails for some finite T and large mu. The ordinary spherical mean over the entire y sphere need not share this failure.

## 1. Exact exponential cancellation in the integrated horizontal curvature

For 0<r<1, a standard Fourier representation is

```math
 |a|^r=c_r\int_0^\infty (1-\cos(sa))s^{-r-1}ds,\quad c_r>0.
```

It follows by substitution and convergence at 0/infinity. Since L=bU+t(V+mu) normal with mean t mu and variance b²+t², subtract J(0,t) to obtain

```math
 J(b,t)-J(0,t)=c_r\int_0^\infty s^{-r-1}(1-e^{-s^2b^2/2})e^{-s^2t^2/2}\cos(s\mu t)\,ds.
```

This difference is absolutely integrable jointly in s,t>=0 (bound the t integral by const/s, giving at s=0 the convergent s^{-r} behavior and at infinity s^{-r-2}). Thus Fubini applies, and by the Fourier transform of a centered Gaussian,

```math
 \int_0^\infty[J(b,t)-J(0,t)]dt
 =c_r\sqrt{\pi/2}\,e^{-\mu^2/2}\int_0^\infty (1-e^{-s^2b^2/2})s^{-r-2}ds
 =C_r e^{-\mu^2/2} b^{r+1},\qquad C_r>0.
```

Differentiation twice with respect to b>0 is justified by the same joint absolute-integrability estimate for derivatives of the exponential (locally uniformly in a compact positive b interval). Gaussian Fourier integration then gives exactly

```math
 \int_0^\infty J_{bb}\,dt=r(r+1)C_r e^{-\mu^2/2} b^{r-1}.
```

The relation was not obtained by interchanging the integral of a fixed shifted absolute power over the real line: that seemingly simpler approach is invalid because inverse absolute moments of V+mu diverge. The Gaussian Fourier method makes joint absolute integrability explicit.

## 2. The gradient-square subtraction is only algebraically small

For fixed b=1, the integrated J_tt term is zero: J_t(0)=0 by evenness; as t→infinity, homogeneity expresses J(b,t)=t^r F(b/t,mu), with smooth F near zero (Gaussian variance at least 1), hence J_t=O(t^(r-1))→0. The b-gradient square term is integrable (same homogeneity shows J_b=O(t^(r-2)) since the function is even in b); J positive and behaves as const t^r. Thus

```math
 A_1(\infty)=r(r+1)C_r e^{-\mu^2/2}-\int_0^\infty J_b(1,t)^2/J(1,t)\,dt.
```

Set t=s/mu on s∈[0,delta] for mu positive large. As mu→infinity, distribution bU+(s/mu)V+s converges to bU+s; Gaussian absolute moment and its b derivative converge uniformly on b in [1/2,3/2] and s in this compact interval, by Gaussian smoothing of a polynomial-growth |.|^r with variance uniformly bounded away from zero. At s=0,b=1, the limiting absolute moment equals E|U|^r>0 and its b derivative equals r E|U|^r>0. By continuity choose delta>0 so J_b²/J≥c>0 uniformly over s∈[0,delta] for mu large. Consequently the integral is at least c delta/mu. The first positive term decays exponentially, so A_1(infinity)<0 for all sufficiently large finite mu. The convergent integral has a finite-radius negative A_1(T) for large T. Hence the proposed sufficient proxy is analytically disproved for every 0<r<1. No estimate on the original full conditional mean follows from this subtraction: the pointwise square completion discarded additional nonnegative gradient terms before the vertical integration.

## 3. Calibration and source attribution

The Fourier absolute-moment identity is classical (for example Hsu 1951 / Zolotarev 1957 / von Bahr 1965 literature; here directly derived by change of variables). The Gaussian characteristic/half-line cosine transform is elementary. Wang arXiv:2611.40994v1 discusses failure of real 1D log-subharmonicity, not this stronger vertical integral shortcut. The exact cancellation e^{−mu²/2} and algebraic lower bound identify why simply averaging the *same* asymmetric sufficient residual along a normal line cannot close p<1/2. This supports a change of route toward full sphere geometry, actual Poisson/Beta measure coupling, or a constructive counterexample to the genuine conditional order, not more pointwise checks. The earlier finite numerical replay with r=1/2,mu=3,b=1 found A(1000)≈−.0100273; the analytic statement above is general existence of large enough mu and T, not an interval-certified claim at that one numerical pair.
