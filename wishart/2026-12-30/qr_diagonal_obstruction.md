# Failure of a simpler QR-diagonal route

2026-12-30 block 2. This example concerns the proof strategy, not the determinant-level coupling theorem.

Take standard real A of size 2×2; three scalar targets have conditional loadings l1=(0,−1),l2=(1,0),l3=(−1,−1) and fixed residual row covariance $`C=2kcc^T+\delta I`$, c=(−1,1,1). All target exponents 1. Block 1's exact circular phase average and independent real Wick polynomial give, at delta=0, the conditional product after averaging the first Gram eigenbasis (independent Haar orientation):

```math
H(T,d)=T^3/8+dT/2+k(9T^2/2-14d)+384k^3,
```

where T is trace, d determinant. The centered covariance is strictly SPD when delta>0. This construction is the same as the block 1 spectral obstruction, with k adjusted.

One might hope that averaging over Bartlett's independent off-diagonal normal rescues coordinatewise monotonicity in the independent squared QR diagonals x,y, permitting a direct Efron conditioning-on-log-product proof. But for real 2×2 standard A, trace and determinant in QR coordinates are $`T=x+y+B^2,d=xy`$ with B standard normal independent of x,y. **Caution:** the Haar spectral average H is not the literal conditional moment under fixed QR diagonals of the original unrotated loading model. The following counterexample is to the *spectrally averaged* route, i.e. after independently rotating the loadings/Gram basis to get H. This is the relevant reduced function for averaging over spectrum or determinant, but does not assert a statement about the QR conditional law of the fixed-loading model without that extra average.

Integrate H in B with exact moments $`E[B^{2j}]=(2j-1)!!`$`. At (x,y)=(1/4,4), derivative is `$`2827/128-35k/4`$ for delta=0, hence −533/128 at k=3. At strictly SPD delta=1/100, exact polynomial replay gives derivative −272561/80000 and actual change −258567/8000000 when x changes from .25 to .26 with y fixed. Thus the spectral-average-later-QR-average shortcut fails. The exact determinant-conditioned moment may still be monotone (two-row determinant-value argument in block 1); negative QR diagonal derivative alone does not contradict it. No claim about novelty of this elementary failed proof route.
