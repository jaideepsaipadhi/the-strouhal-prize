# mid_kge2_BLOCK -- caveat C5 closed: C_grad(|k|>=2) <= C_grad(1) (item mid-k-ge2, prefix mid_kge2_)
Scope: whole-plane kernel, same as mid_k0F_FNORM, mid_k0Fi_INTERVAL and mid_k0F2_KMONO. Builds on mid_k0F2 and does not repeat it.
mid_k0F2 §0 showed that the pointwise hand bound is NOT monotone in k, so no one-line monotonicity proof exists.
The route here: (1) every mid_k0Fi lemma holds for all k; (2) a BLOCK majorant covers a whole range of k (and of Omega) with one evaluation; (3) finitely many blocks cover 2 <= |k| <= 80, and mid_k0F2 Lemma U covers the rest.

## 1. The k-dependence is only through kappa = |k| Omega, via four monotone parameters [PROVED]
beta^2 = a^2 + i kappa/nu. Set m := |beta| = (a^4 + kappa^2/nu^2)^{1/4}. Then:
- b = Re beta = sqrt((m^2 + a^2)/2)
- im^2 = (m^2 - a^2)/2
- delta = b - a
- kappa'^2 = delta^2 + im^2
All four of b, delta, kappa' and |beta| are strictly increasing in kappa. k<0 is the complex conjugate and gives the same bounds.
In the bound (ii) of mid_k0F, and in every closed form of mid_k0Fi_cert, these parameters enter as follows:
- b enters only through the decreasing factors b^{-1/2} (pref), a/(2b rho), c = 1 + 1/(2b rho), and 1/(2b) in Lemma E0.
- delta enters only through e^{-delta rho}, e^{-delta l} and 1/delta (Lemma T), all decreasing.
- kappa' and |beta| enter only as nonnegative multipliers, so they are increasing.
Every later operation is monotone in the kernel majorant: the sums over cells with nonnegative weights, min, max, the sup over d, and N(l) (which does not depend on k).

**Block Lemma.** Take any set K of (k, Omega) with kappa in [kap1, kap2]. Evaluate the mid_k0Fi_cert arithmetic with b, delta and pref taken at kap1, and kappa' and |beta| taken at kap2. The result is an upper bound for C_grad, M1 and both tails, for every point of K.

## 2. The mid_k0Fi lemmas hold for every k != 0 [PROVED; this was the open item in mid_k0F2 §3 "Status"]
- Monotone-factor principle, Lemmas E0, T and N: the proofs use only the sign and monotonicity in rho of each factor. None of these depends on the values of b, delta, kappa' or |beta|, so they hold for every k (and for mixed block parameters).
- Lemma S: for fixed d, bound (ii) decreases in rho for any parameters. For d >= 1,
  (log g)' = -a + 1/(1+d) + (al1 + al2/(2 sqrt d))/(al0 + al1 d + al2 sqrt d) <= -a + 1/(1+d) + 1/d + 1/(2d) < 0.
  This uses only al_i >= 0 and a = 12.5, so the reduction to d in [0,1] is k-independent.
- Lemma TA: the log-derivative is <= 1/(1+L) + 1/(2+L) - delta/2, and sup g(L/2) is nonincreasing in L because al0, al1 and al2 decrease in l. This is negative for L >= 700 as soon as delta >= delta(k=1, Omega=0.38249) = 5.8e-3. Since delta increases in kappa, this holds for every block with kap1 >= 0.38249. With the Omega-interval blocks (kap1 >= 2*0.380) it holds a fortiori. The cutoff Lm = 6e4 is unchanged.
Hence the mid_k0F2 per-k table, and every block in §3, becomes rigorous once it is evaluated in mpmath.iv.

## 3. Block covering (mid_kge2_block.py: the unmodified mid_k0Fi_cert source, with parameters injected; float preview about 1 s per block)
Upper bounds in FLOAT PREVIEW. The same arithmetic in iv should agree to about 1e-10 relative, as it did for mid_k0Fi.

| k-block | C_grad, Omega = 0.38249 | C_grad, Omega in [0.380, 0.437] | M1 (interval Omega) |
|---|---|---|---|
| [1,1] (reference) | 404.03 | 441.36 | 362.4 |
| [2,2] | 261.59 | 284.79 | 194.3 |
| [3,3] | 206.10 | 214.29 | 137.4 |
| [4,5] | 216.58 | 227.34 | 117.5 |
| [6,8] | 208.92 | 222.78 | 87.8 |
| [9,13] | 184.21 | 199.16 | 67.9 |
| [14,20] | 129.41 | 138.73 | 51.1 |
| [21,32] | 106.92 | 115.27 | 41.7 |
| [33,50] | 74.09 | 79.90 | 32.8 |
| [51,80] | 50.12 | 53.84 | 26.8 |

The tails for L > 6e4 are all <= 2.2 for k >= 2 (tail B = 2^{3/2} M1/sqrt(1+6e4)), and tail A is < 1e-290. So the tails do not matter.
Check: the [1,1] row reproduces mid_k0Fi (404.03) and the float preview of mid_k0Fo, which is consistent with 405.6 * 0.437/0.380 >= 441.

**|k| >= 81.** Here kappa >= 81 * 0.380 = 30.78. By mid_k0F2 Lemma U, written in kappa (its proof is factor-wise in b and delta, so it applies verbatim as a function of kappa for kappa >= 3.06, where delta >= 0.268), C_grad <= D(kappa) <= D(30.78) = 89.3. D is a closed form of a few elementary functions; it was evaluated in float.

## 4. Result
- **Omega = 0.38249:** sup_{|k|>=2} C_grad(k) <= 261.6 < 404.0 = C_grad(1) bound.
- **Omega in [0.380, 0.437]:** sup_{|k|>=2} C_grad(k) <= 284.8 < 441.4 = the k=1 bound on the same interval (and < 467).
- **Therefore** sup_{k != 0} C_grad(k) = the k = +-1 bound. Caveat C5 is closed modulo the iv run below. The M1 values for |k| >= 2 (<= 194.3) are likewise below M1(1).
- **Status:**
  - PROVED: §1 (Block Lemma) and §2 (lemma validity for all k).
  - FLOAT PREVIEW: the block numbers (rigorous after the PROPOSED iv run) and D(30.78).
  - DEPENDS ON: mid_k0F2 Lemma U (still awaiting referee; its three elementary suprema were spot-checked: 0.0319 <= 0.033 and 0.1258 <= 0.131).
  - UNCHANGED: C2 (harmonic truncation) and C3 (whole plane only).
