# 505 — gal↔W overlap zone, and what actually limited W's mean convergence

## Changes
- **couple.py:** with XN>0, gal is sampled on every W node with x<XN and written to `nudge.npz` (W_g = x·ω0, phi_g, om_k). The W run env gets `NUDGE`.
- **Defaults:** X0W=40, and the s-domains are geometric (uniform in s): 40,60,83,114,156,215,295,406,559,769,1057,1454,2000.
- **w_s3.py:** nudging term σ(x)(W − gal), applied to the mean (R2/J22) and to every street harmonic (Jaa plus rhs σ·om_k·e^{−ikΦ1}). The ramp is σ = SIGN·(1−t)³(1+3t+6t²), t = (x−X0)/(XN−X0), so σ is C² and vanishes at XN.

## Mean-only resolution tests (KW=0, NE=40, EM=8)
Max difference between paired runs, mean field only.

| comparison | Wv @ x≈100 | Wv @ x≈2000 | phi @ x≈2000 |
|---|---|---|---|
| old layout, hard inflow, ND 20/26 | 6e-4 | 1.5e-2 | 1.8e-1 |
| + overlap (X0=40, XN=60) | same | same | same → overlap is not the cause |
| + geometric s-domains | 1e-4 | 1.8e-3 | 3.8e-3 |
| NE 40/56 | 2e-7 | 2e-7 | 4e-6 → η converged |
| ND 26/32 | 6e-5 | 2.6e-3 | 1.4e-3 |
| + lateral data from resolved W (Wq26), ND 20/26 | 1e-4 | 1.8e-3 | 7e-4 |
| NDL 20/26 only (outflow domain) | 4e-5 | 1.2e-3 | 1.6e-4 |

## Findings
1. **The 0.18 phi error was s-under-resolution** of the long last domain [900, 2000], fixed by uniform-in-s domains.
2. **The lateral (η=8) Neumann data** came from Biot–Savart of the old, under-resolved Kw0. Its far-wake noise (about 4e-3 in the phi jump) was imposed as a boundary condition. Regenerating it from a resolved W removes it, giving phi 5–10× better downstream. In the coupled loop this is just the next outer iteration.
3. **The remaining Wv drift** grows about linearly in x, so it is a near-uniform offset δω ≈ δWv/x ≈ 1e-6 in physical vorticity. Changing only NDL (resolution of the mapped [2000, ∞) domain) moves Wv all the way back to x≈60. So it is upstream influence of the outflow condition through the retained streamwise diffusion: a homogeneous mode whose amplitude is fixed at x=∞.
4. **In the units Y uses**, physical ω, the W mean error is now about 1e-6 everywhere. That is below gal's Y≈3e-5 and at the level of the street tails. Further cleanup is to replace the mapped outflow domain with the analytic far-wake asymptotic condition at x=2000, which pins that mode.

## Files
- **Runs:** /tmp/Wn*, Wp*, Wq*, We56, Wr*, Ws26.
- **Wrapper:** /tmp/wmean.sh. Env overrides: NET, NDLT, KWT, WPREV, X0W, XEW, XN, SIGN.
