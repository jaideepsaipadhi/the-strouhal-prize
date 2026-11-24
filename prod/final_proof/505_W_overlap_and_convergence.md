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

## Coupled run with the street on (KW=6, ND20, NE40)
- **Memory:** the LU32 wrapper kept `.L`/`.U` copies, doubling factor memory, which crashed KW=6 on the 7 GB box. Fixed; KW=6 now peaks at about 4.5 GB.
- **Street fixed point:** plain iteration diverges at X0=40, including with damping, because there is a real eigenvalue slightly above 1. Replaced by Newton–Krylov (STREET_NK=1, matrix-free Jacobian via finite differences on the same map); 3–4 Newton steps reach 1e-12.
- **Mean↔street outer loop:** it does not converge as a plain iteration at KW=6 (KW=2 contracts at about 0.55 per pass). With Anderson(4) and RELAXS=0.5 it converges cold in 12 passes, |dSrc| 1e-8, in 1 h 45 min.
- **Lateral data:** the street-harmonic lateral data had come from the mean-only WPREV and was garbage (|ps1| up to 0.59). Regenerating it from the street run and warm-starting (WARM=) gives |dSrc| 2.4e-10 in 8 passes, about 75 min.
- **Result (/tmp/Wk21):**
  - phi tails ≤ 1e-5;
  - Wv s-tails 2e-4–6e-4, i.e. about 1e-6 in ω;
  - a_k (street vorticity) tails ≤ 1e-6 everywhere;
  - drag deficit at infinity 1.4003.
- **Open, and structural:** ps1, ps3, ps5 are still unresolved for x > 300, with s-tail about 1/3 of max (max 0.03 for ps1). ps_k is demodulated by e^{−ikΦ(x)}, but its irrotational part (the street's algebraically decaying far field set by the lateral Biot–Savart data) is not locked to the wake phase. After demodulation it oscillates on the street wavelength, about 8, across s-domains hundreds long. Fix: split ψ_k = ψ_k^loc + ψ_k^harm. Solve only the locked part on the W grid, with homogeneous lateral data; ψ_k^harm comes from the exterior Biot–Savart map, evaluated analytically where it is needed (inside the wake, in the w0·∇ψ_k coupling and in the triads).

## psi_k split (HSPLIT=1), result /tmp/Wk22.npz
- **Split:** psi_k = e^{-ikPhi} H_k + psi_k^loc.
  - H_k is harmonic and stored raw, not demodulated. It carries the inflow data and the lateral Biot–Savart data. Computed with one real Laplacian LU shared by all k.
  - psi_k^loc solves the street system with homogeneous inflow and lateral data.
  - H_k enters the vorticity equation as the forcing −e^{-ikPhi}(w0x ∂yH − w0y ∂xH), and enters the velocities used in the triads and the Reynolds source.
- **Convergence:** warm start from Wk21, KW=6; |dSrc| 3.1e-10 after 7 outer passes.
- **Tails:** every street field (a1..a6, ps1..ps6) has spectral tail ≤ 1e-5, and ≤ 2e-6 for x > 300. ps1 improved from 1e-2 to ≤ 1e-5.
  - phi tail ≤ 1e-5.
  - Wv tail ≤ 6e-4, i.e. about 1e-6 in ω.
  - a1 picks up a small non-locked piece for x > 769 (tail ≈ 2–3e-6 out of max 6e-6). That piece is the H forcing; harmless at this level.
- **Drag deficit at infinity:** 1.4003.

## Off-node residual of W (RESID mode)
- **Method:** w_s3 with RESID=dump interpolates the converged dump spectrally (barycentric, per s-domain × η) onto another grid and evaluates the strong residual of every W equation there, at interior rows only. Same-grid check: every residual ≤ 4e-10, so the residual formulas match the solver.
- **Wk22 on ND30/NE60** (units of the respective equations):
  - **Interior, x ≥ 60:**
    - street vorticity equations a_k: ≤ 4e-6 (k=1), smaller for higher k;
    - street ψ equations: ≤ 3e-5 (ps1, 150 < x < 400), mostly ≤ 1e-5;
    - mean vorticity (R2/x²): ≤ 9e-6;
    - mean ψ equation R1: 1e-5–1.3e-4, growing with x.
  - **Blend zone [40, 60], weighted by (1−χ):** ≤ 3e-5 for k ≤ 3, but a4/a5 reach 1e-4 around x≈45–55. The nudge forces gal's higher-harmonic content, which W's ND20/NE40 space cannot represent there. Fix: project the nudge data onto W's polynomial space before nudging, or lower σ for k ≥ 4.
  - **Corners:** raw maxima (≈1e-3) sit at the inflow-lateral corners (x=40, η=±8), and for R1 at the far lateral corner near x≈2000, η≈8. These are corner-compatibility effects of the boundary data. At x=40 the (1−χ) weight kills them; the far corner needs compatible lateral/outflow data.
- **Verdict:** W's interior residual is at or below gal's Y≈3e-5 except a4/a5 in the blend zone (≈1e-4) and the far corner of R1.

## Blend-zone residual: diagnosis (Wk23: [40,60] split into [40,50] + [50,60], XK=1454)
- **Splitting [40,60] changed nothing:** a4/a5 off-node residual stays about 1.5e-4 at x≈50–55, so W's resolution is not the cause. In [40,50], gal's nudge data and W's a_k both have spectral tails ≤ 2e-6.
- **Term breakdown** at the weighted maximum (x=52.8, k=4): |res| 2.1e-4 ≈ the nudge term σ(a − a_g) at 2.0e-4. Advection and iωk cancel to 1e-3 precision; the triads contribute 9e-5. Same picture for k=5. For k=1 the nudge term is only 4e-5.
- **Meaning:** in the overlap, W (exact NS in wake coordinates) and gal disagree by |a_k − a_g| ≈ 2e-5 for k=4 (≈1% of the harmonic), and the nudge carries that disagreement as a forcing. In the composite field χ·gal + (1−χ)·W, the NS residual in the overlap is
  - χ R_gal
  - + (1−χ)·(W's PDE residual, which equals the nudge term)
  - + commutator terms ∝ ∇χ·(W − gal).
  So the W − gal mismatch itself is what Y sees. It is too large for k ≥ 4 at r≈50.
- **Most likely source:** gal's own error at r≈50. Its angular tail grows like r beyond r≈30 (doc 503), and the higher harmonics are hit hardest.
- **Fix:** move the overlap to where gal is accurate (x∈[25,40], i.e. X0=25, XN=40), not more W resolution. Check first by evaluating gal's residual estimator at r=25–40 vs 50.
- **Engineering (all in w_s3/couple):** cross-grid warm start (also used by RESID); malloc_trim after each factorization; nudge sampling chunked; XK=1454 to keep KW=6 under 7 GB.

## Resolution: W was coupled to the OLD gal orbit
- **The input:** every W run until now took its inflow, lateral and nudge data from /tmp/Kg0/orbit.npz (SIZE 6,10,128,10,G12:7,Z~40:48; 277k unknowns, untruncated lift), not the refined Lz12m/ck3 (G8:2:24:3:48:4, Z~8:96, lift |m| ≤ 128, 725k).
- **Old vs new gal in the blend zone:** they differ by
  - 1.3% in the mean vorticity at x=40, falling to 0.25% at x=55;
  - 2–7e-4 in the om_k.
  - This is not a time-phase shift: no single complex factor removes it.
  - Kg0's zone interface sat at r≈40–48, exactly where W took its data.
- **Wk24, W re-solved against Lz12m/ck3** (same split grid, warm start from Wk23, XK=1454): |dSrc| 9.9e-8 after 6 passes.
- **Off-node residual, ND30/NE60:**
  - Blend zone [40,60]: every street equation ≤ 6e-6 (a4 1.5e-4 → 2.4e-6), mean ≤ 1e-6.
  - At the former worst point (x=48, k=4) the nudge term is 4.4e-6, i.e. W and the refined gal agree to about 4e-7 in a4.
  - x ≥ 60 unchanged: street ≤ 3e-5 (ps1), mean vorticity ≤ 9e-6, R1 ≤ 1.3e-4.
- **Meaning:** W independently confirms the refined gal at r≈40–60 to ~1e-6. The overlap does not need to move. W's remaining contributions to Y are R1 (mean ψ equation, ≤ 1.3e-4, which needs converting to Y's norm) and the far lateral corner.
