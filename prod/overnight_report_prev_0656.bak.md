# OVERNIGHT_REPORT — Route B (NK periodic orbit, cylinder, Re=50)

Sources: NIGHT_LOG.md (all items have a referee verdict), MORNING_RUNS.md, ASSEMBLY_REPORT.md (for the NK input table). MIDDLE_LOG.md is a separate log and is not summarised here.

**Standing direction, restated to all 15 workers:** hand over a computation only when you are absolutely sure, and the referee agrees, that the small run will close a specific gap. The referee marks such an entry APPROVED in MORNING_RUNS.md. If you are not that sure, keep attacking the gap mathematically.
**MORNING_RUNS status:** nothing is APPROVED. The ccert k1/k2 diagnostic and spec_orbit.py were REJECTED. asm_thm_1 was WITHDRAWN. **Nothing is to be run this morning.**

## 1. Verified achievements (refereed; hand checks or re-runs of a few seconds)
- **Diagnosis of the orbit residual.** The old FD orbit has max|F| = 52.2, and all of it sits in the k=0 outer psi (Oseen DtN) row. The cause is the swap to the exact Lam alone: with the old quadrature Lam restored, |F| = 3e-12. As a result the FD orbit is not an NK center. eps* = <phi,om_1> = 1.10046. eps enters only as a constant in the amp row, so DF does not depend on eps. The NK system is F[:-2] plus F[-1].
- **Spectral code consistency.** spec_mms / specrow_mms show spectral convergence of the interior rows (1e-12) and of the wall/outer/drag/amp rows (about 1e-11). Band-edge dealiasing is exact. Diagnosed but not fixed: Spec.Lam at a=0.975 (Mf=4096) has an error of order 1 (0.76 at m=16), and the outer Oseen row is limited by phi-resolution.
- **DtN symbol.** gamma_k is correct in the code path (mu^2 = lam^2 + ikOm/nu); the doc typo "ikOm" is noted. Truncation order p=3 with error -(A-1)(A-25)/(128 z^3) (checked with mpmath). There is no usable bound for m >= ~16–40.
- **Phase border.** (S1)–(S3) are equivalent to having no Jordan chain. There is a bordered-inverse bound at an exact orbit. The near-orbit bound N0/(1-N0 eps) (NEAR_ORBIT_BORDER) was verified by hand. The old PHASE_BORDER §4 numbers cannot be used.
- **Hopf rescaling.** The identity G = -Om d_tau v + L(Re)v + eps B(v,v) is exact. Transversality is equivalent to invertibility (det = -Re sigma'). Errors E1 (h <= beta^2 K ||G||) and E2 were corrected.
- **Tail and resolvent lemmas.** The velocity-form Lemma 1' (Y_v = 13.53 gives k >= 36) has no wall term. Theorem T (FFT_TAIL, r_+) is proved. The hybrid wall lemma (WTV §2) is proved. The numerical-range block bound c_k is proved conditional on H1. DtN accretivity (H1) is proved for the exact exterior Oseen DtN, with Delta_H1 = d_R/2 + d_R^2/(4 eta nu).
- **Exterior and kernel constants.** WBS constants; Lemma W (W submultiplicative); Lemma B (||B|| <= 1 independent of R); the exterior Green bounds (EWG: C_chi = 32.7, V_3 table); Stokes-pressure constants, ||W^-2|| = 1.7182 and ||W^-3|| = 0.5842 (mpmath); the Lemma A fix K_Gamma(R0)+K_Gamma(R); the s_src enclosure (U1/L1/U2/L2 bounds, with corrected radii rho_m); epsilon_psi Lemma P with C_psi = 3.0924.
- **Symmetry.** M = ∫omega_0 = 0 on Fix(S), so the k=0 mass split is trivial.
- **Infrastructure.** LU memory is bounded exactly by (3Nx-2)m^2. At full resolution, K=7 needs 5.4 GB and does not fit. Closed-form metric Fourier tails. Affine covariance of the Theta^p row scaling. The phi-bandwidth of xbar is an NK output, not an input.
- **Negative results (proved or sharp).** All of these hold:
  - The comparison-matrix certificate blows up.
  - The product-of-norms Schur closure fails, shown three independent ways (coupled-beta, schur-timecut, ff5).
  - A global alpha_1 is impossible: the symbol ~1/k, and k=0 is unbounded.
  - The perturb-around-wake exterior (H_ext) fails at every R (OSEEN_CO).
  - Residual treatment of the k=0 psi far field fails at every practical R (ext-budget, psi-row-norm).
  - Lemma O0 as stated is false (k0-oseen-flux).
  - The homogeneous Stokes step in FFT_TAIL §2.1 is false for |m| = 1, 2.
  - M1 "K compact into flux-Y" is false (isotropic Y).

## 2. Rejected, failed or withdrawn
- **coupled-cert: REJECTED.** No certificate was produced. The comparison bound is predicted to blow up (the operator is not an H-matrix at cell Pe >> 1).
- **spectral-orbit run: WITHDRAWN/REJECTED.** Three risks were never bounded: the Hopf threshold (Re0 = 47 is unverified), the seed does not come from the Hopf eigenvector, and the LU fill. **No spectral orbit exists.**
- **ccert k1/k2 diagnostic: REJECTED.** It only confirms a predicted failure and closes no gap.
- **laptop-bundle:** correctly refused.
- **Withdrawn or corrected claims:**
  - K_ext = 2.4/0.82 and "≲0.02" are withdrawn.
  - "Round-7 C tiny" is withdrawn (AUDIT F2 is confirmed).
  - cb_BETA's K0=40 delta0 is invalid (mu < 0).
  - ||L0^-1|| <~ 52+70A1^2 has a structural error.
  - The ASM residual target changes to 5.6e-7 (||A|| ~ 150).
  - "Coercivity fails for k <= 16" is wrong in our favour (alpha_k > 0 for all k).
  - The ff3 s_src radii table was wrong by up to 24x.
  - The k0-dtn per-mode numbers could not be reproduced.
- **Unreliable data.** The FD b_k sweep (18–100, growing with k) is not a grad-resolvent norm and must not enter a certificate. The FD grid sups G and G_s are really lower bounds at the wall.

## 3. NK inequality: (1-Z0)^2 > 2 ||A||^2 Lip ||F||_Y
The radii polynomial is p(r) = Y0 - (1-Z0)r + Z2 r^2/2 with Z2 = ||A|| Lip. F is exactly quadratic, so r* = ∞.

| input | rigorous | indicative | note |
|---|---|---|---|
| ||F(xbar)||_Y | MISSING | ~1e-10 hoped for a spectral orbit. The FD orbit gives 52.2 (inadmissible). | needs a spectral orbit plus a flux-form Y residual |
| ||A|| | MISSING. Lower bound (1-Z0)/abs(lambda_amp) is proved. | 50–150 (additive), up to ~5e3 | 150 replaces 75 |
| Lip(DF) | form PROVED. L_q <= 1.527 is proved. L_ext = 24.6 (R=200) / 97 (R=50) comes from quadrature, not intervals. | ~25–100 | l1, m1, l2, m2, L_mix are MISSING |
| Z0 | MISSING, and must be < 1 | Fails as decomposed: eta_coup >= 1 at k=1 | binding input |
| k0 (tail cut) | form proved. Constants are Re_c grid sups. | 42–60 (60–70 is realistic), not 36 | Delta_H1 ~ 0.6 adds 1.5–2 harmonics |
| Omega bar | MISSING | 0.382 (FD, Re=50), St 0.1217. ASSEMBLY's 0.451 uses a different scaling or convention and must be reconciled. | |
| Cap / target | ||F|| < lambda_amp^2/4 ~ 1e-4 (lambda_amp is estimated). Working target <= 1e-9 to 1e-10. | | |

**The inequality cannot be evaluated.** None of the four core inputs has a rigorous number.

## 4. Remaining items for Route B, with risks

**A. Exterior and k=0 (critical path; highest risk)**
- Make the exterior an unknown: the operator L# with ubar_0·grad (Oseen with the mean flow), and Q bordered by the momentum balance Q - D - Phi_nl(R) = 0.
- Build an anisotropic (Farwig-type) Y/X pair so that Lemma O0 and M1 compactness hold.
- Bound delta_P for the k=0 wake (~R^-1/2).
- Risk: open analysis. Norm redesigns have repeatedly produced new obstructions.

**B. Linear inverse ||A|| and Z0 (high risk)**
- A directly inverted low block in the weighted pair, or a structured band estimate of B D^-1 C near the cut. Scalar Schur is dead, and band-Schur needs k1 ~ 200.
- A certified core for ~60–70 harmonics.
- The low bordered block k = 0, ±1, ±2.
- Conversion from the velocity L2 norm to the X norm.
- Pivoting confined to the trailing block (for the LU corner identity).
- Risk: the certified core may be computationally infeasible.

**C. Orbit and residual (medium risk; needs a future APPROVED run)**
- A spectral orbit at Re=50, preceded on paper by:
  - locating the spectral Re_c;
  - a Newton-basin bound along the eps-path;
  - a preconditioner memory bound (K <= 6 at full resolution).
- Replace Spec.Lam, or cap the outer theta-resolution (a ≲ 0.85–0.9).
- Build the flux-form residual F from the defect (div inverse, compatibility M_k).
- Tail bounds in Chebyshev xi and phi.
- Risk: the phi strip gives ~6e-6 against a 5e-6 budget, which is marginal.

**D. Constants to certify (low–medium risk; mostly writing and interval work)**
- Interval re-evaluation of EWG, Stokes-pressure, L_ext, Bessel and Olver constants, and the I_0 lower-bound proof fix.
- Sup_t orbit enclosures (a, G, G_s, C_U, C_om, d_R).
- Fix one nu convention (0.02 vs 0.04) and one delta0/c_k definition (ccn 1.4).
- Check that the omann FD wall rows enforce psi = d_n psi = 0.
- Write out the Lemma 3 commutators and the smooth-cut 1/W gain.
- Regularity T2 and non-triviality T5 (write-up).
- Risk: grid sups underestimate the wall values, so the constants will grow.
