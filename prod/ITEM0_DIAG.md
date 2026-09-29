# Item 0 — spectral Re_c 31 vs FD 46.34: mathematical diagnosis (by hand, UNREFEREED)
Facts: N16 toy -> 51.6; pilot N40/Np49/K5, Rn=100 -> 31.0; FD -> 46.34. Error grows 3x with resolution.
1. Not resolution: a consistent spectral discretisation converges geometrically; error growth with N means an
   inconsistent term (error not -> 0 as N grows).
2. Equations checked by hand (spec_core.resid): log-polar Laplacian e^{-2xi}(D_xi^2+D_th^2), advection
   e^{-2xi}(psi_th om_xi - psi_xi om_th), -Om d_tau, nu = 2/Re, lam = Re/4, mu^2 = lam^2 + 2 lam (ikOm),
   q2 = z(tc-1) - 1/2 + j2/(8z) + j2(z t^2 s^2/2 + tc/2) (= omann fixed form). All CORRECT.
3. The inconsistent term: the outer omega row is a LOCAL (frozen-theta, WKB) expansion of the exact DtN, valid
   for angular wavenumber m << sqrt(z). z = mu Rn ~ lam Rn ~ 800-1250, sqrt(z) ~ 30.
   The wake sine map clusters phi at theta = 0 by 1/delta(ln100) = 1/0.0628 = 16:
   Delta theta = 2 pi delta/Np = 0.008 rad => resolved m up to ~ pi/0.008 ~ 390 >> sqrt(z) ~ 30.
   The wake half-width at Rn is ~ z^{-1/2}: the unstable mode crosses the boundary EXACTLY at the WKB edge.
4. Prior validation gap: the exact-exterior test (MACHINERY) covered m <= 16 only: 1e-9 (m=0) .. 4e-5 (m=16),
   "next truncation order". Extrapolating the m^4 law: 4e-5 (390/16)^4 ~ 14 = O(10) row error at the finest
   resolved wake modes. Refining N/Np ADDS such modes => error grows with resolution (explains 51.6 -> 31).
5. Direction: the k=1 wake vorticity at Rn=100 is still e^{-100/156} ~ 0.5 of its size (decay length 156/k^2),
   so the outer omega row is fully active at k=1; an O(1) wrong Robin coefficient on the wake reflects instead of
   radiating (same mechanism as the Sept 24 R_c = 24/26.9 diagnoses) => spurious destabilisation => Re_c too LOW.
   k=0 (drag) should be nearly unaffected (steady symbol; wake mode content small).
Predictions (falsifiers): (a) weakening the wake map at the outer ring (delta(xi_max) -> ~0.5) or lowering Np
moves Re_c UP toward ~46; (b) drag stays put; (c) Rn=200 moves Re_c up (boundary vorticity e^{-200/156} ~ 0.28).
Fix (mathematical): the outer omega row must not be evaluated beyond its expansion. Options:
 F1 filter: apply the WKB row only to modes m <= m* ~ sqrt(z)/2 of the ring data (in theta-Fourier), and the exact
    K_m ratio (mu K_m'(z)/K_m(z), computable) for m > m* — no dynamic-range problem since the filter acts on W's
    high modes, which are O(1) locally.
 F2 exact channel DtN (gam-multiplier, already built and validated to 2nd order, MACHINERY §13) on the wake sector.
 F3 k-dependent Dirichlet omega_k = 0 at R_k with error e^{-R_k k^2/156} (xi-map to ln R_k: cheap in log-radius).

## Referee report 25 (adversarial; math + code reading only)
Code read: spec_core.resid (l.174-205), symbol (l.126-133), ssrc (l.103-124), omann.mu_of.

**(1) "Error grows with resolution ⇒ inconsistent term": PATCH (the inference is weak).**
- Two points only, and the SIGN FLIPS: the toy gives +5.3 (51.6), the pilot gives −15.3 (31.0).
- That is equally consistent with an under-resolved toy (positive error) plus a separate negative effect, or with a different branch or mode being tracked.
- The outer rows are truncated asymptotics, so a consistent scheme converges to a slightly WRONG limit. Only error that grows monotonically with Np at fixed N, K, Rn is the signature of a high-m defect.
- Needs ≥ 3 resolutions varying ONE parameter.

**(2) Equations and symbol: STANDS (checked).**
- F = νΔω − adv − Om ∂τ ω is ω_t + u·∇ω = νΔω.
- adv = (ψ_θ ω_ξ − ψ_ξ ω_θ)e^{−2ξ}, with u_r = ψ_θ/r, u_θ = −ψ_r. The free stream ψ ≈ r sin θ gives the wake at θ = 0, consistent with c = cos θ in the symbol.
- The time-harmonic sign is consistent: numpy fft index q ↔ e^{+i kt[q] τ}, ∂τ = i kt, and λ_e = i k Om. μ² = λ² + 2λλ_e = λ² + λ_e/ν is correct for (λ_e + ∂x − νΔ). The branch Re μ ≥ 0 is fine for k < 0.
- The m² term: −z√(1 + m²/z²) = −z − m²/(2z) + m⁴/(8z³) − ..., and cc·D2th = −(j2/2z) m² matches. The ssrc interpolant falls back to exact outside [Rlo, Rhi], so that alternative is excluded.

**(3) "WKB valid only for m ≪ √z": FAILS as stated.**
- The frozen-θ expansion is in m²/z²; its first neglected term is **m⁴/(8z³)**.
- The θ-variation (pseudo-differential) corrections are ∂θ^j q ∂m^j q ~ z · z^{−j}·(...), which the tsin and (t/2)c terms absorb at first order. The remainder is O(z^{−1}) even at m ~ √z.
- So the row is accurate up to **m ≪ z^{3/4}** (≈ 210 at z = 1250), not √z ≈ 35.
- The resolved-m count is VERIFIED: δ(L) = 0.0628, Δθ = 2πδ/Np = 0.0080 at Np = 49, so m_max ≈ 390.
- But the PHYSICAL wake content at Rn has width √(ν x)/Rn ≈ 0.02 rad, i.e. m ≲ 150. There the truncation error is 150⁴/(8·1250³) ≈ **0.03**, small. An O(1) row error arises only for grid-scale modes (m ≈ 300-390).

**(4) m⁴ extrapolation: PATCH.**
- The law is justified: the next term is +m⁴/(8z³), and m = 16 gives 8e-6, the same order as the observed 4e-5 (the rest is O(z^{−2}) terms).
- But the extrapolation should use the formula, not the ratio: at m = 390 and z = 1250 the error is **≈ 1.5** (not 14).
- It matters only if the discrete solution has O(1) content at the grid scale on the ring.

**(5) Toy grid: STANDS.** N16/Np21/K2 at the same Rn = 100 and DCHEB gives Δθ = 0.0188, so m_max ≈ 167 and an error ≈ 0.05. The toy has far fewer bad modes.

**(6) Direction and predictions: PATCH (plausible, not implied).**
- The pilot mode has St = 0.128, close to the physical value, and a nearly flat Re(ε) (Re changed by 6e-4 for ε² from 4e-4 to 0.026).
- That is either the physical mode shifted by a boundary reflection, or a weakly nonlinear boundary-localised mode. A high-m-only defect (3) barely touches a mode whose content sits at m ≲ 150. So the claimed mechanism would need grid-scale contamination of the ω trace.
- Predictions (a)-(c) are good falsifiers. Add (d): the eigenvector's ring-trace spectrum. The high-m hypothesis needs O(1) energy at m > 200.

**(7) Fixes F1-F3: PATCH.**
- **F1:** the "exact K_m ratio" is diagonal for v = e^{−λx}ω, NOT for ω. Converting between ω-modes and v-modes needs e^{λR cos θ}, which is exactly the e^{2λR} = e^{2500} dynamic range.
  - Applying the K_m ratio to ω's Fourier modes is wrong (the operators do not commute).
  - Workable version: **resum the frozen-θ symbol**, replacing −z − m²/(2z) with −√(z² + m²) (plus the same t, θ corrections), as a local pseudo-differential multiplier on the wake patch. There is no dynamic range and no polynomial blow-up. Or simply low-pass the ring data above m* ≈ z^{3/4}/2.
- **F2** (channel DtN): fine if validated at the relevant m.
- **F3** (Dirichlet ω_k = 0 at R_k for k ≥ 1): error ~ e^{−(R_k − Rn)νk²Om²}. With Om ≈ 0.38 (NOT 0.76; see the note below) the decay length is 1/(νOm²) ≈ **170/k²** (the text's 156 uses Om = 0.4; fine). Needs R_k ≳ 800 at k = 1 and a new DCHEB beyond Rn = 100. It also does not fix (B) below.

**Alternative cause MISSED (B): the outer ψ row at odd k.**
- G[:, −1, :] = ψ_ξ + Lam ψ − fs, with fs time-INDEPENDENT (free stream + s_src·D) applied to every harmonic. For k ≠ 0 this imposes a HARMONIC exterior (Laplace DtN).
- But at odd k the wake carries a nonzero circulation flux C_k = ∫ω_k dy out through the ring (report 21). It decays only on ~170/k² beyond Rn, so the k = 1 vorticity outside Rn = 100 is O(1), and ψ outside is NOT harmonic. The m = 0 (log/circulation) part of ψ_k at the ring is then mis-specified.
- This defect acts DIRECTLY on the physical k = 1 mode (m ≲ 150 content), with an O(|C_1|) error and the right symmetry class.
- It is resolution-dependent through how well C_1 is resolved at the ring. So it is a strong competing (or additional) explanation.
- Also check: the discretised Lam at the ring must treat the m = 0 ψ-mode (the circulation) consistently with Kelvin plus the outflow of circulation.

**Other alternatives checked, and excluded:**
- kt ordering vs fft: consistent.
- DthL/D2thL: the omann Dth at constant a = aL. This is correct IF the ring nodes use a(L). Verify self.thL matches the map used for the interior θ(φ) at ξ = L. A Jacobian mismatch there would produce exactly a grid-scale defect; cheap to assert.
- ssrc: falls back to exact outside the range.

**Best diagnosis:** undetermined between (A) the high-m ω-row truncation (the proposed cause, weakened by (3)/(4)) and (B) the odd-k ψ-row circulation defect. The branch-tracking possibility (Newton from the FD null vector jumping to Re = 31 in one step, 8 iterations) must also be excluded.

**Cheapest decisive test (one run, minutes):** no continuation. Take the stage-S spectral steady state at Re = 46.344 (already computed, 108 s). Compute the leading k = 1 eigenvalues of the linearised operator by shift-invert Arnoldi near i·0.38, for three outer-row variants at N40/Np49:
- (i) as is;
- (ii) the ω-row with ring data low-passed at m* = 150, or the √(z² + m²) resummation;
- (iii) the ψ-row for k = 1 with the m = 0 (circulation) mode released, or Rn doubled.
Also report the eigenvector's ring spectrum.

Read-out:
- (ii) moves the crossing to ≈ 46: (A) confirmed.
- (iii) moves it: (B).
- Neither moves it, and (i) is already stable at 46: the "31" is a continuation/branch artefact.
- Plus one Np sweep (33, 49, 65) at fixed N for (i).

**NOTE (erratum for A_ROUND4 reports 21-24):** Om ≈ 0.38 is the angular frequency in these units (St = Om/π, D = 2), not 0.76. Corrected values:
- odd-k decay length **≈ 170/k²** (not 43);
- ||∇H||_1 ≈ √π/(ν k Om) ≈ **117/k**;
- C̃ ≈ **10/k** |C_k|;
- ||H||_1 ≈ **175/k²**;
- the 𝔈 dipole constant ≈ **0.31/k**;
- **the Lamb 𝔈×ω entry ≈ 1.7 (NO LONGER SMALL)**;
- the ∇∇Ψ Z2 entry ≈ 75 at k = 1.
Z2 ≈ 3e3 is still dominant, but the report-22/23 "0.10" must be replaced.

## Round 2 (by hand): elimination + resolution count
### E1. A and B are shared with the FD pipeline, so neither explains spectral-vs-FD
- spec_core imports omann's ring objects verbatim: Lam = |m| (theta-Fourier), DthL, the fix=True q2/tsin/cc symbol, s_src. FD (omann annulus, 46.34 / farfield R_n=100 -> 46.8–48) uses the SAME continuum boundary rows.
- Note B is real but shared: Lam(m=0) = 0 and fs time-independent => (psi_xi)_{m=0} = 0 at every k≠0 => Gamma_ring,k = 0,
  i.e. the ring forbids oscillating net circulation (Kelvin: ikOm Gamma_ring,k = ring vorticity flux). Same in FD; FD still lands at 46–48 at R_n=100 => its effect at R_n=100 is a few %, not 50%.
- A likewise shared (same ring map a(L), same Np-type ring grid in omann).
- Same continuum operator ⇒ same continuum Re_c. So 31 must be DISCRETE (spectral-specific) or a continuation artefact.
### E2. Interior discretisation checked by hand
theta = phi - a sin phi, a = 1 - delta: phi_xi|theta = a' sin phi/(1 - a cos phi) = c (code: A1 snp/Th, A1 = -delta') ✓; d_theta = d_phi/Th ✓; L2 = Dxt² + Dth² ✓; G = L2 psi + e^{2xi} om ✓; F = nu L2 om/E2 - (psi_th om_xi - psi_xi om_th)/E2 - Om d_tau om ✓ (u_r = psi_th/r, psi = r sin th free stream); wall psi = psi_xi = 0 ✓; 3/2 dealiasing in tau, phi ✓. No consistency error found.
### E3. Resolution count — the k=1 wake wave is UNDER-RESOLVED in xi at N=40 (and badly at N=16)
- k=1 wake wave: streamwise wavelength lambda_x = 2 pi U_c/Om, Om = 0.38, U_c ≈ 0.85 ⇒ lambda_x ≈ 14 radii (uniform in x).
- In xi = ln r: lambda_xi(r) = 14/r. The wave lives on the wake axis from r ~ 3 to Rn = 100: lambda_xi = 0.14 at r = 100, 0.28 at r = 50.
- Chebyshev on [0, L], L = ln 100 = 4.61: spacing Delta xi(xi) = (L/2)(pi/N) sin(arccos x). Spectral accuracy needs ≳ pi points per wavelength: Delta xi ≤ lambda_xi/pi.
  ⇒ N ≥ (L/2) pi² r sin/14 = 1.62 r·sin. r = 50 (sin ≈ 0.83): N ≥ 67; r = 70 (sin ≈ 0.64): N ≥ 73; r = 90 (sin ≈ 0.4): N ≥ 58.
  ⇒ N_needed ≈ 75. N = 40 gives ~1.8 points/wavelength at r ≈ 50–70 (BELOW Nyquist 2); N = 16 gives ~0.7.
- In the pre-asymptotic (under-resolved) regime spectral errors are O(1) and of either sign — exactly the +5 (N16) / -15 (N40) pattern. No inconsistency is needed to explain it.
- Cross-check: Group C's own radial estimate was N ≈ 190–280; the pilot at N=40 was 5–7× below it. FD (h ≈ 0.065 in r) has ~200 points/wavelength: resolved.
- Angular check (not the problem): wake half-width at r: sqrt(4 nu r)/r = sqrt(0.16 r)/r rad (0.057 at r=50); ring Delta theta = 0.008 ✓.
### Verdict (proposed)
The 31 is the under-resolved k=1 wave in log-radial Chebyshev, not a bug. Predictions: Re_c(N) erratic for N < ~70, converging to FD's 46.3 geometrically for N ≳ 90; drag (k=0, no wave) already converged at N=40.
Structural lesson: log-radius Chebyshev compresses a uniform-in-x wave as 1/r; a map in xi (e.g. r-uniform or sinh stretching toward large r) cuts N_needed by ~3.
Consequence for the proof: x̄ must come from N ≳ 90 (or a remapped grid); item 0 is a sizing error, not an operator error.

## Referee report 26 (adversarial; math + code reading only; on "Round 2")
Code read: steadyom.py (l.3, 31, 42), hopfom.py (l.40-41), b4cert48.py (l.6-14), omann.Ann (xi grid l.26-27), spec_newton.hopf_seed.

**(E1) A and B shared with FD: B STANDS; A FAILS.**
- FD really uses the same continuum rows: steadyom.py l.2-3 and l.31 use omann.Ann's Lam and s_src ("rows MATCH omann.assemble"), and hopfom builds on steadyom/omann. FD Re_c = 46.344 comes from this pipeline (hopf_seed: steadyom + hopfom at RN, amap = AM; B4 certified eigen-crossing, b4cert48: Nr, Nt = 64, 48, amap = 0.75).
- **B (odd-k ψ-row circulation): shared.**
  - Lam(m=0) = 0 with a time-independent fs gives (ψ_ξ)_{m=0} = 0 at every k ≠ 0.
  - (ψ_ξ)_{m=0} is r times the mean u_θ over the ring, so Γ_ring,k = 0: the ring forbids oscillating net circulation. CORRECT.
  - FD with the same row lands at 46.3 (farfield 46.8-48). So B cannot explain spectral vs FD. STANDS.
- **A (high-m ω-row truncation): NOT shared DISCRETELY.**
  - The continuum row formula is shared, but the error is only activated by resolved ring modes with m ≳ z^{3/4}.
  - FD uses the CONSTANT map a = 0.75 (δ = 0.25) with Nt = 48. The ring Δθ = 2π(0.25)/48 = 0.033, so m_max ≈ 95 and the row error is 95⁴/(8z³) ≈ 5e-3.
  - The spectral ring uses δ(L) = 0.0628 (DCHEB) with Np = 49: m_max ≈ 390, row error ≈ 1.5.
  - "Same ring map a(L), same Np-type grid" is FALSE: the maps differ by 4x in δ. **A remains a spectral-specific candidate.** FAILS as an elimination.

**(E2) Interior discretisation: STANDS.**
- θ = φ − a sin φ gives Th = 1 − a cos φ (= δ at φ = 0).
- φ_ξ|θ = a' sin φ/Th, with a' = −δ'.
- ∂ξ|θ = ∂ξ + c∂φ and ∂θ = ∂φ/Th commute in (ξ,θ), so L2 = Dxt² + Dth² is correct.
- G, F, the wall rows ψ = ψ_ξ = 0, the 3/2 dealiasing in (τ, φ), and the u_r = ψ_θ/r convention are consistent. No consistency error.

**(E3) Resolution count: PATCH (numbers); the FD comparison FAILS.**
- λ_x = 2π U_c/Om = 2π(0.85)/0.38 = 14.05 ✓. λ_ξ = λ_x/r ✓ (along the axis). The requirement of π points per wavelength for Chebyshev is standard.
- Recomputed sin(arccos x) with x = 2 ln r/L − 1:
  - r = 50: x = 0.697, sin = 0.717, N ≥ 58;
  - r = 60: 0.63, N ≥ 61;
  - r = 70: 0.54, N ≥ 61;
  - r = 90: 0.30, N ≥ 44.
- So **N_needed ≈ 60-65** (not 75; the quoted sines 0.83/0.64/0.4 are off).
- At N = 40 this gives ≈ **2.0-2.3 points per wavelength** at r = 50-70: AT Nyquist, not below. At N = 16, ≈ 0.8.
- The near wake (r ≲ 20, where the absolute instability sits) is resolved at N = 40 (r = 10 needs N ≥ 16).
- **"Group C estimated N ≈ 190-280": MISATTRIBUTED.** That number (C_ROUND2 §A.5) is the tail-ENERGY Poincaré requirement of Lemma W for the Q_ξ tail bound, a rigor criterion. It is not a resolution estimate of the solution, so it is not a cross-check.
- **"FD h ≈ 0.065 in r, ~200 points/wavelength": FALSE.** omann's grid is UNIFORM IN ξ (np.linspace(0, ln Rn, Nr)). At Nr = 64, Δξ = 0.073, so at r = 60, Δx ≈ 4.4, i.e. **≈ 3.2 points per wavelength**, second-order FD (phase error (kh)²/6 ≈ 0.6).
  - FD's far wake is ALSO under-resolved, but DISSIPATIVE (upwind/second-order damping). The spectral scheme is non-dissipative (aliasing, no damping).
  - This is a genuine difference: under-resolved non-dissipative far-wake waves can reflect or destabilise; dissipative ones are damped out. It supports the spectral-specific mechanism, but for a different reason than claimed.
- The pre-asymptotic sign-flip argument is PLAUSIBLE, not proof: under-resolved spectral errors can take either sign.

**(Verdict) "31 = the under-resolved k=1 wave, not a bug": PATCH. Plausible, but not established over A.**
- **A continuation artefact is UNLIKELY.**
  - The C stage converged (|R| ≈ 8e-10) at amplitude ε = 0.02, and Re was flat under ε increments. A converged small-amplitude orbit implies a neutral discrete linear mode at Re ≈ 31: the DISCRETE operator really has a Hopf there.
  - The flat Re(ε) (a tiny Landau coefficient) is unusual for the physical mode. That points to a mode dominated by far-field or ring content, which fits BOTH E3 and A.
- **Existing records cannot discriminate.**
  - The toy N16/Np21 → 51.6: E3 predicts O(1) error of either sign (0.8 ppw); A predicts a small effect (m_max 167, error 0.05). Both are consistent.
  - The MMS tests check consistency, not far-wake wave resolution or ring-mode content.
  - The stage-S steady state is k = 0 only (no wave), so it says nothing.
- **A and E3 make OPPOSITE predictions under separate refinements.** Decisive cheap test (eigenvalue only, no continuation, at the stage-S spectral steady state, Re = 40/46.3, shift-invert near 0.38i):
  - **(T-A)** Np ∈ {33, 49, 65} at fixed N = 40. A predicts Re_c moves strongly with Np (more ring modes, lower Re_c). E3 predicts ~insensitive.
  - **(T-E3)** N ∈ {40, 56, 72} at fixed Np = 33. E3 predicts convergence toward ≈ 46 for N ≳ 60-65. A predicts ~insensitive.
  - Also print the eigenvector's (ξ, m) spectrum: E3 has energy in the top Chebyshev modes at large ξ; A has energy at m > 200 on the ring.
- Proof consequence: if E3 holds, x̄ needs N ≳ 65 (or an r-uniform/sinh remap), which conflicts with the memory estimate (PcHarm factors ∝ (N+1)² Np²: N = 65 gives ~2.6x of N40's 4 GB). If A holds, low-pass or resum the ω row (report 25, F1-patched).

| claim | verdict |
|---|---|
| E1-B shared | STANDS |
| E1-A shared | FAILS (FD δ = 0.25, m_max 95; spectral δ = 0.0628, m_max 390) |
| E2 | STANDS |
| E3 count | PATCH (N_needed ≈ 60-65; N40 ≈ 2 ppw) |
| E3 cross-checks | FAIL (Group C number misattributed; FD is ~3 ppw second-order, not 200) |
| Verdict | PATCH: plausible, not decisive vs A; continuation artefact unlikely; run T-A / T-E3 |

## Fixes APPLIED (spec_core.py; backup spec_core.py.bak_item0)
- Fix A: ring omega row's pure-m term cc*D2thL replaced by ring_m(cc) = j2*(z I - sqrt(z^2 I - D2thL)) via the exact
  eigen-decomposition of D2thL (recon err 8e-11). Agrees with the old row to 1.7e-6 on m=3; removes the m^4/(8z^3)
  error (≈1.5 at m≈390). Applied in both resid and the Jacobian. Toggle: Spec.RESUM.
- Fix E3: Spec.n_required(Om, k) = min Chebyshev N for pi points/wavelength of the k-th wake wave on xi = ln r.
  Om = 0.38: k=1 -> 62, k=2 -> 123 (wave present to r = min(Rn, 510/k^2)).
## Crushing the computation (math)
1. No diagnostic sweep needed: with Fix A on, A is gone by construction; E3 is removed by sizing N >= n_required.
2. log-radius is the wrong radial variable for an x-uniform wave (spacing grows like r). Hybrid map
   s = ln(1 + (r-1)/a): dr/ds = a + r - 1, log near the wall (boundary layer), linear far away.
   Requirement N ≥ (S/2) pi^2 max[sin·(dr/ds)/lambda_x], S = ln(1 + (Rn-1)/a). a = 20: S = 1.78,
   binding near r ≈ 40–60 ⇒ N_k=1 ≈ 42, N_k=2 ≈ 84 (vs 62/123): ~1.5x fewer radial points, ~2x less memory for k=2.
   (Needs DCHEB/delta refit on the new variable — every C-component must switch together; not applied.)
3. Harmonic budget: far-wave amplitude of harmonic k ~ eps^k e^{-k^2 r/170}; resolve harmonic k only up to the
   radius where it exceeds Y/10 ~ 1e-8: r_k = (170/k^2) ln(eps^k·1e8). This caps the k≥3 requirements below k=2's,
   so N is set by k = 2.
4. Net: the orbit solve at Re=50 needs N ≈ 123 (log map) or ≈ 84 (hybrid), Np = 49 unchanged, K = 5; no continuation
   from Re_c (seed from the FD orbit), no eigen-sweep.
