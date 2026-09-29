# Why the pointwise and dealiased Re_c disagree at (40,49): a φ-resolution law (by hand, for referee 35)

## 1. The wake map caps Fourier convergence, whatever the flow is
Map θ = φ − a sinφ, a = 1 − δ(ξ). Every metric coefficient (1/Th, c = a' sinφ/Th, Th^{-3} in C1a) and every
smooth-in-θ field composed with the map is analytic in φ only up to the zeros of dθ/dφ = 1 − a cos φ, at
Im φ = ± arccosh(1/a). So Fourier coefficients decay at best like ρ^|m|, with
    ρ(a) = e^{−arccosh(1/a)} = (1 − √(1 − a²))/a  ≈ 1 − √(2δ)   (Th^{-1} = (1−a²)^{-1/2}(1 + 2Σρ^m cos mφ) EXACTLY).
At the ring, δ = δ(ln 100) = 0.0628 (a = 0.9372): ρ = 0.696, ln(1/ρ) = 0.363.
At the wall, δ = 0.25: ρ = 0.451 (harmless).

## 2. Error budget → an a-priori Np law
- Truncation/aliasing at |m| = M = (Np−1)/2 leaves a relative defect ~ ρ^M in each product.
- Every such defect is multiplied by metric factors up to max Th^{-1} = 1/δ = 16 at the ring. The Laplacian and
  C1a carry Th^{-2..3}, but those are exact collocation in resid.
- Pointwise and dealiased products differ exactly by the folded-back tail, so their DIFFERENCE is ~ (1/δ) ρ^M × (size of
  the advective coupling).
- At (40,49): M = 24, ρ^24 = 1.7e-4, × 16 = 2.7e-3 relative. The advective coupling in the growth-rate budget is
  |u·∇| ~ Ω ~ 0.37, so the eigenvalue difference is ~ 1e-3 per unit coupling. Summed over the ring/wake region
  (the mode lives there), a few e-3 to 1e-2 — MATCHING the measured 9e-3 (Re 44: −1.15e-2 vs −2.1e-3).
- Refinement at (64,105) changes δ? No: δ is fixed by DCHEB. M = 52 gives ρ^52 = 6.6e-9. So (64,105) should make the
  two discretisations AGREE, and the earlier pointwise "unstable at Re=44" there is a different effect (see §4).
- Required: (1/δ) ρ^M ≤ tol ⇒ M ≥ ln(1/(δ·tol))/ln(1/ρ). For tol = 1e-6 at δ = 0.0628: M ≥ 45.7 ⇒ Np ≥ 93.
  Np = 49 violates the law by ~2x. This explains the 8-unit Re_c split without any bug.

## 3. Optimal map strength (minimise Np)
Two constraints on the ring strength δ_R:
  (i) convergence: Np ≥ 2 ln(1/(δ_R tol))/√(2δ_R) + 1;
  (ii) wake resolution: the ring grid spacing at θ=0 is 2πδ_R/Np ≤ (wake half-width at R)/3 = √(4νR)/(3R) = 0.0133
      ⇒ Np ≥ 2πδ_R/0.0133 = 472 δ_R.
  δ_R:   0.063 → max(30, 93) = 93 ; 0.10 → max(47, 72) = 72 ; 0.12 → max(57, 65) = 65 ; 0.13 → max(61, 63) = 63 ;
         0.14 → max(66, 61) = 66.
  OPTIMUM δ_R ≈ 0.13, Np ≈ 63–65 (odd: 65). The current map (δ_R = 0.063) is over-clustered: it resolves the wake
  2x better than needed but pays in Fourier convergence.
  Change: refit DCHEB so that δ(0) = 0.25 and δ(L) = 0.13 (e.g. 0.25 e^{−0.142ξ}); one definition, used everywhere.

## 4. Predictions (falsifiable, each a single eigenvalue)
P1. With the new map, at Np = 65 (N = 40), pointwise and dealiased Re_c agree to ≤ 0.2.
P2. At the current map, raising Np alone (49 → 97) at N = 40 makes them agree. Raising N alone does not.
P3. The (64,105) pointwise "unstable at Re=44" (+1.1e-2) was the frozen-Om it0 value with Om = 0.36 far from the mode's
    0.3525. It is NOT an aliasing effect at M = 52. It needs its own check (a converged Om iteration and the dealiased
    block at 64×105): if the two agree there, Re_c(64,105) < 44 is a genuine resolution trend and not a bug.

## Referee report 35 (adversarial, math only)

**§1 Analyticity strip: PATCH (right for the metric; wrong as stated for fields).**
- 1/Th = 1/(1 − a cos φ) has poles at cos φ = 1/a, i.e. Im φ = ±arccosh(1/a). So ρ = e^{−arccosh(1/a)} = (1 − √(1 − a²))/a = 0.6948 at a = 0.9372. The Poisson-kernel expansion (1 − a²)^{−1/2}(1 + 2Σρ^m cos mφ) is exact. ✓ c = a' sin φ/Th and Th^{−3} have the same strip. ✓
- **"Every smooth-in-θ field composed with the map is capped" is FALSE.** θ(φ) = φ − a sin φ is ENTIRE, so f∘θ is analytic wherever θ(φ) stays in f's domain; the critical points of the map are not singularities of f∘θ.
- The fields' φ-strip is set by the FLOW (e.g. the wake, the width in θ mapped by 1/δ). What IS capped at ρ is every term carrying a metric factor: Dth f = (1/Th)∂φ f and Dxt's c∂φ f.
- In resid those factors enter the advective product (pst = Dth ψ, omt = Dth ω). So the conclusion "products have ρ^m tails" survives for the terms that matter.
- (1 − √(2δ) ≈ 0.646 is only a rough approximation; use the exact 0.695.)

**§2 Error amplification: PATCH (the mechanism is plausible, but the magnitude is not derived).**
- "Pointwise vs dealiased differ exactly by the folded tail": STANDS. 3/2-padding gives the exact truncation of the product, while the pointwise product folds the |m| ∈ (M, 2M] content back. The metric × field collocation products are COMMON to both schemes, so the difference is only the advective product's aliased tail. ✓
- **The amplifier is not 1/δ.** The Fourier TAIL coefficients of 1/Th are 2ρ^m/√(1 − a²) ≈ **5.7 ρ^m** at the ring (√(1 − a²) = 0.349). The sup value 1/δ = 16 is not the tail prefactor. So the relative tail is 5.7 × 1.7e-4 ≈ 1e-3 (not 2.7e-3).
- **The order-of-magnitude match to 9e-3 is not honest as written.** Going from a 1e-3 relative product defect to an eigenvalue shift needs the mode's sensitivity (⟨p, δA q⟩ with the adjoint), not "|u·∇| ~ Ω ~ 0.37, summed over the region". That step carries an unexplained factor of ~10-20.
- The mechanism is PLAUSIBLE. The eigenvalue sensitivity (one adjoint and one ⟨p, (A_pw − A_dl) q⟩, available from the two blocks) would make it quantitative. Please compute that instead of the heuristic.

**§3 Wake-resolution constraint and optimisation: PATCH (δ_R ≈ 0.13 is not robust).**
- The constraint "Δθ <= half-width/3 = 0.0133" is ad hoc and not tied to tol. For a Gaussian profile of std w, the equispaced aliasing error is ~ e^{−2π²(w/h)²}. At tol = 1e-6 this needs only h <= 1.19 w.
  - With w = √(2νR)/R ≈ 0.028 rad, the ring needs h <= 0.034, i.e. Np >= 185 δ_R (not 472 δ_R).
  - Balancing against (i), with the corrected amplifier 2/√(2δ), gives an optimum **δ_R ≈ 0.2-0.25 at Np ≈ 45-50**: much weaker clustering than 0.13.
  - So the optimum depends on the resolution criterion by a factor of ~2 in δ_R. Also check it against the actual mode's φ-spectrum (the k = 1 eigenvector at the ring), not the Gaussian model.
- The δ(ξ) profile check along the wake (r from 1 to 100): with δ = 0.25 r^{−0.142}, the requirement Np >~ 12 r^{0.36} is binding only at the ring. ✓

**§4 Predictions.**
- **P1** (new map, Np = 65: agreement to <= 0.2): a good falsifier. ACCEPT.
- **P2** (Np 49 -> 97 at N = 40 closes the gap; raising N alone does not): the most DECISIVE and cheapest test (two block builds per Re). **Run it before changing DCHEB.**
- **P3: PATCH.**
  - The explanation (it0 used Om = 0.36 vs the mode's 0.3525) is plausible: the ring symbol's phase ~ kOm·R changes by ≈ 0.75 rad for ΔOm = 0.0075, an O(1) change of the Robin coefficient in the wake sector. So an unconverged frozen-symbol iterate can move the growth rate by ~1e-2. But it is unverified.
  - **The fallback reading is WRONG:** "if the two agree at (64,105), then Re_c < 44 is a genuine resolution trend and not a bug". The physical Re_c ≈ 46.7 is robust (blockage at R = 100 changes it by < ~0.5). A converged, agreeing Re_c(64,105) < 44 would indicate a DEFECT (the ring rows, the conjugation or Φ, the block assembly), not physics.
  - Also, Om ≈ 0.3525 at (64,105) against 0.3766 at (40,49) is itself a 7% frequency drift. That is a red flag in the same direction.

**Does changing DCHEB break anything proved?**
- No theorem is invalidated, because everything δ-dependent was computed FOR the given δ. But all of the following must be recomputed or refit:
  - C1a Metric: dcoef is asserted equal to DCHEB, so it is automatic, but the cell/Wiener costs change;
  - spec_tail / spec_tail2: Lemma W and Φ' constants (h, s, e_J, Θ, M* = 51, the buffer ρ_max = 0.695 which IS this ρ, b = 24, M_fin = 75);
  - the C3 φ-tail rule;
  - the Φ polynomial (phi_coeffs is fitted on the DCHEB geometry: refit it and re-assert the degrees);
  - the ring objects (omann Ann with a = aL: automatic);
  - the Fix-A resummation (automatic).
- Group A's weights (W, Ŵ, V) and constants are map-independent: unaffected.
- A frozen "one δ" definition must be re-frozen and re-referenced in all consumers (the round-2 rule).

**A better map?**
- The sine map places the singularity at ≈ √(2δ) for clustering δ.
- The Möbius/tan map θ = 2 arctan(ε tan(φ/2)) has θ'(0) = ε and singularities at Im φ = 2 artanh(ε) ≈ 2ε. For small δ that is WORSE (2δ < √(2δ)).
- A strip of order √δ is essentially optimal for a single periodic map with density ratio 1/δ (a Schwarz-lemma-type constraint). So a 2-parameter map (adding b sin 2φ) gains only constants; worth a numerical scan of ρ versus clustering, but no order change.
- Structurally better options:
  - (a) a φ-multidomain (a wake sector with its own Chebyshev basis). This decouples wake resolution from global Fourier convergence, but it is a big code change.
  - (b) since dealiasing is exact in C1a, just raise Np (P2): cost ∝ Np² in the PC memory.
  - (c) the map-strength reduction proposed (δ_R ≈ 0.2), with the corrected constants.

| item | verdict |
|---|---|
| §1 strip | PATCH (metric factors are capped at ρ = 0.695; fields are not capped by the map per se) |
| §2 folded-tail difference | STANDS |
| §2 amplifier 1/δ | PATCH (tail prefactor ≈ 5.7, not 16) |
| §2 magnitude match 9e-3 | not demonstrated; compute the adjoint sensitivity |
| §3 wake constraint / optimum | PATCH (criterion ad hoc; a tol-consistent version gives δ_R ≈ 0.2-0.25, Np ≈ 45-50) |
| P1 | accept |
| P2 | accept; run FIRST (decisive, cheap) |
| P3 | plausible but unverified; the "Re_c < 44 = genuine trend" reading FAILS (it would be a defect) |
| DCHEB change | nothing proved breaks, but a list of recomputations (above) |
| better map | none better in order; multidomain or raising Np are the structural alternatives |

## Readout (Sept 26, Re=44, (40,49), saved steady state; /tmp script sens.py)
- lam dealiased −1.1484e-2+0.36624i, pointwise −2.070e-3+0.37407i: actual diff +9.41e-3+7.84e-3i.
- |A_pw − A_dl|/|A_dl| = 7.4e-4 (small operator difference).
- First-order adjoint prediction <p,ΔA q>/<p,Mq> = −1.95e-2+1.8e-3i: WRONG SIGN, 2x magnitude => first-order theory fails.
- Eigenvalue condition number κ = |p||Mq|/|<p,Mq>| = 5.99e2 (highly non-normal mode).
- Where ΔA acts: entirely in the ω rows, concentrated at r ≈ 45–97 (top: r=93.8, 44.6, 97.2, 71.2, 57.6), NOT at the wall.
- Mode's φ-spectrum (|ω_m|/max at m=0,6,12,18,24): r=10: 1, 8e-2, 3e-2, 7.5e-3, 7.6e-3 (plateau);
  r=44.6: 1, .33, .13, 2.4e-2, 5.6e-3; r=93.8: 1, .22, 6e-2, 4.6e-2, 5.4e-2 (flat); r=100 (ring): 1, .22, 4e-2, 3.7e-2, 0.11 (RISING).
=> The Hopf mode itself is unresolved in φ at r ≳ 45, with grid-scale content GROWING toward the ring. Both Re_c values at (40,49)
   are unconverged; the ring-row/grid-scale interaction (candidate A-type) is active on the mode, not just a metric-tail effect.

## Ring low-pass readout (Sept 26; spec_pc ring_lowpass flag, diagnostic only, default off)
Growth rates, dealiased / pointwise (Om in parentheses ~0.36–0.377):
 Re=44: none −1.15e-2/−2.1e-3 ; lp16 +6.8e-3/+3.1e-3 ; lp12 +7.5e-3/+2.3e-3 ; lp8 +5.7e-3/+1.8e-3
 Re=46: none −9.3e-3/−6.6e-4 ; lp16 +9.3e-3/+4.6e-3 ; lp12 +9.9e-3/+4.2e-3 ; lp8 −3.1e-3/+3.4e-3
 Re=48: none −7.2e-3/+6.3e-4 ; lp16 −8.5e-3/+5.8e-3 ; lp12 −1.16e-2/+5.9e-3 ; lp8 −2.1e-3/+5.0e-3
The interior spectrum at r=94 gets WORSE with the filter (m=24: 5e-2 -> 0.13–0.46), and the Re-dependence becomes non-monotone
(mode switching likely). VERDICT: the ring is not the SOURCE of the grid-scale content; the filter shifts the eigenvalue by O(1e-2)
because the mode is hypersensitive (kappa ~ 600) and lives largely in r >~ 45, where Np=49 does not resolve it.
The ring treatment moves Re_c by more than 8 units; Np resolution at r >~ 45 is the binding issue => P2 (Np 97 at N 40) next.

## EXACT MECHANISM readout (Sept 26; Re=44, 40x49, no sponge; /tmp mech.py, mech2.py; spec_pc dealias may now be a dict
## {'coefs':{...},'rmin','rmax'} — dealias selected coefficients/radii only; backup spec_pc.py.bak_dlsel)
Total split (dealiased − pointwise growth): −9.38e-3.
BY COEFFICIENT (dealias one at a time):
  ox −1.3e-4 | ot +1.5e-4 | pt −1.95e-3 | px −1.31e-3
  => the split lives in pt, px, i.e. the BASE-VELOCITY advection of the perturbation vorticity, ū·∇ω′ (O(r)-large
     free-stream coefficients times an unresolved ω′). It is not in the base-vorticity-gradient terms.
  The single swaps sum to ~35% of the total: non-additive, as expected at κ ~ 600.
BY RADIUS (dealias everything, one band at a time):
  [1,1.5) +4e-5 | [1.5,3) +1e-4 | [3,8) −1.9e-4 | [8,25) +1.9e-3 | [25,60) −4.8e-3 | [60,101) −7.1e-3
  => the whole split comes from r > 25. The near-body region (the physical wavemaker) contributes ~1e-4.
CONJUGATION ON/OFF (same grid): growth pointwise/dealiased = −2.10e-3/−1.15e-2 (conj) vs +1.90e-2/+2.32e-2 (no conj).
  => the discrete eigenvalue moves by 2-3e-2 with formulation: it is formulation-sensitive at the 1e-2 level.
WHERE THE MODE'S HIGH-m CONTENT SITS (physical ω, high-pass |m| ≥ 12, dealiased conj mode):
  r=20: max at θ=2.30 (upstream side), 3e-4 (4% of peak) — small;
  r=45: max at θ=−0.13 = wake FLANK (~2 wake half-widths, y ≈ −6), 7e-4, where |ω| = 9e-4 (~9% of peak);
  r=94: max at θ=−0.74, y ≈ −63 = INSIDE THE CONJUGATION BAND (ym=65, bw=20), where |ω| = 1.1e-3 = 10% of the wake peak.
        Physically ω ≈ 0 there.
EXACT MECHANISM:
  Spurious, φ-unresolved vorticity in the outer region r > 25, created at
    (a) the conjugation band, where e^{ikΦ} varies faster than Np=49 resolves; and
    (b) the wake flanks, where the map spacing has already grown.
  It is advected by the O(r) free stream through the pt/px products. The Hopf mode is strongly non-normal (κ ~ 600, convective),
  so this outer content moves λ by ~1e-2, hence Re_c by ~8. Pointwise vs dealiased merely treat that aliased content differently.
  The near-body physics contributes ~1e-4.

## Band-out test (Sept 26; conj band moved to ym=150/bw=20 and ym=300/bw=40, i.e. outside r ≤ 100)
 pointwise: growth 44/46/48 = −1.02e-2 −9.31e-3 −8.47e-3 (no crossing); high-pass content 30–40% of peak at θ ≈ ±1.4–1.6 (the SIDES).
 dealiased: −8.7e-5 +2.0e-3 +4.0e-3 ⇒ Re_c = 44.08 (44.05 for ym=300), Om 0.388; high-pass 5–7% at wake flank / θ = 0.6.
VERDICT: the split does NOT close. It moves. With the band gone, Φ ≈ (Ω0/U_c)·g(x) varies in angle on the sides too, and the
side content (where the potential part of the mode lives) becomes the unresolved spurious content.
REFINED EXACT MECHANISM:
  At r ≳ 25, 49 φ-points cannot resolve EITHER representation of the k=1 far field:
    - physical frame: the wake wave's phase e^{−ikΩx} varies across the flanks and sides;
    - conjugated frame: the phase field e^{ikΦ} varies wherever ∇Φ ≠ 0 off the wake core (band, flanks, sides).
  The unresolved content is advected by the O(r) free stream (pt/px products) and, through κ ~ 600, moves λ by ~1e-2.
  Conjugation relocates the unresolved region (band → sides); it does not remove it. No choice of Φ with ∇Φ ≠ 0 on the potential
  region avoids it at this Np.

## Wedge test (Sept 26): Phi multiplied by angular window (1-tanh((|th|-th0)/wth))/2, band at ym=300; (40,49), Re 44/46/48
 dealiased th0=0.35: -3.06e-3 -5.6e-4 +1.91e-3  Re_c 46.45 Om 0.385
 dealiased th0=0.25: -3.33e-3 -7.7e-4 +2.03e-3  Re_c 46.56 Om 0.375
 pointwise th0=0.35: +5.9e-3 +8.4e-3 -8.6e-3 (non-monotone: mode hop) Re_c 47.3 ; th0=0.25: Re_c 42.3
 Phi=0: pointwise +1.9e-2..+1.6e-2, dealiased +2.3e-2..+2.6e-2 (both unstable at 44, far off)
VERDICT: dealiased + wedge-Phi is robust (Re_c moves 0.1 across wedges, ~46.5, Om ~0.38). Pointwise is aliasing-contaminated
 and erratic under Phi changes -> drop it as a comparison. Remaining check: same dealiased wedge at Np=65 (needs steady states).
 Residual high-m in dealiased: 6-10% at r94 on centreline and r45 flank.

## Referee report on the wedge test (Sept 26)
Read: the spec_core.py diff vs .bak_wedge (the phi_target angular window), /tmp/claude-0/wedge.py, and the readout.

**(a) Pointwise non-monotone growth: "mode hop" NOT shown. Tracking failure is equally likely.**
- wedge.py picks i = argmin|λ − σ| with σ = i·Om, iterating Om <- Im λ from Om = 0.37 INDEPENDENTLY at each Re (5 iterations max).
- There is no eigenvector-overlap tracking, no Im > 0.05 filter, and no report of whether the Om iteration converged (the last iterate is used silently).
- Closest-to-σ with a moving σ can jump between nearby modes without any physical mode crossing. A quadratic fit through non-monotone data (Re_c = 47.3) is meaningless.
- To call it a mode hop, print per Re:
  - the converged Om and the iteration count;
  - the 6 eigenvalues nearest σ;
  - the overlap |⟨q_Re, q_Re'⟩| between successive Re (normalised).
  A hop shows as two branches with continuous λ(Re), each with high self-overlap.

**(b) Is 0.1 wedge-robustness enough to drop pointwise? Only partly.**
- Φ is an exact change of variables, so any Φ-dependence of λ is pure discretisation error. The dealiased Re_c moving by 0.1 across two wedges is a genuine consistency check for Re_c. ✓
- But **Om moves 0.385 -> 0.375 (a 2.7% change)**. That is 10x the report-37 criterion (1e-3), so the dealiased MODE is not Φ-robust.
- The dealiased eigenvector still has **6-10% high-m content** at r = 94 (centreline) and r = 45 (flank): it is NOT resolved.
- Dropping pointwise as the REFERENCE is fine: dealiased is the scheme that Newton and C1a use. But keep pointwise as a free convergence indicator. At adequate Np the two must agree, so their disagreement at Np = 49 is itself evidence of under-resolution.

**(c) Other problems.**
1. **The wedge creates a new resolution hazard.**
   - With wth = 0.1 at th0 = 0.25-0.35 and Φ ≈ A·g ≈ 0.447 × 95 ≈ 42 rad near r = 100, the target has Φ_θ ~ 42/0.1 ≈ 400 at the wedge edges.
   - The potential part of ψ_k there (y ≈ 25-35, amplitude e^{−kΩ|y|} ≈ 1e-4-1e-5) is multiplied in ψ̂ = e^{ikΦ}ψ by an angular oscillation of wavenumber ~ 400 >> Np/2 = 24. That is aliased.
   - This plausibly explains the flank high-m content AND the pointwise erratic behaviour. Aliasing that the dealiased scheme partly suppresses would show exactly this pattern.
   - Widen the window: wth >= 0.3, or better, use the y-band construction of report 27 (option c) with a small χ', rather than a sharp angular cut.
2. **The polynomial fit cannot represent the window.** Φ is the degree-(24, 12) polynomial fitted by phi_coeffs. A tanh window of width 0.1 rad is below the φ-cosine resolution (≈ 0.26 rad at θ ≈ 0.3). So the actual Φ is a SMOOTHED, RINGING version of the target.
   - Gibbs ringing of a ~42 rad feature at degree 12 can leave several radians of Φ OFF the wedge, so "Φ = 0 off the wake core" is not true for the Φ actually used.
   - Report max|Φ − Φ_target| and max|Φ| on |θ| > th0 + 2 wth. It is harmless in principle (any smooth Φ is exact), but it is where the hidden gradients sit.
3. **Φ = 0 shows both discretisations unstable at Re = 44** (growth ≈ +2e-2). This confirms that the unconjugated scheme at (40,49) is badly under-resolved (report-26 E3). It supports the conjugation, not the claim that the conjugated result is converged.
4. The **report-36/37 diagnostics were not run** for the wedge case: the adjoint profile, the wavemaker location, κ. With 6-10% unresolved outer content and a boundary-controlled adjoint, the Φ-robustness of Re_c may reflect the outer region's behaviour, not physics. Print κ and the wavemaker profile for the dealiased wedge modes.
5. ym = 300 puts the band outside the domain, so χ ≈ 1 everywhere for r <= 100. That is fine, but the wedge now does the band's job, with the hazard in (1).

**Is Np = 65 the only remaining check? NO.** Before trusting Re_c ≈ 46.5:
- (i) a smooth wedge (wth >= 0.3) or the y-band, with the fitted-Φ residual reported;
- (ii) dealiased at Np = 65 and Np = 97, with the same Φ;
- (iii) proper mode tracking (overlap) and the converged-Om report;
- (iv) κ and the wavemaker profile;
- (v) PASS: Re_c within 0.1 and Om within 1e-3 across (ii), the pointwise/dealiased agreement within 0.2 at Np = 97, and the wavemaker at r <= 5 (or the sponge of report 37 if not).

| claim | verdict |
|---|---|
| (1) dealiased + wedge robust to 0.1 | PARTLY: Re_c yes; Om moves 2.7%; the eigenvector has 6-10% unresolved high-m |
| (2) pointwise aliasing-contaminated, drop it | drop as the reference, KEEP as a convergence check; the erratic behaviour may be caused by the sharp wedge |
| (3) Np = 65 is the only check | NO: smooth the wedge, Np = 65 and 97, mode tracking, κ/wavemaker |
| (a) mode hop | NOT shown; tracking failure equally likely; print the overlaps, Om and the spectrum |

## Smooth wedge + mode tracking (Sept 26, /tmp/claude-0/wedge2.py). wth=0.3, band ym=300; overlap-tracked, all Om converged (3-4 its)
 Phi fit: rel err 1.6e-3; max|Phi| outside wedge (|th|>th0+2wth) = 0.22 (th0=.35), 0.14 (th0=.5) vs max ~40. Fit OK.
 th0=0.35: pntw Re_c 45.23 Om .370 ; deal Re_c 41.54 Om .356
 th0=0.50: pntw Re_c 53.29 Om .380 ; deal Re_c 47.84 Om .385
 Overlaps 0.986-0.998 (no hops within a run). BUT the nearest-eigenvalue lists show a SECOND branch within dOm~0.03
 (deal: Om .356 vs .384/.385), and which branch leads flips with th0 (Re48 th0=.5 has +9.8e-3+0.353i beside the tracked mode).
VERDICT: the earlier 0.1 robustness (46.45/46.56) was a coincidence of the sharp wedge. With a resolvable wedge, Re_c spans 41.5-53.3.
 Two near-degenerate k=1 branches (Om ~0.355 and ~0.385) exchange dominance under an exact change of variables => at Np=49
 at least one is a discretisation artefact. Np=49 cannot settle Item 0; next discriminator is Np=65/97 with fixed Phi.

## Referee report on "Smooth wedge + mode tracking" (/tmp/claude-0/wedge2.py)
**Claim "at Np = 49 at least one branch is an artefact; Item 0 needs Np = 65/97 with a fixed Φ": the first part STANDS; the second is INCOMPLETE.**
- Φ is an exact change of variables (ring rows act on physical harmonics), so any Φ-dependence of λ is discretisation error. A Re_c spread of 41.5-53.3 means Np = 49 cannot decide Item 0. ✓
- The fit check (rel err 1.6e-3; |Φ| off-wedge <= 0.22 of max ~40) and the overlap tracking (0.986-0.998, all Om converged) are fine. ✓

**Three problems with the evidence.**
1. **The second branch is not computed self-consistently.** The "nearest" eigenvalues (e.g. +9.8e-3 + 0.353i at Re 48, th0 = 0.5) come from the operator frozen at the TRACKED branch's Om (≈ 0.385).
   - An Om mismatch of 0.03 changes the ring-symbol phase by ≈ kΔOm·R ≈ 3 rad, and it changes the conjugation's ∂τ weight. That is an O(1) change in the ring row.
   - So the second branch's growth rate is unreliable until it is iterated to ITS OWN Om. "The branches swap dominance" is not established; iterate both branches self-consistently.
2. **The Re_c "span" compares DIFFERENT branches.** The dealiased tracked mode has Om = .356 at th0 = .35 but .385 at th0 = .50. A like-for-like comparison per branch is needed before quoting the spread as discretisation error.
3. **Aliasing is not the only candidate.** Report 36 found the discrete wavemaker at r ~ 50-70, i.e. boundary (outflow) control. One of the two branches may be an OUTFLOW-reflection artefact (the uniform-Oseen ring row vs a wake deficit of ≈ 0.2 at Rn = 100). If so, raising Np alone will NOT remove it. Np = 65/97 without an outflow fix may just resolve the artefact better.

**Minimal decisive test (at Np = 49 FIRST; seconds, reuses the cached steady states):**
- Fixed Φ (th0 = 0.5, wth = 0.3), dealiased, Re = 46 only.
- For EACH branch (seeded at Om 0.355 and 0.385), iterate to its own converged Om with overlap tracking. Record λ, κ = ||p|| ||q||/|⟨p, Mq⟩|, and the velocity-based wavemaker radial profile.
- Repeat with the k >= 1 sponge of report 37 (tanh ramp; R_b = 40, σ0 = 0.1, and a second point R_b = 50).
- Read-out:
  - a branch whose λ moves by >> 1e-3 with the sponge, or whose wavemaker peaks at r > 10, is an OUTFLOW artefact;
  - a branch insensitive to the sponge, with its wavemaker at r <= 5 and moderate κ, is the physical candidate.
- **Only then** Np = 65/97 (needs steady states at those grids), on the surviving branch with the same Φ and sponge. PASS: Re_c within 0.1 and Om within 1e-3 across Np, and across th0 ∈ {0.35, 0.5}.
- If BOTH branches survive the sponge test, aliasing is the explanation, and Np = 65/97 is the right next step, as you propose.

| item | verdict |
|---|---|
| Np = 49 cannot settle Item 0 | STANDS |
| "two branches swap dominance" | NOT established (the second branch is frozen at the wrong Om) |
| Re_c span 41.5-53.3 | partly a branch mismatch; compare per branch |
| "needs Np = 65/97" | INCOMPLETE: run the sponge/wavemaker discrimination at Np = 49 first (seconds); the outflow artefact is not cured by Np |

## Branch test (Sept 26, /tmp/claude-0/branch.py): Re=46, dealiased, th0=0.5 wth=0.3, each branch iterated to own Om
 no sponge : A(seed .355) +7.05e-3+0.3523i k426 | B(seed .385) -2.13e-3+0.3848i k495 ; both wavemakers peak at body (r~1)
 sponge Rb40: A and B BOTH converge to -4.37e-3+0.3586i k717
 sponge Rb50: A -3.62e-3+0.3583i k725 | B -2.24e-2+0.3725i
 Reading: B does not survive the sponge (collapses onto A at Rb40, drops by 2e-2 at Rb50) -> outflow artefact.
 A is sponge-stable (Rb40 vs 50: dlam 7.5e-4, dOm 3e-4), Om ~0.358, wavemaker at body -> physical candidate.
 But A's growth shifts 1.1e-2 between no-sponge and sponge: the unsponged domain contaminates A too.

## Referee report on "Branch test" (/tmp/claude-0/branch.py)
**Branch B = an outflow artefact: STANDS.** It collapses onto A at R_b = 40 and drops by 2e-2 at R_b = 50. That is decisive.

**Q1. "A is the physical mode; converge the sponged problem in Np": PARTLY VALID. Convert growth rates to Re_c before judging.**
- The 1e-3 rule was for the SPONGE-PARAMETER SWEEP, not for sponge-on vs sponge-off. A shift of 1.1e-2 between no sponge and sponge is EXPECTED if the unsponged problem is outflow-contaminated. So it does not by itself fail A.
- But express everything in Re_c. From the Stage-1/wedge data, dσ/dRe ≈ 1.2-1.3e-3 per unit Re. Then:
  - the no-sponge vs sponge shift (1.1e-2) is **≈ 9 units of Re_c**: the unsponged discretisation is useless for Re_c, as you say;
  - the sponge-radius sensitivity (R_b 40 vs 50: 7.5e-4) is **≈ 0.6 units of Re_c**. That **FAILS** the |ΔRe_c| < 0.1 sweep criterion. A is sponge-stable in frequency (dOm 3e-4 ✓) but NOT yet in Re_c.
- The sponged A at Re = 46 has σ = −4.4e-3, i.e. Re_c ≈ 46 + 4.4/1.25 ≈ **49.5** (extrapolated), about 3 above the literature 46.7.
  - A plausible cause is the sponge's OWN bias: the direct mode has O(1) amplitude in the wake beyond R_b, so ⟨p, σMq⟩ is not negligible. The R_b-dependence (7.5e-4 per 10 units) says the sponge effect is several e-3, which is several Re units.
  - Compute the estimator E = σ0 W(r > R_b)/|⟨p, Mq⟩| for A, and extrapolate in R_b and σ0.
- κ ≈ 700 is unchanged by the sponge. I retract my earlier "κ <= 50" criterion: cylinder-wake global modes are strongly non-normal physically (κ ~ 1e2-1e3 is typical). Use the sweep and estimator criteria instead.
- Om_A ≈ 0.358 (St ≈ 0.114) sits ~3% below the literature onset value (Om ≈ 0.369) and matches the FD 0.357. That is consistent with FD's dissipative far field acting like a sponge. It is plausible, not proof.

**Q2. Is a sponge admissible in the certified problem? NO.**
- The theorem concerns the Navier-Stokes orbit on the unbounded exterior. A sponge modifies the equations, so an x̄ solving the sponged equations has a TRUE-equation residual of O(σ0 × |ω| in the buffer), about 1e-2-1e-3 relative, far above Y ≈ 1e-7.
- The sponge is a NUMERICAL device: for locating Re_c and the mode, the normal-form seed and the preconditioner.
- The certified x̄ must be solved with σ = 0 and the exact exterior coupling: the certified D_true of A1/A2, whose exterior solves use a causal parabolic far closure (report 36).
- Consistency requirement: the D_true-closed k=1 problem must reproduce the sponged-extrapolated Re_c. Until D_true exists, the sponged value is an estimate only.
- Also: Re_c ≈ 49.5 would put Re = 50 barely above onset (a tiny ε and Floquet multipliers near 1), which is bad for the NK conditioning. Getting Re_c right is a FEASIBILITY question, not cosmetic.

**Q3. What should run next.**
1. **Np = 49, branch A only, dealiased, th0 = 0.5 / wth = 0.3 (seconds each):**
   - a Re-scan (44, 46, 48, 50) for a sponge grid R_b ∈ {40, 50, 60} × σ0 ∈ {0.05, 0.1} (tanh ramp);
   - per point: Re_c, Om_c and the estimator E;
   - report Re_c(R_b, σ0) and its extrapolation to σ0 -> 0 and R_b -> Rn.
   - PASS: the extrapolated Re_c is stable to < 0.3, and the per-point spread is explained by E.
2. **If PASS:** Np = 65 and 97 (new K=0 steady states at those grids) at the SAME Φ and sponge settings. PASS: Re_c within 0.1 and Om within 1e-3 across Np.
3. **In parallel (not a run):** design the certified exterior closure (A1/A2 D_true with the causal parabolic far closure), which the final x̄ needs anyway. Then the decisive consistency check: the D_true-closed Re_c vs the sponged extrapolation, within 0.1-0.3.
4. The normal-form seed (NF_SEED, with the report-34 fixes) at Re = 50 is built on the SPONGED discretisation for Newton seeding only. The final Newton uses σ = 0 with D_true.

| question | verdict |
|---|---|
| B artefact | STANDS |
| A physical | plausible (Om, body wavemaker, sponge-stable in Om) |
| 1.1e-2 shift vs the 1e-3 rule | not the relevant rule, but it means ≈ 9 Re units of contamination |
| R_b sensitivity 7.5e-4 | ≈ 0.6 Re_c: FAILS the 0.1 criterion; needs the sweep and extrapolation |
| sponge admissible in the certificate | NO: a numerical device only; the certified x̄ needs σ = 0 and D_true |
| next | the sponge/Re sweep at Np = 49, then Np 65/97, then the D_true consistency |

## Sponge sweep, branch A (Sept 26, /tmp/claude-0/sweep.py): dealiased, th0=.5 wth=.3, Np=49, Re 44/46/48, all converged
 Rb40: s0 .05 Re_c 47.63 / s0 .10 48.24 -> s0->0 47.02 (Om .3555)
 Rb50: 46.72 / 47.75 -> 45.69 (Om .3527)
 Rb60: 45.52 / 47.01 -> 44.02 (Om .3512)
 slope dsigma/dRe = 1.7-2.1e-3 (measured). Unsponged A at Re46: +7.0e-3 -> Re_c ~ 42.
VERDICT: FAIL (pass was 0.3). No plateau: extrapolated Re_c falls monotonically ~1.4 per 10 of Rb, heading to the unsponged ~42.
 The region r in [40,100] contributes a monotone destabilisation; the sponge just truncates it. Either that outer k=1 dynamics
 is under-resolved at Np=49 (most likely: that is where the unresolved high-m content lives) or it is outflow-BC contamination.
 Not settled by sponges. Discriminator: same sweep at Np=65 - if the outer contribution shrinks with Np, it is resolution.

## Referee report on "Sponge sweep, branch A" (/tmp/claude-0/sweep.py)
**FAIL verdict: STANDS.** Re_c drifts 47.0 → 45.7 → 44.0 as R_b goes 40 → 50 → 60, and there is no plateau.

Two side notes:
- The σ0→0 extrapolation uses 2a−b, i.e. it assumes the sponge effect is linear in σ0 from two points only. That makes it soft, but the drift in R_b is far larger than any plausible curvature.
- The Re_c values come from a quadratic fit through three Re values (44, 46, 48), and at R_b=40 the root lies just outside that window. Both are acceptable at this level of resolution.

**The reading "under-resolution OR outflow BC, and sponges can't separate them" is correct, with one important addition: the grid FAILS the codebase's own resolution criterion.**
- `Spec.n_required` is the ITEM0 E3 check: enough points per wavelength for the k=1 wake wave out to r = min(Rn, 510). At Om = 0.3555 it gives:
  - 58 at π points per wavelength;
  - 73 at 4 points per wavelength;
  - about 110 at 6 points per wavelength.
- The sweep runs at **N = 40**, so the k=1 wave is under-resolved RADIALLY in exactly the r ∈ [40, 100] band that shows the drift (the log map puts its coarsest spacing at large r).
- The prime suspect is therefore **N, not Np**. Moving Np from 49 to 65 tests the wrong direction first, and it would also cost new steady states.

**Minimal discriminators, cheapest first. Neither needs a new steady solve.**

D1. Radial resolution, with the base flow Chebyshev-interpolated.
- Interpolate the N=40 steady states (Re 44/46/48) onto N ∈ {56, 72}: evaluate the Chebyshev series at the new nodes (the Rn=100 DCHEB map is unchanged). The steady wake is smooth, and N=40 resolves it; it is the k=1 wave that N=40 does not resolve.
- Re-run only the unsponged A eigenvalue at Re=46, plus Re_c at one sponge setting (R_b=60, σ0=0.05).
- Cost: the dense LU scales as Nx³, so ×2.7 at N=56 and ×5.8 at N=72 per eigen-solve, where the ×1 baseline is the time of one current sweep point. That is about 3 points × 2 N ≈ 26 baseline-point equivalents, i.e. minutes.
- Read-out:
  - if λ(Re=46, no sponge) moves by well over 1e-3 between N 40, 56 and 72, and the R_b drift shrinks, it is resolution;
  - if λ is N-converged to about 1e-4 and the drift persists, resolution is excluded.
- Optional control: re-converge ONE steady state at N=72 (a single Newton solve, not a sweep) to confirm that interpolating the base flow is harmless (Δλ < 1e-4).

D2. Outflow BC, run only if D1 shows N-convergence.
- Use a thin sponge at R_b=90 with width 3 (the wr parameter), so the interior r < 85 is untouched. It absorbs only what hits the ring row.
- If Re_c jumps from about 42 toward the R_b=60 value, the BC reflection is the cause. If it stays at about 42, the r ∈ [40, 90] destabilisation is a genuine property of the discrete operator, meaning either the physics or the ring row itself.
- Cost: 3 eigen-solves at the current size, i.e. seconds.

Varying Rn is NOT cheap: `Spec` asserts Rn = 100 because the DCHEB map and the phi_coeffs fit are tied to it. Changing Rn needs a new map, a Φ refit and new steady states. Do this last.

Np = 65 comes after D1 and D2. By the same trick, pad the steady state in Fourier (with parity) instead of re-solving it. Only the final quoted numbers need genuinely re-converged steady states.

**Consequence.** Every Re_c quoted so far at N=40 was obtained below the codebase's own E3 bound, so none of them is reportable, including the 46.99 pointwise value.

| item | verdict |
|---|---|
| sweep FAIL | STANDS |
| resolution vs BC ambiguity | correct, but N=40 < n_required = 58 to 73 makes radial resolution the prime suspect |
| Np=65 as the next run | not minimal; do D1 (N-refinement with the base flow interpolated) first |
| cheaper alternatives | D1 (minutes), D2 (thin sponge at R_b=90, seconds); varying Rn is expensive (map is Rn-locked) |

## D1 + D2 (Sept 26, /tmp/claude-0/d1.py, d2.py). Steady states prolonged (spec_core.prolong) from N=40.
 D1 radial refinement: unsponged lam(46) N40 +7.048e-3+.3523i | N56 +7.495e-3+.3530i | N72 +7.513e-3+.3529i
   Rb60 s.05 Re_c: 45.52 / 45.43 / 45.40.  => k=1 EIGENPROBLEM IS N-CONVERGED (dRe_c 0.03 at 56->72). Radial resolution is NOT the cause.
   (caveat: base flow not re-solved at higher N.)
 D2 thin sponge width 3 (label in output is stale; these are the thin sponges):
   Rb90 s0 .05: Re_c 42.27 | Rb80 s0 .10: 42.68 | Rb90 s0 .20: 45.66   (unsponged ~42)
   Weak thin sponges leave Re_c ~42; a strong one at the outflow strip moves it +3.4, non-linearly in s0.
 Reading: the outflow strip r in [90,100] controls Re_c non-smoothly -> outflow-closure sensitivity, not interior resolution.

## Referee report on "D1 + D2"
**D1 (radial resolution is not the cause): STANDS, with the caveat you list.**
- The k=1 eigenproblem is N-converged: Δλ is 2e-5 from N=56 to N=72.
- The steady states were prolonged from N=40, not re-solved at the finer grid. Close this with ONE steady Newton solve at N=56, Re=46, then recompute λ(46). The pass condition is |Δλ| < 1e-4.
- Note the move from N=40 to N=56: Δλ = 4.5e-4 and ΔRe_c = 0.1. So N=40 was marginal but not the story.

**D2 is INCONCLUSIVE in both directions. None of the thin sponges meets the report-37 absorption rule (∫σ dr ≥ 3.8).**
- The k=1 wavelength is λ_x = 2π·Uc/Om ≈ 2π·0.85/0.353 ≈ 15. A width-3 sponge is about λ_x/5 thick.
- One-way amplitude attenuation of a width-3 sponge is about exp(−σ0·w/Uc):

  | σ0 | ∫σ | one-way attenuation |
  |---|---|---|
  | 0.05 | 0.15 | ≈ 0.84 |
  | 0.1 | 0.3 | ≈ 0.70 |
  | 0.2 | 0.6 | ≈ 0.49 |

- The weak thin sponges therefore barely absorb. "Re_c stays near 42" is NOT evidence that the outflow row is benign.
- A ramp shorter than the wavelength is itself a reflector, and its reflection grows with σ0·w/λ_x. So the s0=0.2 jump (+3.4, non-linear in s0) is equally consistent with:
  - (a) the sponge now absorbing enough to remove a real ring-row reflection;
  - (b) the sponge creating its own reflection, which moves the resonance.
- A single thin-sponge data point cannot tell these apart.

**Q1. Is 42 the honest discrete answer? Yes, it is the correct answer to the discrete problem as posed. It is NOT yet an answer about Navier-Stokes on the exterior.**
- The earlier wide-sponge drift (Re_c 47 → 44 as R_b goes 40 → 60) shows the result depends on what happens in r ∈ [40, 100] and at the closure.
- Om = 0.353 is below the literature onset frequency window (≈ 0.36-0.39, the report-32 window). A low Om together with a low Re_c is the classic signature of feedback from a reflecting outlet, which adds a second resonant path.
- Until the closure is shown to be non-reflecting, 42 is closure-dependent, and the gap to 46.7 is unexplained rather than refuted.

**Q2. Culprit or artefact? Undecidable from D2 (see above).**
- Do not run more sponges. Measure the reflection directly (next section).

**Q3. Is Np-refinement still needed?**
- Yes, but it is not the discriminator. Run one Fourier-padded (parity-preserving) λ(46) at Np=65 as a cheap sanity check, seconds to minutes. If |Δλ| < 1e-3, drop Np from the critical path until the final certified numbers.

**Q4. Decisive, cheapest next test, in order.**

T1. Adjoint sensitivity of λ to the ring row. One extra solve, seconds.
- Compute the left eigenvector p of A − λM, and form S = p* (∂A/∂ring) q / (p* M q), restricted to the ring-row block.
- Then |S| × ‖δring‖ estimates how much λ moves under a closure error, where δring is the known error of the uniform-Oseen row: it assumes U = 1 while the local deficit at Rn is 0.21 (report 36/37).
- Convert to Re via the measured dσ/dRe ≈ 1.9e-3:
  - |Δλ| ≳ 5e-3 (≈ 2.5 in Re_c) means the closure is the culprit;
  - |Δλ| ≲ 5e-4 means it is not.
- This is linear and cheap, and answers "can the outflow row move Re_c by 4.7?" directly.

T2. Wave decomposition at r = Rn. Post-processing of the existing eigenvector, seconds.
- Project q at r ∈ [85, 100] onto the Oseen branches: the outgoing s₋ branch and the incoming/upstream-decaying s₊ branch, with Re s₊ = νΩ² (e-folding length 185, report 36).
- Report the ratio R = |incoming| / |outgoing| at r = Rn. The fraction of the growth rate this can produce is about |R| per round trip.
- Pass condition: R < 1e-2.
- This is the "energy flux at r=100" test in its correct form; a plain energy flux cannot tell reflection apart from outgoing radiation.

T3. Only if T1 or T2 flags the closure: swap the ring row.
- Replace the uniform-Oseen ring row with the deficit-corrected one: the local U(Rn, θ) average in the Oseen symbol, which is a single parameter change if ring_m accepts Uc, or the causal row of report 36 if it is coded.
- Recompute Re_c at N=56 with no sponge. A shift of several Re units confirms the closure is the cause.
- This needs no new steady states: the base flow is unchanged and only the k=1 boundary row changes.

If T1 and T2 BOTH pass (the closure is benign), 42 at Om 0.353 becomes a real discrepancy with the literature. The suspects then return to:
- the base flow (the unconverged prolonged state, and the far-field treatment of the K=0 steady problem at Rn=100);
- the phase-conjugation Φ in the k=1 operator (compare the Φ-conjugated λ against the unconjugated operator at N=56, where both are resolved).

| item | verdict |
|---|---|
| D1 | STANDS (re-solve one base flow at N=56 to close the caveat) |
| D2 | INCONCLUSIVE: the sponges are too weak (∫σ ≤ 0.6 vs the required 3.8) or too thin (w ≈ λ_x/5, itself reflecting) |
| Re_c ≈ 42 | honest for the discrete problem; closure-dependent, not yet an NS statement; Om 0.353 is below the window, consistent with a reflecting outlet |
| Np | a cheap Fourier-pad check only |
| next | T1 adjoint ring sensitivity + T2 reflection coefficient (seconds), then T3 row swap if flagged |

## MECHANISM (Sept 26): the k>=1 psi ring row omits the exterior wake vorticity
 Math. Ring psi row (all k): Dxi psi + Lam psi = 0 (+ Oseen source for k=0 only). Lam = |D_theta| (checked: Lam cos m th = m cos m th).
 This is exact iff omega = 0 for r > Rn. For k>=1 the wake wave leaves the ring with circulation density gamma_R and, by
 advection-diffusion, int omega dy is conserved: gamma(x) = gamma_R e^{-ik Om (x-Rn)}. Splitting psi_ext = psi_h + G*omega_ext:
   Dxi psi + Lam psi = C[omega],  C_m = (1/2pi) int_ext (Rn/r')^|m| e^{-im th'} omega dA'   (m != 0),
   kernel K = sum_{m!=0} rho^|m| e^{im a} = 2(rho cos a - rho^2)/(1 - 2 rho cos a + rho^2).
 Size: C ~ gamma_R/(2 pi i Om) at the ring; at the body the m=1 induced field ~ gamma_R/(2 pi Om Rn) = O(1/(Om Rn)) ~ 3% of
 the near-wake induction -> O(1e-2) in sigma. ALGEBRAIC in 1/Rn, not exponential: the far field is an elliptic (Biot-Savart)
 feedback path, which the vorticity-only arguments (1D advection-diffusion reflection ~ e^{-U L/nu}) miss.
 This also explains the sponge drift: a sponge ends the wake vorticity at ~Rb, and the ENDPOINT induces psi ~ gamma(Rb)/(Om Rb)
 at the body -> monotone in Rb, never plateaus.
 k=0 asymmetry: the steady ring row carries the Oseen wake via the drag source (Rn*ss*D); k>=1 carries nothing.
 Test (spec_pc wake_closure=True, /tmp/claude-0/wake.py; U=1 advection, strip-regularised kernel):
   wedge .5 deal: no closure Re_c 41.11 (Om .352) -> closure 33.33 (Om .350); pointw closure 36.20; wedge .35 closure 32.45
   closure + sponge60: 43.43 (vs 45.52 sponge alone)  -- the closure shifts sigma by +6.5e-3 unsponged.
 Verdict: the omitted term is first order (6.5e-3 in sigma, ~3.5-8 in Re_c) - the right SIZE for the discrepancy - but it moves
 Re_c AWAY from 46.7. So either (i) sign/frame error in the closure, or (ii) a second omission of the same class and opposite sign
 (candidates: k=1 omega ring row assumes U=1 against the 0.79 wake deficit; base-flow far wake). Not closed.

## Referee report on MECHANISM + spec_pc wake_closure (_wake_C)
**Answer: there is no sign or frame error. There IS a second omitted term of exactly the same class: the m=0 mode.**
The kernel was deliberately built as "Poisson − 1", which drops the circulation mode. That m=0 term is the LARGEST piece of the exterior induction, not a correction to it.

**(1) C_m formula and kernel: CORRECT for m ≠ 0.**
- With Δψ = −ω (the G row is L2ψ + E2ω = 0 with E2 = r², so Δψ = −ω ✓), the Green's function is ψ = −(1/2π)∫ ln|x−x'| ω dA'.
- For r < r': ln|x−x'| = ln r' − Σ_{m≠0} (1/(2|m|)) (r/r')^{|m|} e^{im(θ−θ')}. So ψ_ω,m(r) = (1/2π)(1/(2|m|))∫(r/r')^{|m|} e^{−imθ'} ω dA'.
- Applying (r∂_r + |m|) doubles it: C_m = (1/2π)∫(Rn/r')^{|m|} e^{−imθ'} ω dA' ✓.
- The kernel sum Σ_{m≠0} ρ^{|m|} e^{imα} = 2(ρcosα − ρ²)/(1 − 2ρcosα + ρ²) ✓.

**(2) Sign conventions: ALL CONSISTENT.**
- Time dependence: the residual reads F = … − Om∂_τω, i.e. ∂_t = Om∂_τ, so harmonics go as e^{+ikΩt}, and the block −ikOm·I agrees. Advection ∂_tω + ∂_xω = 0 then gives ω_k(x) = ω_k(x0) e^{−ikΩ(x−x0)}, and the code's exp(−s t) with s = ikOm ✓.
- Λ = +|m| annihilates the exterior harmonic r^{−|m|} (r∂_r r^{−|m|} = −|m| r^{−|m|}) ✓.
- The row is assembled as B[wN,:m] = Dx, plus Lk on ψ, then −Ckp on ω. That is Dξψ + Λψ − Cω = 0 ✓.
- Frame: ω_phys = e^{−ikΦ}Ŵ, i.e. ph·Ŵ. Then conj(ph)·∂_ξ(ph·ψ̂) = ∂_ξψ̂ − ikΦ_ξψ̂ matches the conjugated Dx, and Ckp = conj(ph)·C·ph follows the same pattern as Lk ✓.

**(3) Exterior continuation: CORRECT as a U=1 model.**
- The vorticity flux through the arc element is ω(u·n)ds = ω·cosθ·Rn·dθ. With U = 1 this becomes a strip of width Rn·c·w_j at density ω, and the area element dt·(R·c·w_j) is ✓.
- Using only the outflow half (c > 0) ✓.
- The taper beyond t = 0.7T is Abel summation of an undamped oscillation. That is fine for m ≠ 0 (ρ^m decay) and also acceptable for m = 0.
- dt = 0.1 against a wavelength of 18 ✓.

**(4) Strip regularisation: acceptable.** e2 = (c·w_j/2)² in units of Rn is the strip half-width. It only smooths the near-ring self term, which is bounded because ψ is continuous with bounded ω, so the error is O(w_j) and local.

**The second omission: the m = 0 (circulation) mode.**
- Λ has eigenvalue 0 on constants, so the m=0 ring row is Dξψ_0 = 0.
- With u = ∂_yψ, v = −∂_xψ: u_θ = −∂_rψ, and the ring circulation is Γ(Rn) = −2π·Dξψ_0. So the row enforces ZERO ring circulation for every k ≥ 1.
- The truth is different. The total fluid vorticity is conserved (the fixed wall's net vorticity flux, integrated, is ∮∂_sp = 0), so its k ≥ 1 harmonic vanishes: ∫_int ω_k + ∫_ext ω_k = 0.
- Hence Γ_k(Rn) = ∫_int ω_k = −∫_ext ω_k ≠ 0, and the correct row is Dξψ_0 = (1/2π)∫_ext ω_k dA'. That is C_0 with coefficient ρ^0 = +1, the same sign as the m ≠ 0 terms. The Green's-function expansion gives the same result: the ln r' term is killed by Dξ, and the exterior m=0 coefficient is fixed by requiring no ln r at infinity.
- The parity class admits it: k = 1 carries sg = +1 (vorticity even in y, as for the Kármán global mode), so constants are in that basis and C_0 ≠ 0.
- **Size:** C_0 = (1/2π)∫γ e^{−ikΩt}dt ≈ γ_R/(2π·ikΩ). This is exactly the "C ~ γ_R/(2πiΩ)" in the size estimate of the MECHANISM section, which the implemented kernel does not contain.
  - The m ≥ 1 terms are weighted by ρ^m ~ (Rn/x)^m along the wake, so they come mainly from the first wavelength.
  - The m = 0 term has no geometric weight at all.
  - It is therefore the LEADING exterior term. It also feeds the body directly, as an interior circulation, i.e. lift, of order γ/Ω.
- The m ≠ 0 closure alone can easily have the opposite sign from the full closure. Moving Re_c the wrong way with this half of the closure does NOT falsify the mechanism.

**Fix: one line.**
```
K = (1 - rho**2)/(1 - 2*rho*np.cos(al) + rho**2 + e2)     # full Poisson kernel = sum over ALL m of rho^|m| e^{im al}
```
This replaces the "−1" kernel. Update the comment ("Poisson kernel - 1" becomes "full Poisson kernel; m=0 = circulation, Kelvin/total-vorticity conservation"). Nothing else changes. The cost is identical to wake.py.

**Secondary (only after the m=0 test): the U=1 assumption.**
- The wake vorticity at Rn = 100 travels at the phase speed U_c ≈ 0.85-0.9 (n_required uses 0.85), not at 1. This changes the phase of e^{−ikΩx/U_c}, and the density becomes flux/U_c.
- Test: s = ikΩ/U_c, strip width scaled by 1/U_c, U_c ∈ {0.85, 1}.
- The ω ring row (Oseen symbol at U = 1 against the local 0.79) is the same kind of error. It enters only through reflection, which T2 bounds, so it is second-order next to the m=0 term.

**Tests to run** (same settings as wake.py: wedge 0.5, dealiased, N = 56 if available):
- (a) full kernel, unsponged: Re_c, Om;
- (b) full kernel + sponge at 60;
- (c) (a) with U_c = 0.85.

Pass: (a) moves Re_c toward 46.7, AND (b) agrees with (a) to within about 0.5. The second condition means the closure has absorbed the sponge drift, which is the real proof of the mechanism.
If (a) still moves away, report C_0 alone (the m=0 column only) as a separate run to get its sign.

| item | verdict |
|---|---|
| (1) C_m, kernel | correct for m ≠ 0 |
| (2) signs/frame | all consistent; no sign error |
| (3) continuation | correct under U=1; phase speed U_c is secondary |
| (4) strip regularisation | acceptable, O(w) local |
| why Re_c moves the wrong way | the m=0 circulation term is omitted ("Poisson − 1"); it is the leading exterior term |
| fix | the full Poisson kernel (1−ρ²)/(1−2ρcosα+ρ²+e2) |

## Full-kernel closure (m=0 circulation included), /tmp/claude-0/wake2.py, wedge .5 dealiased Np=49
 (a) no sponge: Re_c 43.82 Om .3543   (was 41.11 without closure)  -> moves TOWARD 46.7 by +2.7
 (b) + sponge60: 45.97 Om .3551       (sponge alone 45.52)
 (c) Uc=.85: 43.31
 Sponge gap (unsponged vs sponge60): 4.4 -> 2.15. The exterior-circulation term accounts for ~half the outer-domain sensitivity.
 (b)-(a) = 2.15 > 0.5: FAIL on full absorption. Residual ~2 in Re_c remains, still outer-region sensitive.

## Referee report on "Full-kernel closure"
**Q1. "The circulation mechanism is confirmed, but it is only half the story": the first half STANDS; the second half rests on a bad criterion, and I retract that criterion.**
- Confirmed: the m=0 term alone accounts for the difference between 33.3 (the m≠0 closure) and 43.8 (the full closure), i.e. about **10.5 in Re_c**. It is the dominant exterior effect, as predicted.
- The "(b)−(a) < 0.5" criterion was mine, and it is **ill-posed**. A sponge −σω is a vorticity SINK inside r < Rn. It destroys the total-vorticity conservation that the m=0 row expresses: absorbed vorticity leaves no exterior circulation, but the ring still enforces Γ = ∫_int ω.
  - With a sponge, almost no vorticity reaches the ring, so the closure is nearly inert. (b) ≈ sponge-alone (45.97 vs 45.52) is therefore expected.
  - The sponged runs carry their own m=0 error. They are NOT a reference.
- The correct targets are:
  - (i) the unsponged closed problem, made exact at the ring;
  - (ii) independence from the parts of the exterior model that are modelled, not exact.
- "About half the discrepancy" is therefore not established. What IS established: 43.8 still differs from 46.7 by 2.9, and the closure contains modelled pieces whose sizes are estimated below.

**Q2. The remaining term, derived.**

A key exact fact: the m=0 coefficient does not depend on the exterior dynamics.
- For a harmonic e^{ikΩt}, total vorticity conservation gives ikΩ·∫_ext ω_k dA = F_k, where F_k is the linearised vorticity flux out through the ring. (Abel summation at infinity: at Re_c the mode is neutral, and nothing returns.)
- Hence, exactly:
      Dξψ_0 = (1/2π)·F_k/(ikΩ),   F_k = ∮_ring [ (U_b·n) ω' + (u'·n) Ω_b − ν ∂_n ω' ] ds.
- The advection speed, dispersion, viscous spreading and growth downstream all drop out: ∫(flux/U)e^{−ikΩx/U}dx = flux/(ikΩ) for any U.
- The implemented closure keeps only F ≈ ∮ ω'·cosθ ds. That is U_b = 1 on the ring, plus no Ω_b u'_n term, plus no diffusive flux.

Candidates, with sizes (the m=0 lever is about 10.5 Re_c per 100% of C_0):

| candidate | size | reason |
|---|---|---|
| **A. Ω_b·(u'·n) flux, the base wake carried out by the perturbation normal velocity** | **O(1)-fraction of C_0, i.e. several Re units** | For the flapping part of the far-wake mode (ω' ≈ −η∂_yΩ_b, even in y), the ω'-flux integrates to ZERO across the wake (∫∂_y²U_b dy = 0), while ∫Ω_b u'_n dy = ∫η(∂_yU_b)² dy ≠ 0. For flapping it is the LEADING m=0 flux, and the implemented closure omits it entirely. Parity allows it: Ω_b odd × u'_n odd = even. |
| **B. U_b·n ≠ 1 on the ring** | up to the 0.21 centreline deficit weighted over the wake, about 10-20% of C_0, so about **1-2 Re, sign −** (it reduces C_0) | The deficit factor multiplies the ω'-flux. |
| C. diffusive flux ν∂_nω' | ~ ν·k_x ~ (1/46)(0.35/0.85) ≈ 1% of C_0, so **~0.1** | |
| D. U_c in the m≠0 continuation | measured: **0.5** (test (c)) | This is the only modelled part left. The m≠0 terms are ρ^m-weighted, so only the first wavelength or so matters. |
| E. downstream growth/decay of the mode | **0 at Re_c** | σ = 0 there. Viscous decay does not change ∫ω dy, and spreading (δ ≈ 3 ≪ x) barely changes the ρ^m moments. |
| F. U=1 ω ring-row reflection | **~0** | Vorticity reaches upstream only by diffusion over ν/U ≈ 0.02. Any effect enters through C, which is now covered by A-C. The earlier "elliptic feedback" is exactly what the closure handles. |

**Single cheapest test: replace the m=0 part of _wake_C by the EXACT ring flux.** Everything it needs lives on the ring nodes, so it is a sparse row with no new steady state.
- Keep the m≠0 kernel as now: 2(ρcosα − ρ²)/(…), i.e. revert to "Poisson − 1".
- Add to the m=0 component of the ψ ring row: (1/2π)(1/(ikΩ))·Σ_j w_j·Rn·[ U_b,n(j)·ω'_j + Ω_b(j)·u'_n(j) − ν(∂_nω')_j ].
  - u'_n = (1/r)∂_θψ' in the conjugated frame (the same Lk/ph pattern; ∂_θ picks up −ikΦ_θ).
  - U_b,n and Ω_b come from the steady state at the ring.
  - ∂_nω' uses the Dx row at wN divided by Rn.
  - Project onto m=0 with the ring-average operator (Pn.T · (1/Np)·ones · Pn, weighted by w).
- Check first that with U_b,n → cosθ, Ω_b → 0 and ν → 0, it reproduces the current m=0 column (Re_c 43.82). That confirms the implementation.
- Then switch the terms on one at a time: B (U_b), then A (Ω_b u'_n), then C. Report Re_c after each. Three eigen-solves at the current size: seconds.

Reading the result:
- If A+B+C move Re_c to 46.7 ± 0.5 (with D's 0.5 as the model spread), the discrepancy is closed by exact ring physics.
- If they don't, the residual must come from the base flow (the K=0 far-field closure, the same class of error at k=0) or from Φ-conjugation. Only then is Rn ≠ 100 worth its cost.

| item | verdict |
|---|---|
| m=0 circulation mechanism | CONFIRMED (≈ 10.5 Re_c) |
| "half the discrepancy" | not established: the sponge comparison is invalid (sponges violate vorticity conservation); the retraction is mine |
| exact m=0 row | Dξψ_0 = F_k/(2π ikΩ), independent of the exterior dynamics |
| main remaining candidate | A: the omitted Ω_b u'_n flux (leading for flapping), then B: the U_b deficit factor (~1-2, sign −) |
| negligible | C (~0.1), E (0 at Re_c), F (~0); D measured 0.5 |
| next | the exact-flux m=0 row, terms switched on in turn: seconds |

## Exact ring-flux m=0 row (spec_pc wake_flux; /tmp/claude-0/flux.py), wedge .5 dealiased, UNREFEREED
 ring base data: U_n(th=0) = 0.849 (deficit 0.15), max|U_n - cos| 0.157, max|Om_b| 4.1e-2
 flux(cos, no Om_b)  Re_c 41.92  -- should reproduce kernel-m=0 run (a) 43.82: MISMATCH 1.9 (unexplained: taper / inflow half /
                                    theta-mean stripping of the regularised kernel)
 + B (base U_n)      Re_c 40.10
 + B + A (Om_b u'_n) Re_c 40.36
 Reading: the m=0 (Kelvin circulation) exterior term is a real, dominant lever (~10 Re_c) with algebraic 1/(Om Rn) reach - this is
 why no sponge sweep ever plateaued. But the exact flux row puts Re_c ~40, further from 46.7, and the 1.9 repro mismatch means the
 closure itself is not yet trustworthy at the 1-unit level. Item 0 NOT closed.

## (1) The 43.82 vs 41.92 repro mismatch: DERIVED. (/tmp/claude-0/m0.py)
 The strip regularisation e2 = (c w/2)^2 changes the theta-mean of the Poisson kernel from 1 to t/sqrt(t^2+h^2), h = R c w/2 (half strip width).
 So the kernel's m=0 column is  int_0^inf t/sqrt(t^2+h^2) e^{-st} dt = 1/s - h + O(h^2 s): a spurious REAL part -h per node.
 Numerically confirmed on the wake nodes (th = 0..0.08): old m=0 = (-0.045-0.353i) vs predicted 1/s - h (-0.052-0.362i), etc.
 => the exact-flux row is correct; 43.82 was a regularisation artefact. Correct closure (flux + base U_n + Om_b u'_n): Re_c 40.4 (wedge .5).
## (2) Phi-dependence persists with the exact closure: wedge .35 -> 42.32, .5 -> 40.36, .7 -> 38.55 ; Phi=0 at N=40 erratic.
## (3) Exact localisation of the Phi-dependence (/tmp/claude-0/comm.py): transform the Phi1 eigenvector by T = diag(e^{i(Phi2-Phi1)})
 (exact change of variables) and evaluate the Phi2 operator residual r. Peak residuals sit exactly on Phi2's WEDGE EDGE
 (psi rows, th 0.6-0.75, r 58-97) and on the window tail/sides (om rows, th 1.2-1.8, r 84-89); interior median 6e-5.
## (4) MECHANISM (angular phase budget). The conjugated unknown is e^{ik Phi} * phys. Phi must carry the wake phase ~ Om x/U
 (~45 rad at r=100) and must be ~0 where the field is algebraic/non-oscillatory (upstream). On the ring r it must therefore shed
 ~Om r/U radians in angle. Any window does this with |d_phi Phi| >= Om r/(U pi) ~ 14 (linear ramp over pi), and the wedges used have
 |d_th Phi| ~ Om r/(2U wth) ~ 75-130 at the edges, vs the grid's resolvable angular wavenumber (M = 24 for Np = 49, ~29 at th~0.5).
 => the conjugation itself injects unresolved angular content at large r, located at the window edges. That is the Phi-dependence.
 The physical frame (Phi=0) has no angular problem (the wave's angular spectrum decays like e^{-m}; the wake sheet is handled by
 the sine map) but is RADIALLY unresolved at N=40: Chebyshev spacing gives dr ~ 18 at r=100 vs wavelength 2pi U/Om ~ 17.7.
 Radial requirement for the physical frame at 4 ppw: N >~ 61 (r=60 is the binding radius); n_required says 58 (pi ppw) / 73 (4 ppw).
 PREDICTION: Phi = 0 (no conjugation) + exact closure converges in N at N ~ 64-72, with no Phi to depend on.
## (5) Physical frame, exact closure, N=56 (/tmp/claude-0/phys.py 56; 449 s): growth Re44 +6.82e-3 (Om .3625), Re46 +9.87e-3 (Om .3627),
 Re48 -2.05e-2 (Om .3449 = TRACKING HOP, discard). Linear from 44/46: Re_c ~ 39.5. Om now in the literature window (0.36-0.37).
 The N=88 attempt was OOM-killed. N=72 is the convergence test; hand-off: python3 /tmp/claude-0/phys.py 72 (~15-20 min, ~6 GB).

## ITEM 0 CLOSED BY REMOVAL (Sept 26): target moved to Re = 65 (prize allows any Re; one Re suffices)
Item 0 = "trustworthy discrete Hopf point Re_c". Its only consumers were:
 (a) the normal-form seed for x-bar (nf_seed_spec.py)          -> REPLACED: seed from orbit continuation / ported harmonic-balance orbit.
 (b) H3 transversality / Hopf enclosures (B4, b4cert*)         -> NOT USED by Route B (direct NK at fixed Re; Galdi/Hopf theorem unused, ledger Sept 25).
 (c) Re_c diagnostics (A2/A3)                                   -> moot.
Route B's existence proof is Newton-Kantorovich at one fixed Re about a numerical orbit; no statement about Re_c enters any bound.
What Re=65 still needs from linear stability: nothing rigorous. Sanity only: every discrete variant ever computed puts Re_c in
[32.5, 54.7] (conj/pointwise/dealiased/wedges/closures/N=40..72); literature 46.6-47. Re=65 exceeds the max of all of them by >= 10,
so no discretisation disagrees that 65 is past onset (margin >= 10 vs the item-0 spread). Physically sigma(65) ~ 0.036 (radius units).
Consequences recorded: amplitude-mode inverse ~1/(2 sigma) ~ 14 (was ~70), Y budget ~x25 looser, harmonic ratio ~0.27, A ~2.30,
R0 threshold ~151 (<200), nu = 2/65 = 0.030769 replaces 0.04 in all nu-formula constants.
Kept as tools (not items): exact ring-flux closure (spec_pc wake_closure/wake_flux), Phi-budget lemma (no conjugation at large r),
N ~ 60-75 physical-frame radial requirement. These inform the spectral x-bar build, not a pass criterion.

## Referee report on "ITEM 0 CLOSED BY REMOVAL"
**Verdict: CLOSED, as a proof item, with one hidden dependency to patch (the phase row) and a re-derivation debt that the note understates.**

**(1) Does anything secretly need Hopf information at the target Re? One thing does.**
- **Phase condition: PATCH.** PHASE_BORDER.md:8 defines p(U) = Im⟨φ, ω_1⟩ = 0 with **φ = the Hopf mode, fixed**. That is Hopf data.
  - What is needed is transversality only: ⟨φ, ∂_t x̄⟩ ≠ 0 in the bordered block. Any fixed φ with that property works.
  - Replace φ by the orbit's own first harmonic, φ := ω̄_1 (so p = Im⟨ω̄_1, ω_1⟩, the standard Fourier phase), or by ∂_t x̄.
  - The recorded phase-row number (0.421) and the bordered σ_min values were computed with the Hopf φ. They must be redone.
  - The Fix(S) reduction (PHASE_BORDER.md:33) is unaffected: ω̄_1 lies in the S-equivariant class, since S acts as (−1)^k R_σ and ω̄_1 is S-compatible by construction.
- **Amplitude/phase border: fine.** The bordered unknown is Om, plus the phase row above. The amplitude is not a parameter in Route B at fixed Re (that was the ε-architecture, which is retired).
- **B3 (non-resonance transfer): no Hopf content.**
  - Its inputs are k0 ≳ C_U/Ω and the certified blocks. C_U grows with Re, and Ω changes at 65 (Strouhal onset 0.12 → about 0.13-0.14 at Re 65, so Om ≈ 0.40-0.44 in radius units). So k0 and C_B must be recomputed.
  - B3 has no "slow-mode" argument. The slow-mode issue lives in ‖DF^{-1}‖, not in B3.
- **Seed basin: fine.** NK is self-validating: if the seed is poor, the ball fails to close, and nothing false gets certified. Continuation from the Re=50 orbits (orbit_Re50_*.npy) or time-stepping supplies the seed.
- **Non-triviality:** the certified ball must exclude the steady state, i.e. r* < ‖x̄ − x_steady‖. That margin is about the orbit amplitude, which is LARGER at 65. This is easier than at 50.
- **Floquet multiplier 1 simple, no other multipliers on the unit circle:** holds for the 2D S-symmetric orbit well past 65 (2D secondary instabilities are far higher). In any case it is certified by the inverse bound itself, not assumed from Hopf theory.

**(2) Sanity margin: SUFFICIENT, and not load-bearing.**
- 65 exceeds every discrete Re_c (≤ 54.7) by ≥ 10, and the literature value (46.7) by 18.
- Even a wrong Re_c could not invalidate the proof: NK at fixed Re proves whatever orbit it encloses. Re_c enters no inequality. It only affects whether a seed exists, and the seed's existence is demonstrated directly.

**(3) Scaling estimates.**

| estimate | verdict |
|---|---|
| σ(65) ≈ 0.036 | **plausible, probably slightly high.** It is a linear extrapolation of dσ/dRe ≈ 2e-3 over 18 Re units. The slope decreases away from onset, so expect 0.03-0.036. Use 0.03 conservatively. |
| amplitude-mode inverse ≈ 1/(2σ) ≈ 14 | **OK for that mode** (17 with σ = 0.03). But it is only one direction. ‖DF^{-1}‖ is the max over the amplitude mode, the phase-bordered Om direction, and the stable Floquet modes. PHASE_BORDER's raw spectrum shows a second small singular value (1.84e-7) that is not the amplitude mode. Its scaled counterpart must be checked, not assumed to improve. |
| Y budget ×25 | **UPPER BOUND, not an estimate.** It assumes the amplitude mode dominates ‖A‖ ((70/14)² = 25). Also, Z2 scales roughly with Re (the nonlinear term relative to ν), ×1.3, and the NK condition 2·Y·Z2·‖A‖² < (1−Z1)² eats that. Realistic: ×(10-19), pending the scaled singular values. |
| harmonic ratio ≈ 0.27 | **plausible.** From the weakly nonlinear scaling √((65−47)/(50−47)) ≈ 2.45 times the Re-50 ratio. Measure it on the continued orbit. **Consequence missing from the note:** the harmonic truncation tail ~ 0.27^{K+1}. Reaching ~1e-7 needs K ≈ 12 (vs about 6-7 at 50): twice the harmonics, and larger block and Z costs. That partly cancels the Y gain. |
| ν = 2/65 "replaces 0.04 in all ν-formula constants" | **UNDERSTATED.** About 139 hard-coded ν=0.04 / Re=50 occurrences in *.py. Every certified constant that depends on ν, Om or Re must be RE-CERTIFIED, not rescaled: the Group A far-wake set (Γ, the capped tail with λ0, R, γ and gap; b0_A, b_max, Z2, the Biot-Savart loop), the D_true/causal-march constants, B3's C_U and k0, the ASM_* and MID_* arb scripts, and the odd-k decay length 1/(νk²Om²) (≈ 170/k² at 50; recompute at 65 with the new Om). This is no new mathematics, but it is a full ledger re-run. Record it as such. |

**Consumers check:** (a) the NF seed, (b) the B4 Hopf enclosures and b4cert*, and (c) the A2/A3 Re_c diagnostics are correctly retired.

**Ledger changes**
- Item 0: CLOSED (removed from the critical path).
- NEW, small: phase row φ := ω̄_1 (or ∂_t x̄). Redo the transversality number and the bordered scaled σ_min.
- NEW, bookkeeping: re-certify all ν/Om/Re-dependent constants at Re = 65 (script sweep plus arb re-runs).
- NEW, cost: harmonic truncation K ≈ 12 at ratio 0.27. Re-budget the Y and Z tails and the block sizes.
- Scaled ‖DF^{-1}‖ at 65: measure it on the continued orbit before claiming the ×25.
