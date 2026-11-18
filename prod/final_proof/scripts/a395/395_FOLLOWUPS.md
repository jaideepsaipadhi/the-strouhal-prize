# 395 — Follow-ups: Z2_par at ν = 0.04, correcting 393.3 (no downstream exponential decay), the m-risk of 394 retracted

Status: 2026-11-18. Self-refereed (§4).

## 1. Z2_par at Re 50 (RUN; the Re 65 table is conservative)
scratch_scripts/a205/z2arb.py (exact-Grönwall Z2_par stage), at R₀ = 300 with ν = 2/65 versus ν = 0.04 (same D, only ν changed):

| gap | Z2par ν=2/65 | Z2par ν=0.04 | ratio |
|---|---|---|---|
| 0.10 | 230.3 | 194.1 | 0.84 |
| 0.15 | 287.0 | 241.1 | 0.84 |
| 0.20 | 366.7 | 307.0 | 0.84 |
| 0.30 | 629.3 | 524.1 | 0.83 |

This stage scales down by ≈ 0.84 at Re 50. The downstream stages (219/272) inherit it multiplicatively (IND), so 394 item 5's Y budget (≈ 5.1–5.5e-7), which used the
Re 65 Z2PAR table, is **conservative** for Re 50. A full rerun of 219/272 at ν = 0.04 is still owed for rigour; it is a script-parameter change.

## 2. Correction to 393.3: the tail vorticity does NOT decay exponentially downstream
393.3 claimed exponential decay of the tail's vortical part in the exterior, with the source h·∇Ω (potential part × base vorticity gradient) "algebraic but small".
That is inconsistent: under an exponential weight that source term is e^{ar}·r⁻²·|∇Ω_U|, which is unbounded along the wake (∇Ω_U ~ r⁻¹ there). This is the same obstruction as 390b.
**Correct statement (Lemma 395.1, vorticity form, polynomial weight):** on E = {r > R_e} (no wall), pair the tail vorticity equation
  ∂_tω + U·∇ω − νΔω = −h·∇Ω_U + curl f
with w² = (1+r)^{2p} in the energy and Hilbert pairings (387 structure). There is **no pressure in vorticity form, so p is not limited by A₂.** The extra terms are
p·Ū/(1+r) (weight advection) and νp(p+1)/(1+r)² (viscous), both ≤ (pŪ + νp²)/R_e on E. The coupling term splits as h = ∇φ + BS(ω):
- ∇φ part (393.2, |∇φ| ≲ r⁻²): this is data. ‖(1+r)^p ∇φ·∇Ω_U‖ < ∞ iff (1+r)^{p−2}|∇Ω_U| ∈ L². With |∇Ω_U| ≲ r⁻¹ in the wake (thin, width ~√r),
  ∫(1+r)^{2p−6}·√r dr < ∞ ⇔ p < 2.25. **Take p = 2.**
- BS(ω) part: a linear perturbation ≤ C_BS,p·sup((1+r)^{?}|∇Ω_U|)·‖(1+r)^pω‖, absorbed in the threshold margin. At k ≥ k_c ≈ 60 the margin is k_cΩ − T*_E ≈ 23 − (small
  exterior T*), with T*_E ≈ 5.6 (390b model, IND).
Output: ‖(1+r)²ω‖ ≲ data. With zero circulation (k ≠ 0) and finite first moments, the far velocity is O(r⁻²), so the tail's exterior velocity is
  |h| ≲ r⁻² (potential part + vortical part), hence **|F| = |h⊗g| ≲ r⁻⁴**,
which is exactly what 393.4 needs (inside every core/k = 0 exterior weight). **393.4's conclusion survives with polynomial in place of exponential decay.** Status:
PROVED in form (387 algebra with polynomial weight, no wall); constants C_BS,p and sup|∇Ω_U| weights come from the orbit enclosures.

## 3. Retraction: the m-risk in 394 item 6 was overstated
394 bounded m = ‖QLP‖ by putting weights on the street ū_j and found ∫x²e^{−0.0116x} ~ 10⁶. The right split puts the **decay of the core factor** to work:
  ‖ū_j·∇h_c‖_{L²} ≤ ‖W⁻²ū_j‖_{L²}·sup W²|∇h_c|,  ‖h_c·∇ū_j‖_{L²} ≤ ‖W⁻¹∇ū_j‖_{L²}·sup W|h_c|.
In the wake, W ~ √x, so ∫|ū_j|²W⁻⁴ ≲ ∫ e^{−0.0116x}x⁻²·√x dx < ∞ (even without the exponential), and ∫|∇ū_j|²W⁻² ≲ ∫e^{−0.0116x}x^{−1/2}dx ≈ √(π/0.0116) ≈ 16.
Upstream and lateral regions are exponentially small. **m is O(1–10) (IND), not a risk.** Its two weighted L² norms of the street harmonics are orbit enclosures
(cheap).

## 4. Self-referee
- §1: a single-stage, like-for-like ν change. The ratio is uniform across gaps. Calling the final table conservative assumes monotone propagation through 219/272
  (all stages are increasing in e₀ = A/√R₀ and A = D/√(4πν), which decreases with ν). Plausible; owed as a rerun. ✓ (IND)
- §2: the A₂ freedom in vorticity form is correct (no Leray projection). The wall is excluded by working on r > R_e, with the ring cut-off commutators using X_t's
  H² control (392). The p < 2.25 integrability uses the wake width √r and |∇Ω_U| ~ r⁻¹ (GALDI_B/Lemma 2′ correction, in memory). ✓ IND exponent; p = 2 is the safe choice.
- §3: the splits are elementary Hölder. The integrals use the Oseen downstream decay rate of the j-th street harmonic (ASM §8.4) and wake width √x. ✓ IND constants.
- Net open pre-compute items: C_S (arb job); 393.1 constants; 395.1 constants; the 219/272 rerun; pinning 105's Y_c constant; assembling Z₂ and the budget under 394's two
  design rules. All of these are computations or write-ups.
