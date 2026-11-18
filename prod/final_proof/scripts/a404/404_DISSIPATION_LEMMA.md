# 404 — Dissipation Lemma for the far-wake ε-perturbation (PROVED), and the resulting R₀ floor

Status: 2026-11-18. Lemma PROVED by hand; identity verified numerically (a403/verify_identity.py, 4e-6 = finite-difference error). Self-refereed (§4).

## Lemma 404 (exact identity + sign)
Let h be odd, smooth, Gaussian-decaying and flux-free, i.e. f := d⁻¹h = −∫_η^∞ h has ∫f dη = 0, so that F := ∫₀^η f also decays (this is the class Q, h ⊥ φ₁ in H).
With T̃h = Gh − G''F, G̃h = Gh + G'f, Z = T̃/2 − G̃, L_φu = u'' + (η/2)u' + u, and ⟨u, v⟩_w = ∫uv e^{η²/4}dη:

  Re⟨(L_φT̃ + Z)h, h⟩_w = −∫h'² + ∫(¾ − η²/4)h² + ∫(⅜ − 3η²/16)f²   (all integrals dη, unweighted),

and this is **≤ 0**, with equality only for h ∝ φ₁ = G′ (the flux mode, excluded from Q).

**Proof.** Since G·e^{η²/4} = 1: ⟨Gu, v⟩_w = ∫uv, ⟨G''u, v⟩_w = ∫qu v with q = η²/4 − ½, and ⟨G'u, v⟩_w = −∫(η/2)uv. L_φ is w-symmetric, so ⟨L_φT̃h, h⟩_w = ⟨T̃h, L_φh⟩_w.
With L_φh = (h' + ηh/2)' + h/2 and repeated integration by parts (all boundary terms vanish on Q):
- ∫hL_φh = −∫h'² + ¾∫h²;
- −∫qF·L_φh = ∫(η/2)Fh' + ∫qfh' + ∫(η²/4)Fh + ∫(ηq/2)fh − ½∫qFh;
- Z part: −½∫h² − ½∫qFh + ∫(η/2)fh.
Using ∫(η/2)Fh' = −½∫Fh − ∫(η/2)fh, the F-terms cancel exactly. Then ∫qfh' = −∫(η/2)fh − ∫qh², ∫(η/2)fh = −¼∫f², and ∫(ηq/2)fh = −¼∫(3η²/4 − ½)f². Collecting gives the identity.
Sign: (i) for odd h, ∫h'² + ¼∫η²h² ≥ (3/2)∫h² (oscillator −d² + η²/4, ω = 1, first odd level 3/2). (ii) For any f, ¾∫f'² + (3/16)∫η²f² ≥ ⅜∫f² (oscillator, ground level
√(¾·3/16) = ⅜). With ∫h² = ∫f'²:
  RHS = −[∫h'² + ¼∫η²h² − (3/2)∫h²] − [¾∫f'² + (3/16)∫η²f² − ⅜∫f²] ≤ 0.
Equality needs f the ground state of (ii) (f ∝ e^{−η²/4} = G) and h = f' = G' the first odd state of (i), which is φ₁. ∎

## Consequence for the far-wake energy estimate
With φ = (I − εT̃)⁻¹h: ε⟨Mφ, h⟩ = ε⟨Mφ, φ⟩ − ε²⟨Mφ, T̃φ⟩. The first-order term is ≤ 0 by Lemma 404 (on Q). The loss is **second order**: ε²·C₂ with
C₂ = sup|⟨Mφ, T̃φ⟩|/⟨Λφ, φ⟩ ≈ 0.76 (NN = 41), 0.83 (NN = 61) (float; converging toward ≈ 1). Plus the equivalence ⟨Λφ, φ⟩ ↔ ⟨Λh, h⟩ (factor (1 ± ε‖T̃‖_form)).
The old first-order norm loss ε(C_L + Z/g) ≈ 2.4ε becomes **≈ 1.0·ε²**. At R₀ = 100 (ε₀ = 0.197): 0.47 → 0.04.

R₀ scan with a_g = 1.0·ε² (and Z, C_L → 0.01 in the rest of level 1; agrp_unified_numrange.py, AG2 = 1.0), Re 50, D = 1.40, L3 loop:

| R₀ | 60 | 80 | 100 |
|---|---|---|---|
| traces ×1 (Re 65 stand-in) | 1.76 | **0.89** | **0.56** |
| traces ×0.5 | 1.25 | **0.68** | **0.45** |

**R₀_min ≈ 75–80** (≈ 70 with Re 50 traces), against 165–180 (401).

## Remaining owed (for full rigour of the R₀ reduction)
1. C₂ rigorous: an arb Galerkin bound plus a tail estimate (form-relative operators bounded, ≈ 0.96).
2. The capped weight: the identity was proved for w = e^{η²/4}. In the capped weight (403 §5: μ_W ≈ 1e-3) the tail zone adds a small explicit term from the weight
   gradient. Redo the integration by parts with w′/w in the tail zone. The extra terms are supported at |η| > R = 6, where h is exponentially small.
3. Flux-mode coupling (φ₁ ↔ Q via T̃): routed through the conserved-flux border as before. Check its constants (leak ≈ 1.83) at the new R₀.
4. Propagate the improvement consistently through gam() and the level-2 / window constants (only level 1 was swapped here).
5. Re-scan the other R₀-dependent items (EXT-XBAR, 105 exterior, Z2_par) at R₀ ≈ 80.

## Self-referee
- Identity: re-derived term by term. The numerical check (50 random h ∈ Q, relative error 4e-6 ≈ FD error) confirms it, including the cancellation of all F-terms. ✓
- Oscillator constants: −d² + ω²η²/4 has levels ω(n + ½). (i) ω = 1, odd ⇒ n ≥ 1 ⇒ 3/2 ✓. (ii) −¾d² + (3/16)η²: levels √(¾·3/16)(2n+1) = (3/8)(2n+1) ✓.
- Decay of F on Q: ∫f = 0 ⇔ h ⊥ φ₁ (⟨h, φ₁⟩_w = ∫h·(−η/2) = ½∫f). ✓
- Verdict: **ACCEPT. Lemma 404 PROVED. The R₀ consequence is IND until items 1–5.**
