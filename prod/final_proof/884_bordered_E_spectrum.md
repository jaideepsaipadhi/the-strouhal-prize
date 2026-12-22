# 884 — Bordered |k| ≤ 2: ‖E‖ = 3.33, but ρ(E) ≈ 0.69 — the obstruction is transient, not spectral

> **CORRECTION (891):** every operator number below was measured at Re = 65 (ν = 2/65) on the Re = 50 orbit, because GAL_RE was unset. Treat the values as invalid for Re 50; the method stands.

Let E = I − P_b·DF on |k| ≤ 2 plus Ω, where P_b is the border-Schur PC built on PD (the deflated GS from 882), and DF = [J g_Ω; φᵀ 0]. The exact adjoint passes the dot test (758.41364609 vs 758.41364617).

## Results
- **Norm.** Power iteration in H¹ with Ω weight 3.488² gives ‖E‖ = 3.285, 3.314, 3.324, 3.328, 3.331. Converged, ≈ 3.33.
- **Spectrum.** Arnoldi on E (24 steps, H¹) gives Ritz moduli 0.690, 0.658 ×2, 0.608 ×2, 0.551 ×2, 0.52. So the spectral radius is about 0.69 < 1.
- **Powers.** ‖E⁴‖ ≥ 3.2 (power iteration: 1.87, 3.22, …, interrupted by an environment restart). The transient growth is strong, typical of the non-normal Oseen/advection structure.

## Meaning
- The bordered low-k operator is a contraction in spectrum. The Neumann series Σ E^j P_b therefore converges, so the fixed linear operator 𝒜_d = Σ_{j<d} E^j P_b has defect I − 𝒜_d DF = E^d. That defect goes to 0, but only after a transient that is still ≥ 3 at d = 4.
- A GMRES/Chebyshev polynomial would shorten the transient. GMRES on this system reaches 1e-6 by iteration 22 (883).
- Certifying ‖E^d‖ < 1 means power iteration on E^d and (E^d)ᵀ, about 2d PC+J applications per step at ~1.5 min each, so d ≈ 20 costs about 1 h per power step. This environment restarts every few hours, which kills runs; the PC now reloads from its dump in about 5 min, but in-flight iterations are lost.

## Next
Measure ‖E^d‖ for d = 8, 16 with checkpointing of the power-iteration vector after every step, so restarts don't lose work.

## Update: ‖E⁸‖
Checkpointed power iteration (99_Epow_ck.py), started from the E-worst vector: 0.210, 1.013, 1.466 (still rising).

So ‖E⁸‖ > 1.46, while ρ(E)⁸ ≈ 0.05. The non-normal transient is at least ~30× at d = 8, and the Neumann polynomial needs d ≳ 20–30. A d = 16 run follows automatically and checkpoints after every power step.

## Update: ‖E⁸‖ converged, ‖E¹⁶‖ < 1
Checkpointed power iteration (H¹ with Ω weight):
- ‖E⁸‖: 0.210, 1.013, 1.466, 1.476 → **≈ 1.48**
- ‖E¹⁶‖: 0.0152, 0.0839, 0.0851 → **≈ 0.085**

So on the bordered |k| ≤ 2 system, the fixed linear operator

  𝒜₁₆ = Σ_{j<16} E^j P_b,  with I − 𝒜₁₆·DF = E¹⁶,

has **‖I − 𝒜₁₆ DF‖_{H¹} ≈ 0.085 < 1**. This is the first low-k coupled Z₁-type quantity below 1. Applying 𝒜₁₆ costs 16 × (PD + J).

Still open:
- Harmonics k ≥ 3 (to be checked with blocks extrapolated from k = 1, 2).
- The full Γ/DF_true.
- Rigorous enclosure.
