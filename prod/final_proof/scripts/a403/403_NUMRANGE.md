# 403 — The far-wake ε-perturbation is dissipative in the energy (numerical range ≤ 0): R₀ floor 180 → ≈ 70–80 (if proved)

Status: 2026-11-18. NUMERICAL (float Galerkin + independent grid test). The proof is owed (§4).

## 1. Setting (group A, φ-variable; A_ROUND4 round 6)
h = (I − εT̃)φ satisfies h_τ = L_φh + ε(L_φT̃ + Z)φ, with Z = T̃/2 − G̃, on H = L²(e^{η²/4}), odd class. The flux mode φ₁ is handled by the conserved-flux border.
The current chain bounds the ε-term by **norms**: a_g = ε[(C_L + …)/(1−εC_L) + Z/(g(1−εT))] (C_L = 1.352, Z = 1.000, T = 1.675). This is what floors R₀ (402).
The energy estimate only needs the **symmetric part**: μ(ε) := sup_{h∈Q} Re⟨M(I−εT̃)⁻¹h, h⟩ / ⟨Λh, h⟩, with M = L_φT̃ + Z, Λ = −L_φ, Q = flux-free odd class.

## 2. Findings (numrange.py, gridcheck.py)
- The definitions reproduce the repo constants: ‖T̃‖ = 1.67511 (repo 1.675108), ‖Z‖ = 0.99998 (repo 0.999983) on the odd class including φ₁. ✓
- Galerkin on Q (odd n = 3…NN; NN = 21, 41, 61): **μ(0) = 0 to 1e-15** (spectrum of the symmetric part in [−0.93, +3e-18]). Separately: sym(−ΛT̃) ≤ 0 as a form;
  sym(Z) ≤ 6e-4.
- With the exact (I−εT̃)⁻¹: **μ(ε) = 0 (to 1e-15) for every ε ∈ {0.05, 0.1, 0.197, 0.3, 0.4, 0.5, 0.6}**, NN = 41 and 61.
- **Independent check without Galerkin truncation** (grid operators, finite-difference L): 300 random flux-free h, max Re⟨Mh, h⟩/⟨Λh, h⟩ = **−0.0043 < 0**.
⇒ On the flux-free class the ε-perturbation **costs nothing in the energy** (numerically). The norm constants C_L and Z are pure transport/antisymmetric content.

## 3. Consequence (agrp_unified_numrange.py: Z, C_L → 0.01 in the level-1 rate; everything else unchanged; r capped at 0.49)
L3 loop at Re 50, D = 1.40:

| R₀ | 40 | 60 | 80 | 100 |
|---|---|---|---|---|
| a(τ₀), rows ×1 | 0.84 | 0.60 | 0.48 | 0.41 |
| loop, rows ×1 (Re 65 stand-in) | 14.8 | 2.17 | **0.99** | **0.60** |
| loop, rows ×0.5 | 5.04 | 1.44 | **0.74** | **0.47** |

**R₀_min ≈ 80 (stand-in rows) / ≈ 70 (Re 50-scaled rows)**, against ≈ 165–180 from 401. The binding term is now the interior trace rows (D_a) and the remaining
norm constants (C, T, level 2), not the ε-perturbation.

## 4. What is owed before this is usable
1. **Proof of Re⟨M(I−εT̃)⁻¹h, h⟩ ≤ δ⟨Λh, h⟩ on Q.** Either analytic (the exact zero suggests an identity: sym(M) = −(·)*(·)), or arb Galerkin plus a tail bound (the
   tail estimates of agrp_phi.py carry over).
2. **The actual proof weight is the 3-zone capped weight (doc 8c), not pure e^{η²/4}.** The numerical range must be re-checked in that weight (the antisymmetric
   structure can pick up an O(weight-gradient) symmetric part in the tail zone).
3. **The flux-mode coupling** (φ₁ ↔ Q, leak l ≈ 1.83) is outside Q. It must be routed through the border as before; check that its constants do not re-dominate.
4. Replace the norm constants consistently in **gam()** (level 1) and the **level-2 / window** constants (Γ₁, C_L̃), not only in a_g (here only Z and C_L were swapped).
5. Below R₀ ≈ 100 the interior/exterior pieces (EXT-XBAR, 105 exterior, Z2_par) tighten. Their R₀-dependence must be re-scanned.

## 5. Follow-up (same day): capped weight and identity search
**Owed item 2, capped weight (capped.py).** Same Galerkin test in the weight w² = e^{η²/4} (|η| ≤ R), continued by a power |η|^γ (C⁰ join):

| weight | μ_W = sup Re⟨Mh,h⟩_W/⟨Λh,h⟩_W (Q, NN = 41) |
|---|---|
| pure Gaussian | 0 (1e-15) |
| R = 6, γ = 6.8 (doc 8c's final weight) | **0.0013** |
| R = 6, γ = 5.0 | 0.0005 |
| R = 8, γ = 6.8 | 0.00001 |

The weight's tail picks up a tiny positive symmetric part (O(1e-3)) **instead of the norm-sum 2.4**. That is negligible for the loop (the scan used 0.01).
Caveat: in the capped weight sym(Λ)_W has a near-zero bottom eigenvalue in the Hermite basis (the polynomial tail zone is poorly represented by Hermite functions).
A basis adapted to the tail zone is needed for a rigorous version.
**Owed item 1, identity search.** sym(M) on Q has a geometrically decaying negative spectrum (−10.1, −4.4, −2.0, −0.86, …, ratio ≈ 0.44) plus a near-null space.
That is consistent with −(positive smooth-kernel operator), but a least-squares fit to 8 natural Gaussian-weighted quadratic forms leaves a 9 % residual.
**No closed-form identity found yet.** Route for rigour: arb Galerkin on Q (agrp_phi.py's quadrature machinery) plus a tail bound for modes > NN. The form-relative
tail is controlled because ‖Λ^{-1/2}MΛ^{-1/2}‖ ≈ 0.96 is bounded, so the tail contributes ≤ 0.96·(projection error), which decays with NN.
