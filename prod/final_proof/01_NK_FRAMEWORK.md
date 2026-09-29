# 01 — Newton–Kantorovich framework

Source: sources/ASM_THEOREM.md, §§3, 8–12. This file condenses those sections; the full proofs are in the source.

## N0. The NK theorem, in radii-polynomial form (PROVED)

Let F : X → Y be C¹, and let A be an approximate inverse of DF(x̄). Suppose:
- ‖A F(x̄)‖ ≤ Y₀,
- ‖I − A DF(x̄)‖ ≤ Z₀ < 1,
- ‖A(DF(x) − DF(x̄))‖ ≤ Z₂ ‖x − x̄‖.

Then, if (1 − Z₀)² > 4 Z₂ Y₀, F has a unique zero in the ball B(x̄, r) for every r in [r₋, r₊].

## Structural facts (PROVED, ν-independent; re-checked for Re = 65 on 2026-09-26)

- **F is exactly quadratic** (§8.1). Z₂ is therefore a constant, and r₊ = ∞.
- **X is a graph norm** (§8.2). This removes the derivative loss.
- **Harmonic weight** (§8.3). The weighted Wiener algebra settles N4b and N4d.
- **Lip(DF) ≤ 1 in the adopted X/Y** (§10.3, E1 closed; R-b path §10.4b). As a result Z₂ ≤ ‖A‖.
- **The k = 0 norm is R1** (§12): uncapped W, e = |ω₀|_{C^α_W}, a₀ = |∇ψ₀|_{C^α}.
  - The j = 0, k = 0 monomial Lipschitz bound is OPEN and BLOCKING, per §12 as written.
  - Status to confirm: LIP_K0_RESOLUTION says the k = 0 exterior in the group-A energy norm dissolves the ω₀∇⊥ψ₀ blocker (referee 9, ACCEPTED_WITH_NOTES). → See 02, leaf N4-k0.

## Budget (ASM §11; PROVED given the Floquet input)

- **Lower bound on ‖A‖.** ‖A‖ ≥ (1 − Z₀)/|λ_amp|, where λ_amp is the amplitude Floquet exponent.
- **Necessary residual.** This forces ‖F(x̄)‖_Y < λ_amp²/4.
- **Working target: ‖F(x̄)‖_Y ≤ 1e-9.**
- **Re = 65 note.** λ_amp is larger in magnitude at Re = 65, so the necessary cap loosens. It is measured by ffgaps.py (INDICATIVE) and certified by N5.1.
