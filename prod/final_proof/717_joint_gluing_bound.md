# 717 — Joint gluing bound ‖(∂_t + Ū·∇)(χδψ)‖ on the grid: 1.3e-4 (vs 1.85e-4 term by term). Still ~2× over; and the budget itself was overstated

glue2.py (round-3 mismatch g(W₃) − g(W₂), uniform stream Ū = e_x on the annulus, 48 times × 1024 angles):
| d | ‖(∂_t + Ū·∇)(χδψ)‖ | ∂_t part alone | ν‖ω_c‖ | total |
|---|---|---|---|---|
| 4 | 1.28e-4 | 8.4e-5 | 3.4e-6 | **1.32e-4** |
| 8 | 1.34e-4 | 1.14e-4 | 1.1e-6 | 1.35e-4 |
Combining the terms helps only ×1.4: there is little cancellation, because the low-m, k = ±1 mismatch is a potential-flow-like perturbation, not a
convected one. (The Ū = uniform model omits the wake sector's commutator and production terms; they are small at r ≈ 44–48 off the wake.)

## Budget correction (712 overstated it)
2Y₀bZ₂ < (1 − Z₁)² with Z₁ ≈ 0.02 + 0.025b ≈ 0.26 gives (1 − Z₁)² ≈ 0.55, not 0.9. With Y₀ ≤ bY, b ≈ 9.4, Z₂ = 47:
**Y < 0.55/(2·9.4²·47) ≈ 6.6e-5.** Disc 1.5e-5 fits; gluing 1.3e-4 does not (×2). Total ≈ 1.5e-4: **the crude route fails by ~2.3×.**

## Consequence
The b·Y route cannot absorb the closure mismatch at its current level. Either
- **Y₀ = ‖A F‖ directly** (514): the gluing forcing is a smooth low-m field at r ≈ 44–48, and its Newton correction is the actual distance to the
  true orbit, plausibly ≪ b·‖F‖. That needs the dense machinery (one more column), so it waits for b's computation; or
- **drive the mismatch down ~3×** (Anderson/secant on the k = ±1, low-m closure entries; each round ≈ 1.7 h here). Plain Picard improved ×1.35 per round.
The second is runnable now.
