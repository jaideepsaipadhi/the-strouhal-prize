# 819 — Hessian Lanczos per amplified direction, and Z₂⁰ over all inputs

Built an exact Hessian–vector product for q_i(h) = vᵢ·D²E[h,h] (hvp.py): jax gradient of the bilinear source along the
linear trajectory of h, injected into cpladj's adjoint through its per-state bar input. Check: q(v₁) = 5.169868e-4 =
v₁·H v₁ to 7 digits. Lanczos (12 steps, D-norm on inputs; hlanc.py, hl.sh), all converged to 3–4 digits:
| i | σᵢ | ‖Hᵢ‖ | σᵢ‖Hᵢ‖ |
|---|---|---|---|
| 1 | 665.8 | 0.446 | 297 |
| 2 | 327.5 | 0.193 | 63 |
| 3 | 282.5 | 0.219 | 62 |
| 4 | 152.0 | 0.284 | 43 |
| 5 | 88.7 | 1.319 | 117 |
| 6 | 38.6 | 0.850 | 33 |
⇒ sup_h (Σσᵢ²(vᵢ·D²[h,h])²)^{1/2}/‖h‖² ≤ (Σσᵢ²‖Hᵢ‖²)^{1/2} = **340** (rigorous given the Hᵢ norms; full input space).

Z₂⁰ = sup_h ‖D²[h,h]‖/‖h‖² (same D-norm), nonlinear power iteration seeded at H₅'s top vector (z2full.py):
25.6, 39.0, 41.3, 42.6, 44.0, 46.3, 50.1, 54.9 — still rising (a lower bound; ≥ 55).

So α₂ = 340/Z₂⁰ ≤ 340/55 ≈ **6.2** (and falls as Z₂⁰'s sup rises). Note the subspace values (817–818: 2.1, 3.95) were
far below the true σ-sup (340 vs 41.8) — the worst inputs for the Hessians are not in the mode/band span.

Budget (803/816 accounting), α₂ = 6.2: (3 + 6.2 + 2.4)/7.5 × 0.13 ≈ 0.20 vs 0.28 — **closes, margin ≈ 1.4**.
The numerator is now an honest full-space value; the denominator Z₂⁰ is a lower bound (conservative for α₂), but
Z₂⁰ itself enters the budget multiplicatively, so its *true* sup (not yet converged, ≥ 55 in D-norm vs the 47 used
in the old norm) must be re-measured in the same norm as Y₀ before the inequality is certified.
