# 425 — Street side, cheapest proof route: eliminate the mean exactly, then a Perron majorant beyond x ≈ 170 and a small certified window [100, 170]

Status 2026-11-19. RUN (a412/w_saveG.py, g_analyze.py, g_tail.py, g_red.py; float, IND; coarse W: K_W 2, ND 10, NE 20).

## 1. Mean elimination (Schur complement) — lemma-level step
The loop G has no mean→mean block, so (I − G) is invertible iff the **mean-eliminated street map** R = G_SS + G_S0 G_0S is a contraction:
(I − G)⁻¹ is explicit in (I − R)⁻¹ and the mean blocks. The mean enters only through its own inverse (k = 0 operator: group A's OU structure, Lemma 404 coercivity —
already in the proof), so no new certification for k = 0.

| map | ρ | best positive-weight sup gain (Perron ρ(\|·\|)) | balanced L² one-step | balanced L² ‖·²‖^{1/2} |
|---|---|---|---|---|
| full G (424) | 0.311 | 4.50 | 3.40 | 1.03 |
| **R (mean eliminated)** | **0.163** | 1.93 | **0.881** | **0.439** |
- Eliminating the mean removes most of the non-normality: one step of R already contracts in the balanced L² norm (0.88), and R² gives 0.19.

## 2. Where the phase cancellation is needed: only near the inflow
Perron majorant of R restricted to x ≥ X_t (positive weights, i.e. the cheap 379 Schur/Perron technique with certified sups — no phase information):
| X_t | 100 | 120 | 150 | 200 | 250 |
|---|---|---|---|---|---|
| ρ(\|R_T\|) | 1.93 | 1.50 | **0.93** | **0.42** | 0.19 |
| balanced L² ‖R_T‖ | 0.88 | — | 0.44 | — | 0.08 |
**Beyond x ≈ 170 a plain positive majorant closes** (the street is weak enough there that its couplings need no cancellation). Only the window [100, ~170] needs a
phase-keeping (L²/computed-inverse) argument.

## 3. Proof plan for the street at R₀ = 100 (replaces the street lemma)
- **(S-a) Per-k operators 𝓛_k (k ≠ 0) about the W mean:** inverse bounds by a weighted energy estimate (the ikΩ term is skew, drops from Re⟨·,·⟩; a decreasing
  x-weight gives coercivity from ū·∇w) — analytic, needs only certified sups of ū, ∇ū, ∇ω̄ from x̄. Used inside the tail majorant.
- **(S-b) Tail lemma, x ≥ X_t ≈ 170–200:** Perron/Schur majorant of R_T with certified street sups (379 machinery) — target ρ ≤ 0.5.
- **(S-c) Window [100, X_t]:** certify ‖(I − R_win)⁻¹‖ in the balanced L² norm on the W discretisation of the window (coarse grid: ≈ 1.7e3 street unknowns per k;
  production ≈ 1e4) by approximate inverse + residual (Z₀-type, interval arithmetic) — small compared with the near-field certification.
- **(S-d) Window–tail coupling:** 2×2 block Schur with (S-b), (S-c) and the cross couplings (certified sups).
- **(S-e) Mean:** group A inverse (existing), now with the true street's Reynolds forcing as data (redo 379's G with the W street).
Caveats: coarse grid and K_W = 2 (ρ of the full G is 0.31 here vs 0.35 at production); restricting R to x ≥ X_t approximates the tail operator (inverses were global);
the tail lemma must be posed with the proper interface condition at X_t. Production-grid re-measurement (matrix-free) is owed.
