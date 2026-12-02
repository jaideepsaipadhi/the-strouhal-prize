# 707 — Radau IIA (3 stages) through the same SDC machinery: the stiff order reduction is gone; η ≈ 1e-4 (H = 0.1) → 1e-5 (H = 0.05), order ≈ 2.5–3

mksdc.py, with a third argument 3: Radau IIA nodes c = ((4−√6)/10, (4+√6)/10, 1), embedded as SDC nodes (0, c₁, c₂, 1) with Q[:,0] = 0
(the integral uses F at the c's only). LU-trick QD on Q[1:,1:], explicit-Euler QE, matching dv list. Row sum of Q at τ = 1: 1 (checked).
tdefect.py: RADAU=1 builds the collocation polynomial on the c's.

V′ defect relative to ‖p‖_E (s = .25 / .75), smooth start, zero tables:
| scheme | H | t = 0.8 | t = 1.6 | t = 3.0 | slow part ‖g_{.25}‖_E |
|---|---|---|---|---|---|
| Lobatto 3, K=3 (production) | 0.1 | 8e-4 | 2e-3 | 3e-3 | 1e-5 (stiff-dominated) |
| Lobatto 5, K=7 | 0.1 | 2.0e-4 | 4.9e-4 | 5.8e-4 | 1.6e-5 (stiff-dominated) |
| Radau 3, K=8 | 0.1 | 8.4e-5 / 4.8e-5 | 8.2e-5 / 4.8e-5 | 3.7e-5 / 2.0e-5 | ≈ d (slow-dominated) |
| Radau 3, K=6 | 0.05 | 1.5e-5 / 8.2e-6 | 1.2e-5 / 6.9e-6 | 4.7e-6 / 2.6e-6 | ≈ d |
- H halved gives ×5.6–8: order ≈ 2.5–3 (stage order 3), against ≈ 2 for Lobatto.
- K = 4 vs K = 8 differ by ≲ 1.6× at H = 0.1; K = 6 is enough.
- The defect is now the ordinary slow truncation error, so its size is honest, and there is no stiff part for M_T to amplify unfairly.

Against Lemma S (706), 82·M_T·η_op ≤ 0.05:
| M_T | η needed | Radau H | cost per period vs production (F-evals: Lobatto 3 K=3 ≈ 17/step; Radau K=6 ≈ 45/step) |
|---|---|---|---|
| 10 | 6e-5 | ≈ 0.08 | ≈ 3.3× |
| 30 | 2e-5 | ≈ 0.06 | ≈ 4.4× |
| 100 | 6e-6 | ≈ 0.04 | ≈ 6.6× |
The cost driver is now M_T (705: ≥ 7.4 on a subspace, likely 10–30), not order reduction.
Caveat: η_op is operator-level. These are single smooth-start values, so a rough-start check (random vector) is needed before fixing H.

## Overall cost now (rigorous dense Ψ)
Columns 2.2e4 × (disc run ×3.3–4.4 + flush) with the interface factorization (697), R3 ×3.7, plus K/2 ≈ 4 extra start-time periods for
m̃ (bootstrap). That is roughly 2.2e4/3.7 × (26 s × 4 × 5 + 9 s) ≈ 3.2e6 s ≈ **900 CPU-h**. On this machine that is not feasible; on 128 cores it is ~7 h.
The m̃ start-time runs dominate. Next lever: the adjoint pass instead of K starts (×5 → ×1 for the bootstrap), or an analytic sup over start
times via U(T,s) = Ψ-structure.
