# 398 — Correction: the coupled-core certification cost is ∝ K_c³ (doc 57's model), not per-harmonic. Revised Re = 50 budget

Status: 2026-11-18. Supersedes the cost lines of 389 §4, 390 §3 and the 389–397 "pod-hours" estimates.

## 1. What was wrong
389/390 estimated certification as (per-harmonic certinv2 time) × #harmonics. But the coupled core cannot be certified harmonic by harmonic. Doc 57 §4 (d2z_cost
model) gives the structure: coupled certinv_struct with elements = (K_c+½)·n_e dofs (all harmonics of a radial element together; the k-coupling is pointwise in
space) and a recursive interface Schur. Its cost is ≈ 4.7·N_e³ per element, with N_e = (K_c+½)n_e. The element inverse must be dense for a tight
certificate: the comparison-matrix shortcut is DEAD (57: 1e169), so the k-banding (390a) **cannot** be exploited inside the element certificate. It only reduces the
float factorisation and the defect terms. **390a's ×0.27 applies to the float stage, not to the certificate.**

## 2. Revised numbers (57's model, scaled from K_c = 25)
57's table at K_c = 25, n_k = 3.5e5 per harmonic: 1.3e4 core-h (n_e = 1500) / 3.9e3 core-h (n_e = 800), ≤ 47 GB. Total cost ∝ (n/n_e)·K_c³·n_e³ = n·K_c³·n_e²:

| K_c | n_e = 800 | n_e = 400 (if the interfaces stay cheap) |
|---|---|---|
| 25 (57) | 3.9e3 core-h | ~1e3 |
| 50 | 3.1e4 | ~8e3 |
| 60 | 5.4e4 | ~1.4e4 |

Memory per element: 8·N_e² bytes = 13 GB (K_c = 50, n_e = 800). OK.
**On the 256-core machine: K_c = 50 → ≈ 1–5 days; K_c = 60 → ≈ 2–9 days. On one 15-core pod: weeks to months.** (IND, model.)

## 3. Consequences for the layout
- The cut enters **cubically**, so 394's rule "move k_c to 60 for τ_X" costs ×1.7 in certification. Reverse it: **keep k_c = 50**, and pay the budget instead (τ_X ×3 ⇒
  target ×1/9 ⇒ ‖F(x̄)‖_Y ≈ 1e-8 – 1e-7). That is still above the spectral-orbit floor (~1e-10).
- Every unit of T* now matters cubically: k₀ = T*/Ω. The shear-layer question (R387-1) decides between K_c ≈ 45–50 and 60+, i.e. ×2–3 in certification cost.
- Spatial element size n_e enters as n_e²: the smallest SE elements whose interface Schur stays affordable are optimal (57 already recommends ≤ 800–1500).

## 4. The tooling item is the deciding item (as 57 said)
**Coupled certinv_struct (elements × all k ≤ K_c; recursive interface Schur): NOT BUILT.** The current struct certifies S monolithically by splu (57: ~220 GB at
K_c = 25 ✗). Building it is engineering on top of certinv2 (which already has the element/interface lemmas). It is the single prerequisite for the dominant compute.

## 5. Revised total (Re = 50, IND)
Certification 8e3–3e4 core-h (K_c = 50) + orbit, enclosures, buffer and residuals ≈ 1–2e3 core-h ⇒ **≈ 1e4–3.5e4 core-hours ≈ 2–6 days on 256 cores.** The earlier
85–260 pod-hours (≈ 1.3–3.9e3 core-h) was ×5–10 too optimistic.
