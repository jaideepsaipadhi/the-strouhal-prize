# 570 — Circ-closure Arnoldi (RO=60 period map) has a spurious unstable mode μ ≈ 1.11. The homogeneous Kelvin closure is wrong for period maps.

arnoldi_c.py ran on arnv60 with integ9c + CVEC circ (13 vectors, 2264 s). The log is in data/session_1127/arnc60.log.

| k=13 | leading |μ| |
|---|---|
| old (free m=0 circulation, 528–552) | 0.9977 ×2, 0.6564 ×2, 0.6279 ×2, 0.5307 ×2 |
| circ (Kelvin at RO) | **1.110** (real), 0.869, 0.804, 0.748, 0.644, 0.530 |

The physical orbit is stable, and its phase mode has μ = 1 exactly. The circ map has a real μ = 1.11, which is spurious: the closure creates it.

The likely reason: over a period, the orbit's wake vorticity crosses RO = 60, so the base circulation Γ_base(RO, t) oscillates. Perturbations that move the wake, the phase mode included, carry circulation through RO. Forcing Γ(RO) = 0 removes that circulation by an artificial boundary torque.

1. 566/567 are valid only for perturbations whose vorticity has not reached RO in the window, and not for period maps.
2. Neither homogeneous m=0 closure is right on a period map. The free closure creates spurious circulation (566). The Kelvin closure forbids genuine flux (μ = 1.11).
3. The correct closure is Γ(RO, t) = −Γ_out(t), with an exterior carrying the crossed vorticity and its induced field (568): the coupled disc+strip with GBC and FSTEP.
4. **All monodromy constants (μ_a, b, Z₁, Γ) are unsettled.** The 0.998 pair and the 1.11 bracket the closure error.

Next: the phase-mode test ‖Φ_T(∂_t x̄) − ∂_t x̄‖ under each closure (known exact answer), then the coupled period map.
