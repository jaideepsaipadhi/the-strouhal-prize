# 426 — (S-a) the naive weighted-energy lemma for the per-k street operator is FALSE; the mean-shear feedback breaks it

Status 2026-11-19. RUN (a412/energy_check.py; float, IND; coarse W: K_W 2, ND 12, NE 24).
Claimed (425 S-a): Re⟨𝓛_k ω, ω⟩_w ≥ c‖ω‖²_w with w = e^{−σx}, c = σu_min/2 − νσ²/2 (ikΩ skew; ū·∇ with decreasing weight; viscous cross term absorbed),
so ‖𝓛_k⁻¹‖_w ≤ 1/c. u_min = inf ū_x = 0.851 (x ≥ 100).

Measured ‖𝓛₁⁻¹‖_w (full patched operator incl. the Biot–Savart feedback u_k·∇ω̄; power iteration on L⁻ᴴL⁻¹), street window [100, 450]:
| σ | 0 | 0.01 | 0.02 | 0.04 | 0.08 |
|---|---|---|---|---|---|
| measured | 194 | 336 | 922 | 1.3e4 | 6.6e6 |
| "bound" 1/c | — | 235 | 118 | 59 | 30 |
(window [100, 2000]: 268 at σ = 0, then larger.) **The bound is violated and the norm grows with σ.**

**Why:** the derivation dropped the feedback term u[ω_k]·∇ω̄ (the k-harmonic's own Biot–Savart velocity acting on the mean wake's vorticity gradient — the
Orr–Sommerfeld shear term). It is nonlocal, not sign-definite, of size |∇ω̄| ~ |ω̄|/√(νx) across the wake, and it carries information upstream through ψ
(elliptic), which is exactly what a decreasing-in-x weight penalises. The local transport–diffusion part is coercive; the shear feedback is not small relative to it.
The per-k operator is strongly non-normal (‖𝓛₁⁻¹‖ ≈ 200–270 in plain L² while the loop contracts — 423–425 — only through cancellations).

**Consequences for the street plan (425):**
- (S-a) as an analytic energy lemma: dropped. Per-k inverses must either be certified numerically (window) or bounded by the existing **242 machinery** (Lemma M′/S/S′:
  frozen-x max-principle with decay rates γ_k = κ_k − μ_k, which already contains the shear term through μ_k) — that is the candidate for the tail (S-b).
- The window certification (S-c) is unaffected (it computes the inverse anyway).
- Next: evaluate 242's per-k bounds (γ_k, sup-norm gains) on the W mean for x ≥ 170 and check that the tail majorant (ρ(|R_T|) ≈ 0.42–0.93 measured with exact inverses)
  still closes when the exact inverses are replaced by 242's bounds.
