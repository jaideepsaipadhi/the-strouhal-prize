# 668 — Z₁(i): the advective band-coupling makes a fixed m_N = 64 untenable; the requirement is m_N(r) ≳ 3.3r

## Why block-diagonal tail handling fails at low m_N
With A = blockdiag(A_N, Λ_tail⁻¹), the core←tail entry of Z₁ is A_N·P_N(U∂ₓ)P_T. U∂ₓ couples m ↔ m ± 1 with
strength U·m/r, so this entry is ~ ‖A_N‖·U·m_N/r ≈ 148·1.3 at r = 48, m_N = 64. Hopeless. Advection is skew in the
FULL energy, but not across a sharp cut. A purely diagonal-tail Z₁ can only work where diffusion beats the
band coupling (m ≳ Ur/ν ≈ 1200 at r = 48), which is not available.

## Period-map smoothing is what saves it
In the period-map NK, Z₁(i) = ‖(I − Ψ_N)⁻¹P_N(Ψ − Ψ_N)‖ plus the tail rows ‖P_TΨ‖. Over one period:
- tail rows: content at m > m_N at radius r is damped by e^{−νm²T/r²} (advection redistributes it in m by
  Δm ≈ m·UT/r ≈ 0.34m at r = 48, which stays in the tail if m_N is large enough);
- core←tail column: to reach m ≤ m_N from m > m_N the content must cross the band while being damped at ≥ the
  band rate, so it is ≲ e^{−νm_N²T/r²}·C_mix.
So Z₁(i) ≲ (b + 1)·C_mix·max_r e^{−ν m_N(r)² T / r²}.
**Requirement:** νm_N(r)²T/r² ≥ 7 for every r in the disc, i.e. **m_N(r) ≥ r·√(7/(νT)) ≈ 3.27·r**
(r = 48: 157; r = 30: 98; r = 10: 33). Then Z₁(i) ≲ 10·C_mix·e^{−7} ≈ 1e-2·C_mix.

## Status of the current numbers
- gal (Y₀): |m| ≤ 96 for r < 8, ≤ 128 beyond, final state M = 176. At r = 48: 128 gives e^{−4.7}, 176 gives e^{−8.8}.
  M = 176 meets the requirement; 128 is short beyond r ≈ 39.
- Period map for b (arn_psi: MM = 64, NM = 65): meets it only for r ≲ 20. **b and the slow-pair data must be
  recomputed on a truncation with m_N(r) ≥ 3.3r** (e.g. MM = 160–176 in the stepper). Expected effect on b: small,
  since the slow pair is near-body and low-m, but the outer-annulus transient (600's pile-up at 30–48) is exactly
  where MM = 64 is under-resolved.
- C_mix (non-normal transfer across the band over one period): a one-application measurement, MM = 64 vs 176 on
  tail-heavy probes, or bounded by the same energy argument with base strain |∇U_b| ≲ 0.05 in the annulus.
