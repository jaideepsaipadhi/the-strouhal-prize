# 669 — C_mix by an energy/cascade argument: the requirement tightens to m_N(r) ≈ 4r

Tail projection P_T (|m| > m_N(r)). With the commutator split
∂_t ω_T + u_b·∇ω_T − νΔω_T = −[P_T, u_b·∇]ω − P_T(v·∇Ω_b):
- uniform part U∂ₓ couples m ↔ m ± 1 only, so the commutator sees only the band m ≈ m_N, strength U m_N/r;
- the band itself is damped at ν(m_N/r)², the same rate as the tail. So leakage needs content to REACH the band;
- two ways in: (a) translation by UT redistributes m by Δm ≈ m·UT/r (≈ 0.34m at r = 48, period T = 16.4);
  (b) strain S of the base wake stretches gradients, m → m·e^{St}, with S ≲ 0.05 in the outer annulus
  ⇒ factor ≤ e^{0.8} = 2.2 per period.
Worst case: content starting at m₀ = m_N/2.2 reaches the band mid-period, having been damped by at least
e^{−ν m₀² (T/2)/r²}, and is then damped in the tail for the remaining half: total ≥ exp(−ν m_N² T (1/2 + 1/(2·2.2²))/r²)
= exp(−0.60·ν m_N² T/r²).
Hence Z₁(i) ≲ (b + 1)·exp(−0.60·ν m_N(r)² T / r²), up to O(1) band factors.

| m_N(r) | exponent at r = 48 | Z₁(i) (b = 9.4) |
|---|---|---|
| 3.27 r = 157 | 4.2 | 0.15 |
| 3.67 r = 176 (gal M) | 5.3 | 0.05 |
| 4 r = 192 | 6.3 | 0.018 |
| 4.5 r = 216 | 8.0 | 0.003 |

668's 3.3r ignored the strain cascade. **Use m_N(r) ≈ 4r** (192 at r = 48). gal's M = 176 is acceptable
(Z₁(i) ≈ 0.05, inside 662's budget: Z₁ 0.30 → 0.35, margin ~12×). The b re-measurement should use MM ≥ 176.
The O(1) band factors and the strain bound S ≲ 0.05 (off-axis outer annulus) are the soft inputs; the clean check is
one stepper application MM = 64 vs 176 vs 256 on tail-heavy probes.
