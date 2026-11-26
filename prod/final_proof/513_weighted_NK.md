# 513 — Weighted NK norm checked: it gains at most about 3×, not enough

## Setup
Let v = ρu with ρ = e^{−ηx} for 0 < x < X, capped at 1 upstream and constant beyond X.

**Conjugated linear operator.** ρ(U·∇)(ρ⁻¹v) = U·∇v + ηU_x v is a damping term of size η·U_x. The −νη²v term is anti-damping but negligible.
- **b_w:** transport now decays like e^{−ηx}, so the 512 §2 bound becomes b_w² ≈ ℓ/(2η) + b_F². Here b_F is the near-field Floquet part, unknown;
  I tried 5, 10 and 30.
- **Y_w:** this is ‖ρR‖. The residual sits at x_R ≈ 50, so Y_w ≈ e^{−ηx_R}Y.
- **Z₂ (correction to 512 §5).** The bilinear term is *not* weight-neutral: ρB(ρ⁻¹v, ρ⁻¹w) = ρ⁻¹B(v, w), so Z₂_w = 4·max ρ⁻¹ = 4e^{ηX}.
- **NK condition:** 32 b_w² Y e^{η(X − x_R)} < (1 − Z₁)² = 1/4.

## Optimised over η

| cap | b_F | best η | Y needed | unweighted (b² ≈ 2500 + b_F²) |
|---|---|---|---|---|
| X = 100 (472's capped weight) | 5 / 10 / 30 | 0.02 | 2.3e-6 / 2.1e-6 / 1.4e-6 | 3.1e-6 / 3.0e-6 / 2.3e-6 |
| X = R = 60 (NK on the gal domain only, W as boundary operator) | 5 / 10 / 30 | 0.09 / 0.08 / 0.04 | 1.0e-5 / 8.5e-6 / 3.4e-6 | same |

## Reading
- The weight trades b against Z₂. The b_w² ~ 1/η gain is eaten by e^{η(X − x_R)}, because the residual lives near the downstream end.
- **With X = 100 the weight is worse than useless.** With X = R it gains 1.5–3×.
- **Every route lands at Y ≲ 1e-5 (best case) to 1e-6.** R60_4 has Y = 2.2e-4, which is **20–200× short**. This uses only the transport floor and an optimistic b_F,
  with wake amplification beyond b_F ignored.
- **Not a cheap fix.** Neither the norm choice nor a cheap residual lever (511) closes a gap of 1–2 orders. Closing it needs a substantially more accurate
  approximate orbit in r ≈ 40–60:
  - M ≥ 256 in gal, with the PC rebuilt for it;
  - or a domain split, so the r > 40 wake is carried entirely by W, whose own residual would then have to be ≲ 1e-6 in the same norm.

  It also needs a proof architecture where b is genuinely small:
  - for example, NK on a near field only (r < 20, where U_x > 0 everywhere outside the bubble and transport exits quickly), with the wake as a
    separately certified one-way map, as in Theorem A's causal structure (456 Z3). Then b is the near-field b_F and x_R moves to the near field,
    where Y is already small (in-band 3e-6 range).
- **That last option is the structural lead.** The causal (one-way) far field means the NK need not see the wake's b at all. The wake residual enters
  only through a downstream-to-upstream coupling, which is weak: about the multipole far→near coupling of 474. Pinning the strength of that
  feedback is the next real question.
