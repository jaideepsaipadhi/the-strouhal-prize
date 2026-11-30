# 660 — The far field is slaved: its long-wave amplification never enters the NK condition

## The structural fact (from arn_psi/couple_abc)
b's unknown is the DISC state only: y ∈ C^{nb×NM} (nb = 345, NM = 65; /tmp/defl2_Y.npy, psipow_Y.npy). The strip is
recomputed inside every period-map application (Picard over the window). The exterior is therefore not an NK
unknown. It is a slaved field, determined by the disc data through the exterior problem. 659's block-NK over
(near, far) states with a common radius was the wrong frame: it charged the far long wave to the NK condition.

## Slaved formulation
Full problem: F_D(y, w) = 0 (disc), w = E(y) (exterior, x > 200 in the far box; strip internal to F_D).
Exterior equation: B w = D·out(y) + N_f(w) + N_fn(y, w) + R_f, with B the far operator (certified, continuum ≲ 215 for
k=1), out(y) the strip outflow, R_f the orbit's far residual (street ≤1%·, base ≤ 2e-3 → tiny).
Step 1: for each y in the NK ball, solve the exterior by contraction. Step 2: NK on y ↦ F_D(y, E(y)), whose
derivative differs from the closed model's only through the far→near feedback (657: ρ ≤ 2e-3 at a 100 cut,
4e-4 at 200). That is a Z₁ entry of size ≲ b_n·ρ ≤ 9·2e-3 ≈ 0.02.
**So b = b_n ≈ 9 (the measured closed-model value) and the far amplification appears only in the size of w.**

## Step 1: the exterior contraction (k-structure kills the self-interaction)
Size of w: r_f ≤ ‖X‖·Y₀-scale. With X ≤ 415 (pessimistic, 659) and near forcing ~ Y₀ = 4e-5: r_f ≲ 0.017 (W-L²).
Self-interaction N_f(w) = ∇·(u_w w). First-order w is k = ±1 (the long wave). Its square lands in k = 0, ±2, never
directly in k = ±1, so the k=1 resolvent (the 200) acts only on cubic terms:
- k=1×k=1 → k=2: r₂ ≤ ‖B₂⁻¹∇‖·c_u·r₁², with ‖B₂⁻¹∇‖ ≤ √(‖B₂⁻¹‖/ν) = √(58/0.04) ≈ 38
  (energy identity, Re B = −νΔ: ν‖∇v‖² ≤ ‖f‖‖v‖);
- back to k=1: δr₁ ≤ ‖B₁⁻¹∇‖·c_u·2r₁r₂, ‖B₁⁻¹∇‖ ≤ √(215/0.04) ≈ 73;
- c_u = sup|u_w| per unit ‖Ww‖: at x ≥ 200 the weight is W ≥ √(1+r) ≳ 14 on the wake axis, and the long-wave
  packet has scales κ⁻¹ = 2.6 (streamwise) and b ≈ 6 (lateral). The 2D Biot–Savart estimate
  ‖u‖_∞ ≲ ‖ω‖_{L²}^{1/2}‖∇ω‖_{L²}^{1/2}, together with ‖∇ω‖ ≤ (κ + 1/b)‖ω‖ on the packet, gives c_u ≲ 0.25/14 ≈ 0.02.
  (The H¹ control of the packet comes from the same energy identity.)
⇒ δr₁/r₁ ≤ 73·0.02·2·38·0.02·r₁² ≈ 2.2 r₁² ≤ 6e-4 at r₁ = 0.017. The k=0 path (mean-flow correction by A2's
marching, gain ≤ x^{1/2}-type, bounded on the box) is of the same order.
Cross terms N_fn: u_y·∇w in the far box (disc-induced velocity ~ 1/r ≤ 5e-3·|y|) and u_w·∇y_strip near the cut
(bsfar: ≤ 0.015 r_f) are linear in w with small coefficients. Contraction factor ≲ 1e-2.
**The exterior contraction closes with factor ~1e-2, and its only output for the NK condition is the ρ-sized feedback.**

## Budget with the far field slaved
b = 9, Z₁ = 0.02 + 9·0.025 + 0.02 (feedback) ≈ 0.27, (1 − Z₁)² ≈ 0.54, 2Y₀bZ₂ = 2·4e-5·9·47 ≈ 0.034:
**margin ≈ 16×.** (621's 6.4× at b=15 assumed the exterior inside b; it is not.)

## What remains rigorous-to-write for item 6
- The c_u estimate with explicit constants (2D Gagliardo–Nirenberg/Biot–Savart, W-weight lower bound on the box).
- Feedback ρ as an operator norm (power iteration of the loop, 657), not a spectral radius.
- The far operator constants (636 transit constants; 645–646 commutators) — these now only enter r_f and the
  contraction factor, both with orders of magnitude to spare. The sharpness battle over 158 vs 215 is moot.
- Caveat to verify: that b_n (closed model) is measured in a norm compatible with Z₂ = 47 (doc 532), and that the
  strip-internal part of the exterior (x < 200, or < 100 at X1=100) is inside the closed model — it is (couple_abc).
