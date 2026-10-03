# 381 — Strip constant A: CLOSED (arb). A ≤ 10.48 (target ≤ 32.4); the numerical value is 2.72
Setting (220 §2): on r = 1, f = −u_wp·n, u_wp = H∗g, |g| ≤ G W⁻². The wall correction satisfies sup_{r≥1}|∇φ_g| = sup_θ (f² + (𝓗f)²)^{½} (220, PROVED). A := that sup / G.
Script: `strip_a.py FB δ ρ` (arb, prec 512, < 1 s). Run: `python3 strip_a.py 2.123 0.002 0.03` → Hb ≤ 10.2552, **A ≤ 10.4726**.

## Lemma A (conjugate function, Dini form). PROVED
𝓗f(θ) = (1/2π)∫₀^π [f(θ−t) − f(θ+t)]cot(t/2)dt. The two arguments differ by 2t. Use cot(t/2) ≤ 2/t on (0, δ), and ∫_δ^π cot(t/2) = 2 log(1/sin(δ/2)):
  |𝓗f| ≤ (1/π)∫₀^{2δ} ω(s)/s ds + (2/π)F log(1/sin(δ/2)).   (The first draft of 381 had ω(t) instead of ω(2t); this version is corrected.)

## Kernel bounds. PROVED from ASM_N57V §1
- H = [[−q, p−Φ], [p, q]] with (p, q) = ∇E + ν∇Φ. Hence |H| ≤ |∇E| + ν|∇Φ| + |Φ| and |∂_eH| ≤ |∇²E| + ν|∇²Φ| + |∇Φ|.
- Φ = (2πν)⁻¹e^{az₁}K₀(ar). Write κ_n(r) := e^{ar}K_n(ar), so that e^{az₁}K_n(ar) = e^{−ad}κ_n.
- |∇Φ| ≤ (a/2πν)e^{−ad}(κ₀ + κ₁). Hess(e^{az₁}K₀) has norm ≤ e^{az₁}[a²(2K₀ + 2K₁) + aK₁/r], using ∇²K₀(ar) with eigenvalues a²K₀ + aK₁/r and −aK₁/r.
- Bessel facts: K₀ ≤ K_{1/2} = √(π/2x)e^{−x}; K₁ ≤ K_{3/2} = √(π/2x)e^{−x}(1 + 1/x); xK₁(x) ≤ 1 (all x > 0).
- w = W⁻² = 1/((1+|y|)(1+|y|−y₁)) ≤ min(½, 1/|z|), because |y| ≥ max(1, |z|−1).
- ∫₀^{2π}e^{−ar(1−cos α)}dα = 2πe^{−ar}I₀(ar) =: 2πj(r), which is decreasing in r.

## Lemma B (modulus of f). PROVED
For ξ, ξ′ on r = 1 with chord d = |ξ − ξ′| ≤ s:
  |f(ξ) − f(ξ′)| ≤ d·sup|u_wp| + G∫|H(ξ−y) − H(ξ′−y)|w dy.
- First term: sup|u_wp| ≤ Fb·G, with Fb = 2.1223 (cuw_arb.wallF, R = 300, nb 32, lev 1, arb, 13 s).
- Near region |z| < 2d: ≤ ∫_{|z|<3d}|H| ≤ 3d + 3d e^{3ad} + (a + 1/ν)√(π/2a)(2/3)(3d)^{3/2}.
- Middle region 2d ≤ |z| ≤ ρ: the segment stays at radius ≥ |z|/2 and e^{−ad′} ≤ 1, giving ≤ 4πC₂ d log(ρ/2d), with C₂ = sup_{s≤ρ+d₁} s²|∇H| in closed form (C₂ = 40.0 at ρ = 0.03).
- Far region |z| ≥ ρ: radial factors at r/2, the wake shift d′ ≥ d_z − 2d gives the factor e^{2ad₁}, and the angular integral is exact. This gives ≤ d·C_far (arb, geometric left/right-endpoint sum to R+1 = 301).
- The resulting bound is increasing in s on (0, d₁ = 2δ], because d₁ < ρ/(2e) (asserted in the script).

## Result
| δ | ρ | Hb | A |
|---|---|---|---|
| 0.005 | 0.1 | 11.70 | 11.89 |
| 0.003 | 0.05 | 10.32 | 10.54 |
| **0.002** | **0.03** | **10.26** | **10.47** |
Strip total ≤ max_strip_wp 5.11 + W_max(1.01)·A = 5.11 + 2.464·10.48 = **30.9 ≤ 85**. This replaces A_IND = 2.72. **C_U^W(300) ≤ 85 now holds on the whole domain 1 ≤ r ≤ 300.**
The slack against 2.72 is about 4×. It comes from the Fb box bound (2.12 vs 1.38), w ≤ ½, and the e^{2ad₁} wake shift; none of it is needed.
