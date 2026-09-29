# mid-cylcorr-cap (prefix mid_cylcorrcap_): Lemma B and Lemma H under the Ŵ cap
Pure math. The only evaluation is mid_cylcorrcap_consts.py (<2 s mpmath: closed forms plus one 1-D quadrature). No MORNING_RUNS entry.
Notation as in mid_cylcorr_LEMMA.md (ν=0.04, a=12.5, ℓ=2, d=r−x₁). Caps: hard Ŵ_c² = (1+r)(1+min(d,h)); smooth Ŵ_h² = (1+r)(1+h tanh(d/h)) (ASM_WNORM). h = 1. Ŵ_h ≤ Ŵ_c ≤ W.
Capped trace: T̂ := sup_θ Ŵ(R,θ)|v(R,θ)|.

## 1. Capped S₀ barrier [PROVED]
(c) S_c := (1+min(d,h))^{-1/2} = min(S₀, (1+h)^{-1/2}). This is a minimum of two L-supersolutions (LS₀>0 by Lemma S₀, and L const = 0). So it is a continuous supersolution, and comparison holds for it. Argument: at an interior positive max x₀ of v−T̂S_c, with S_c(x₀)=S_i(x₀), the point x₀ is a local max of v−T̂S_i, and L(v−T̂S_i) ≤ 0. The strong maximum principle then makes v−T̂S_i locally constant, and a connectedness argument brings the max to ∂ or to ∞, where it is ≤ 0. [standard; viscosity comparison, CITED]
(h) S_h := (1+s(d))^{-1/2}, s = h tanh(d/h), is a classical supersolution. With f(d) = (1+s)^{-1/2} and h = 1, r·Lf = −f'(d+ν) − 2νd f'' = sech²(d)(1+s)^{-5/2}[½(d+ν)(1+t) + νd·s''(1+s)/sech² − (3/2)νd sech²d]. Here t = tanh d and s''/sech² = −2t. So the bracket is ≥ d[½(1+t) − 0.08t(1+t) − 0.06] + ½ν(1+t) > 0, because ½(1+t) − 0.08t(1+t) ≥ 0.5 > 0.06 for t∈[0,1).
On r=R, (1+R)^{-1/2}S_• = 1/Ŵ_• exactly. Hence **barrier (i) gives Ŵ|v| ≤ T̂·f₀(ρ), f₀ = √((1+ρ)/(1+R)): UNCHANGED.**

## 2. Capped single layer: Q̂ [PROVED]
Take c(φ) = κ⁻¹ sup_{|ψ−φ|≤ℓ/R} Ŵ(Re(ψ))⁻¹.
- Lower bound at x_b: the proof is identical (it uses only Φ and c ≥ κ⁻¹Ŵ⁻¹ on the window). **κ is UNCHANGED.**
- Upper bound: Ŵ(x) = √(1+ρ)√(1+ŝ(d(x))) ≤ √(1+ρ)√(1+d(x)), so the far-field step and the constant K₀ are UNCHANGED. The only change is in the angular weight:
  Q̂ = ∫ R(1+ŝ(D(φ)))^{-1/2} dφ,  D(φ) = R(1−cos(|φ|−ℓ/R)₊).
  Closed-form bound: with β = arccos(1−h/R), the integrand is ≤ R on |φ| ≤ ℓ/R+β and ≤ R(1+ŝ(h))^{-1/2} elsewhere. So
  Q̂ ≤ 2ℓ + 2Rβ + (2πR − 2ℓ − 2Rβ)/√(1+ŝ(h)),  with ŝ(h) = h (hard cap) or h tanh 1 (smooth cap).
- The crossing is unchanged in form: t*² = (K₀Q̂)²(t*+R²), Ĉ_B = √((1+R+t*)/(1+R)).
Mechanism: the uncapped Q grows like √R·log R, because (1+D)^{-1/2} decays upstream. The capped Q̂ is ~ 2πR/√(1+h), so Ĉ_B ~ K₀·2π√R/√2 ≈ 6.3√R. **Lemma B's constant is NOT unchanged: it roughly doubles at R=25 and becomes √R-growing.**

| R | Q (W) | Q̂_c analytic (quad) | Ĉ_B hard cap, analytic (quad) | Q̂_h analytic (quad) | Ĉ_B smooth cap, analytic (quad) | C_B (W) |
|---|---|---|---|---|---|---|
| 25 | 62.96 | 116.40 (114.71) | **32.63** (32.17) | 122.83 (114.98) | **34.39** (32.24) | 18.10 |
| 50 | 98.19 | 229.18 (226.80) | 45.84 (45.37) | 242.63 (227.18) | 48.47 (45.45) | 20.53 |
| 100 | 152.6 | 453.75 (450.39) | 64.47 (64.00) | 481.36 (450.92) | 68.31 (64.08) | 23.31 |
| 200 | 235.8 | 901.47 (896.72) | 90.78 (90.32) | 957.65 (897.47) | 96.31 (90.39) | 26.59 |
The analytic columns are the proved constants. The quad columns are float quadratures of the same Q̂ integral, for information only. ESTIMATED: the barrier floor K₀Q̂/√(1+R) is 31.8 at R=25, so this method cannot go much lower.

## 3. Lemma H under the cap [PROVED]: C_H UNCHANGED
Ŵ ≤ W gives sup_{r≥R} Ŵ|ω_α| ≤ C_H‖α‖_{ℓ¹} with C_H = √(1+R)/(1−1/(8aR)), which is 5.1011 at R=25. The constant cannot be improved: the choice α = e₀ at x = (R,0) (wake axis, d=0, Ŵ=W) gives Ŵ|ω_α| = √(1+R)·1 = 5.0990. So the capped sharp constant lies in [5.0990, 5.1011]. The α-coordinates and ℓ¹ norm carry no weight and are unchanged. The same holds at every R, e.g. 14.178 at R=200.

## 4. Consequences / honesty
- Capped Theorem C (Dirichlet fallback): e_Ŵ(ω) ≤ (1+Ĉ_B)[whole-plane Ŵ-output terms] + Ĉ_B T̂. The whole-plane terms are finite only under the R1 mix (W² data rows, Ŵ output; ASM_K0CAP §3), where they transfer unchanged. Under all-Ŵ data they are infinite (K0CAP §2), and that is independent of this item.
- The α route (recommended) is unaffected by the cap: C_H = 5.10 at R=25.
- VERIFIED: the algebra in §1–3, and the constants via the script (floats; margins large, not interval arithmetic). CITED: comparison principle for min of supersolutions, plus the citations of the parent lemma. OPEN (inherited): gradient output rows, k≠0 Lemma H.
