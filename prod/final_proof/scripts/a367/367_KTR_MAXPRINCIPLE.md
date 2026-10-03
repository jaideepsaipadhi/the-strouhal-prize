# 367 — Ring→line transfer of the k = 0 W-weighted vorticity row: factor ≤ 1 (weighted maximum principle). PROVED.

Setting (205 §1.1 geometry flag; ASM_WD3 norms): k = 0 exterior is the Oseen vorticity equation Lω := ∂ₓω − νΔω = 0 on
E = {r > R₀}, ω → 0 at infinity; uncapped weight W = √(1+s), s = r − x (so t ≤ R₀(√2−1) on the line x = R₀, t ≤ 2R₀ on the ring).

Lemma. φ = (1+s)^{-1/2} satisfies Lφ > 0 on ℝ²∖{0} for every ν < ½.
Proof. ∇s = (x/r − 1, y/r), |∇s|² = 2s/r, Δs = 1/r. So Lφ = φ′(x/r − 1) − ν(φ″|∇s|² + φ′Δs) = (1/r)[−sφ′ − 2νsφ″ − νφ′].
With φ′ = −½(1+s)^{-3/2}, φ″ = ¾(1+s)^{-5/2}: Lφ = (1+s)^{-5/2}/r · [½s² + (½ − ν)s + ½ν] > 0. ∎
(Scaled weight √(1+s/ℓ): same with ν/ℓ in place of ν; needs ν/ℓ ≤ ½.)

Corollary. Let M = sup_{r=R₀} W|ω|. Then v± = Mφ ∓ ω satisfy Lv± > 0 in E, v± ≥ 0 on r = R₀, and liminf v± ≥ 0 at infinity
(ω → 0; Oseen k = 0 vorticity is exponentially small outside the wake parabola and o(1) inside, where φ ≈ 1).
L has no zeroth-order term, so the weak minimum principle gives v± ≥ 0 in E. Hence
    sup_E W|ω| ≤ sup_{r=R₀} W|ω|,
in particular on the line x = R₀, |y| ≤ R₀. The ring→line step costs factor 1 in the uncapped T_W row, not 14.16.

Scope (honest): covers the T_W (uncapped W|ω₀|) row of K_tr's ring→line step. Not covered: the profile/flux rows S_f, S_φ, L_f, L_d
(η-integral rows; need their own transfer, likely via the same φ as a barrier for |ω| inside the integrals), the Biot–Savart velocity rows
(1.4417 T_W + 1.4669 L_d, 205 §4, already constants), and the interior part of K_tr (residual → ring trace, an orbit-side map).
Requires the exterior transfer be the uniform-stream Oseen operator (205 §1.1: "k = 0 exterior Oseen solve"); for a base-flow-dependent
operator the same proof needs ū·∇φ in place of ∂ₓφ (perturbation ≤ sup|ū − e₁|·|∇φ|, absorbed by the s/r term only for sup|ū−e₁| small).

## Addendum (same day): the other trace rows (A_ROUND4 l.1056–1060)
- S_f = √R₀·sup_line|τ_c|: constants are supersolutions ⇒ sup_line|ω| ≤ sup_ring|ω|. Factor 1. PROVED (same argument, φ ≡ 1).
- S_φ ∝ sup_line|∂_yω|: ∂ ω/∂y solves the same constant-coefficient Oseen equation ⇒ sup_line|∂_yω| ≤ sup_ring|∂_yω| (needs ω ∈ C¹ up to
  the ring; ring gradient is an orbit-side quantity). Factor 1. PROVED.
- L_f, L_d (L¹ along the line; they carry the x^{-1/2} wake decay used for x ≥ 2R₀): NO sup-barrier route.
  Barriers φ = r^{-a}(1+s)^{-b}: (∂ₓ − νΔ)φ/φ·R²(1+S)² = R·[(b−a)S² + (b − 2a − 2b²ν − bν)S + (bν − a)] + O(S³a, S², S, 1) (sup.py).
  Leading order admits a = ¼ with b ∈ [8.1, 19.7] and a ≤ ¼ generally, but NO b for a = ½ (the decay the L¹ rows encode); and any b ≳ 8
  makes the ring weight (1+s)^b ~ 600^8 upstream, useless for residual data. ⇒ L_f/L_d need an L¹ (flux/duality) transfer lemma:
  ∫_line|ω|dy ≤ C·∫_ring|ω|dσ via the exterior Oseen Poisson kernel's line mass (expected C ≈ 1; OPEN).
