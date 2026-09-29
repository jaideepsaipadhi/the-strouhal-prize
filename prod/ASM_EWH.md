# ASM_EWH: k=0 e-row under R1, sup W|ω₀| plus a Hölder seminorm in W (item asm-erow-W-holder, prefix asm_ewh_)
This is pure mathematics. The only computation was a check of under 2 s (Bessel monotonicity and constant arithmetic, scipy one-liner, run inline). No MORNING_RUNS entry.

## 0. Restated e-row (R1)
  e := sup W|ω₀| + θ_H [Wω₀]_α,   where [F]_α = sup_{0<|x−x'|≤1} |F(x)−F(x')|/|x−x'|^α (weight inside the difference).
  Data: g := sup W²|G| with g₀ = ∇·G, so ω₀ = ∇Φ * G (ONE derivative on Φ).
  W = ((1+r)(1+s))^{1/2} with s = r − x₁, extended by the same formula to all of R². There |∇log W| ≤ ½(1/(1+r)+2/(1+s)) ≤ 3/2, so W(y)/W(x) ≤ e^{1.5|x−y|} along straight segments. There is no detour around the cylinder, so no π/2 factor.
  CORRECTION to the asm-om0-holder referee note: it writes ω₀ = ∂_i∂_jΦ * G_j. That is a Calderón–Zygmund operator, which maps L^∞ only to BMO, not to log-Lipschitz. The correct representation is ω₀ = ∂_jΦ * G_j, and the kernel K = ∇Φ has |K| ≲ 1/|z| and |∇K| ≲ 1/|z|². The splitting in the note is correct once it is applied to this K.

## 1. Kernel facts (Oseen, λ = 1/(2ν) = Re/2 = 25). Φ = −(1/2π)e^{λx₁}K₀(λ|x|)
  (K1) |∇Φ(z)| ≤ Env(z) := (λ/2π)e^{λz₁}(K₀+K₁)(λ|z|).
  (K2) |∇²Φ(z)| ≤ λ(2+2/t)·Env(z), with t = λ|z|. This uses K₂ = K₀ + (2/t)K₁ and K₀ ≤ K₁.
  (K3) t e^t K₁(t) and √t e^t K₀(t) are increasing. This is classical and was checked on a grid over [1e-6, 316]. Hence, if t' ≥ t/2 and t' ≥ t − λh, then (K₀+K₁)(t') ≤ 2e^{λh}(K₀+K₁)(t). So for |ξ−x| ≤ h and |x−y| ≥ 2h: Env(ξ−y) ≤ 2e^{2λh}Env(x−y).
  (K4) t e^t(K₀+K₁)(t) ≤ 2.781 for t ≤ 1 and ≤ 4.513 for t ≤ 3. So Env(z) ≤ 0.4426/|z| for |z| ≤ 1/λ, and ≤ 0.718/|z| for |z| ≤ 3/λ.
  Input E_env := sup_x W(x) ∫ Env(x−y) W(y)^{-2} dy. This is the sup-row integral with |cosθ|K₀+K₁ replaced by K₀+K₁. It satisfies sup W|ω₀| ≤ E g with E ≤ E_env.

## 2. Theorem (whole-plane kernel) [PROVED modulo the input E_env]
Let h = |x−x'| ≤ h₀ := 1/(2λ). Split y into three regions: near (|x−y| < 2h), middle (2h ≤ |x−y| < 1/λ) and far (|x−y| ≥ 1/λ). Freeze W on the local ball: W(x)|G(y)| ≤ e^{1.5|x−y|}g/W(y) ≤ e^{1.5|x−y|}g.
  near:    both kernels, (K4): 0.718·2π·(2h+3h)·e^{4.5h} ≤ 24.7 h.
  middle:  mean value and (K2),(K3): h·(6/|z|)·2e·(0.4426/|z|)·e^{1.5/λ}, integrated: ≤ 96.4 h log(1/(2λh)).
  far:     (K2) at ξ with t' ≥ λ|x−y|/2 ≥ 1/2, so λ(2+2/t') ≤ 6λ; with (K3) the coefficient is ≤ 6λ·2e, weight NOT frozen, integral ≤ E_env: ≤ 12eλ E_env h.
  weight:  |W(x)−W(x')||ω₀(x')| ≤ 1.5e^{1.5h} h · E g ≤ 1.546 E h g.
  For h > h₀ (the far field goes to the sup row, so no e^{2a}): the quotient is ≤ 2E g/h₀^α = 2E(2λ)^α g.
Maximising h^{1−α}log(1/(2λh)) gives (2λ)^{α−1}/(e(1−α)). Hence
  **[Wω₀]_α ≤ C_α g,  C_α = max{ (2λ)^{α−1}[24.7 + 96.4/(e(1−α)) + 12eλE_env + 1.546E],  2E(2λ)^α }.**
There is no 1/α (small h is handled by the log and large h by the sup), and the blow-up is 1/(1−α) as α → 1.
Numbers (λ = 25):
  α = 1/4: C ≤ 3.83 + 43.4 E_env + 0.83E  (or 5.32E)
  α = 1/2: C ≤ 13.5 + 115.3 E_env + 0.22E  (or 14.1E)
  α = 3/4: C ≤ 62.6 + 306.7 E_env + 0.58E  (or 37.6E)
With E_env ≈ 2×3.2e3 (the rigorous sup-row C_I bound, line 410 of the log; the factor 2 for K₀+K₁ is NOT verified), C_{1/2} ≈ 7.4e5. That is harmless in e once θ_H ≲ 1/C_α·(margin), but it enters ‖A‖ through θ_H. Recommendation: α = 1/4.

## 3. Status
PROVED: the restated e-row in W; the corrected kernel order; (K2)–(K4); the explicit C_α formula above.
INPUT/NOT VERIFIED: the value of E_env. Its finiteness follows by the same parabolic-slicing proof as C_I, since Env and |∇Φ| have the same envelope, but it has not been redone for K₀+K₁.
OPEN: (a) the exterior domain. Near r = 1 the exterior Green function (the ω|_Γ=0 / DtN problem) adds a boundary-Schauder term, so the whole-plane argument does not cover |x|−1 < 2h. (b) The θ_H trade-off against ‖A‖.
