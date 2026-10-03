# 360: Sign of Theorem A's k = 0 deficit coupling. Verdict: s = −1 (physical) is CORRECT, so G_LN = 1.356 at R₀ 200 (1.288 at R₀ 300), P_max = 5.5. The s = +1 branch (G 1.84 for LN, 2.34 crude) is not the physical one and was only a sign-agnostic check.

Script: `sign360.py` (sympy, about 2 s). No file outside a360 was edited.

## 1. First principles
- Mean wake: the linearised x-marching (Oseen/boundary-layer) equation ∂ₓu_D = ν∂²_y u_D has the self-similar solution u_D = ε G(η), with ε = ε₀x^{−½}, G = e^{−η²/4}, η = y/√(νx) and ε₀ = D/(2√(πν)).
- ε₀ > 0 exactly when the momentum deficit D is positive, which is the case for drag. The total streamwise velocity is therefore **U = 1 − u_D**. That is s = −1 in 356's notation U = 1 + s·u_D.
- The cross-flow follows from continuity: v_D = −∫₀^y ∂ₓu_D, using the same sign s.

## 2. Symbolic check (sympy, `sign360.py`)
With ω = φ(η, τ)/(√ν x) and τ = ln x, the computation gives

  (s u_D ∂ₓ + s v_D ∂_y)ω · √ν x² = **s ε G (φ_τ − φ)**.

- The ±(η/2)Gφ_η terms cancel identically, which reproduces 356 §1.
- The equation becomes (1 + sεG)φ_τ = Lφ + sεGφ + …, and for s = −1 that is (1 − εG)φ_τ = Lφ − εGφ.

## 3. Cross-checks
- **A_ROUND4 (l. 10).** The equation (∂_τ − L)f = εMf with M = −Gf + G∂_τf − G′∫₀^η ∂_τf is term-for-term the s = −1 form: −εGf on the right-hand side, +εG∂_τf (equivalently (1 − εG)∂_τ on the left), and the v-term with opposite sign to the G term.
  - With s = +1 every one of these signs would flip.
- **A_ROUND4 (l. 2704), the flux sign (1 − ḡε)∂ₓ.** This is "slower convection" in the deficit, the same s = −1.
- **270/272.** The loop uses q_e = 1 − εT̃.
  - agrp_unified.py l. 83 has `q = 1-ep*Tf` in `n0t = G/(√g q)`.
  - That is the same reduced convective factor, with s = −1 at the norm level.
- **Code operator.** In thma356.py `build(..., s=-1)`, A = I − ε(G + K) and the right-hand side is L − εN. This matches §2 and A_ROUND4's M. The s = −1 row in thma356.log is therefore the physical one.

## 4. Status
- The sign is **PROVED** (derivation plus sympy identity).
- The physical numbers stand: G_LN = 1.356, Z₁ = 0.0875, P_max = 5.5.
- 356 item 4 is closed. Items 1–3 of 356 are unchanged.
