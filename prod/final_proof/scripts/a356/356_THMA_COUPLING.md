# 356: Theorem A's k = 0 ε-deficit coupling as an operator on L²_w(odd), bounded by an energy/log-norm argument. G_LN = 1.36 (physical sign), 2.34 (sign-agnostic worst). Z₁ = 0.0875 (worst case 0.094) against a budget of 0.1327. Room P·G ≤ 7.44, so P_max = 5.5 (physical) or 3.2 (worst). Status **REDUCED** (float, grid-converged: IND).

Script: `thma356.py [R0]`, run from `scripts/`, about 25 s. Logs: `thma356.log` (R₀ 200) and `thma356_r300.log`. No file outside a356 was edited.

## 0. Correction to 354 (H2)
- 354 took μ = ‖M‖ = 1.625e-2 from 221.
- That number is the **k = 1 street** coupling u_k·∇Ω̄, the operator M(x) of 221 §1.2. It is **not** Theorem A's k = 0 operator.
- In Theorem A's own normalisation the coupling is O(1). Its pieces are ‖N‖ = 1.22, ‖K‖ = 1.55 and ‖R‖ = 1.2–1.4, all multiplied by ε(τ) = ε₀e^{−τ/2}, with ε₀ = D/(2√(πνR₀)) = 0.167 (D 1.47, R₀ 200).
- 354's G = 1.006 was therefore too optimistic. The plain Duhamel–Gronwall of 354 also does not apply as written: the coupling contains εG∂_τ (an unbounded relative perturbation) and a v-term with φ_τ inside. Section 2 below replaces it.

## 1. The operator, derived exactly from 254's group-A form (φ = ν^½xω, ε = epsc/√x)
- Deficit data: u_D = εG with G = e^{−η²/4}, and φ_D = epsc·φ̂_D with φ̂_D = ηG/2.
- Readouts:
  - f := Fφ = ∫_η^∞φ, which gives u_φ = f/√x;
  - J := ∫₀^η;
  - continuity gives v_φ = −√ν x⁻¹·J(F φ_τ − f/2 − ηf′/2).
- The advection terms in similarity form:
  - u_D∂ₓω + v_D∂_yω = εG(φ_τ − φ). The ∓(η/2)Gφ_η terms cancel exactly.
  - u_φ∂ₓω_D = εc₁f, with c₁ = −φ̂_D − ηφ̂_D′/2.
  - v_φ∂_yω_D = ε[−φ̂_D′ηf/2 + Kφ_τ], with K := φ̂_D′·J·F.
- With base U = 1 − u_D (s = −1, which is 270's q_e = 1 − εT̃; s = +1 is kept as the sign-agnostic check), the equation is

  (I + sε(G + K))φ_τ = Lφ + sεNφ + P⊥f,  where N := G − c₁F + (φ̂_D′η/2)F.

  This is exact, with no ε² dropped. K acts on φ_τ, and K·L is bounded because J F L φ = −φ + ηf/2.
- Theorem A's coupling as an operator on X = L²_w(odd), hybrid weight w (e^{η²/4} for |η| ≤ 6, e⁹(|η|/6)^{6.92} beyond):

  **𝓡_s(ε) := s[N − ¼G − K𝓖_ε]**, where 𝓖_ε = (I + sε(G + K))⁻¹(L + sεN).

  The −¼G term comes from ∂_τε = −ε/2 in the energy.

## 2. Bound (replaces LN-1; PROVED as derivation)
Use the energy E = ⟨φ, (1 + sεG)φ⟩_w. Then

  ½E′ = Q_L(φ) + ε⟨φ, 𝓡φ⟩_w + ⟨φ, (I − sεK A⁻¹)P⊥f⟩_w.

Here Q_L is L's quadratic form, obtained by exact integration by parts in the hybrid weight:
- Q_L = −∫φ′²w + ∫qφ²w − ½g(6⁺)Σφ(±6)², with q = 1 for |η| < 6 and q = 1 − ½(p/2 + ½ + (p − p²)/η²) < 0 for |η| ≥ 6;
- the kink term is ≤ 0.

Let Λ(ε) := sup Rayleigh_w Sym(Q_L + ε𝓡) on odd functions. Then

  **N0(L_A⁻¹P⊥f) ≤ G_LN·∫‖f‖_w dτ,  with G_LN = (1 + ε₀c_S)(1 − ε₀)^{−½}·exp(∫₀^{ε₀}Λ⁺(e)·2de/(e(1 − e)))**,

where c_S := ‖K A⁻¹‖/ε (the source multiplier). The crude variant drops Q_L ≤ 0 and uses μ_R := sup Sym 𝓡.

**Q_L ≤ 0 on odd functions.** Numerically μ_L = +7e-4, which is the discretisation of the flux mode ηG at eigenvalue 0. This is (H1) with C_sg = 1, except for that FD residue.

## 3. Numbers (IND; n = 241/401/561, E = 12/14/16, converged to 3 digits)
| R₀ | sign | ‖R‖ | μ_R | Λ(ε₀) | c_S | **G_LN** | G crude | τ_eff (P = 1) | Z₁ (K1 n480) | P_max = 7.44/G |
|---|---|---|---|---|---|---|---|---|---|---|
| 200 | s = −1 (physical) | 1.40 | 0.158 | −0.052 (Λ < 0 for all ε) | 1.42 | **1.356** | 1.458 | 0.253 | **0.0875** | 5.5 |
| 200 | s = +1 (check) | 1.20 | 1.19 | +0.097 | 1.75 | 1.838 | 2.336 | 0.344–0.437 | 0.091–0.094 | 3.2–4.0 |
| 300 | s = −1 | | | <0 | | 1.288 | 1.363 | 0.241 | 0.087 | 5.8 |
| 300 | s = +1 | | | | | 1.628 | 1.968 | 0.30–0.37 | 0.089–0.092 | 3.8 |

How the Z₁ column is computed:
- τ_eff = 0.188·G/1.00567 (354's linear transfer).
- Z₁ = 0.0851 + 0.03645(τ_eff − 0.188), using 354's slope.

## 4. Status
- **PROVED (derivation):** the exact operator form (§1) and the energy bound (§2), including the derivative and φ_τ-in-v terms. 354's Gronwall form was inapplicable to those terms.
- **IND / REDUCED** (what remains for CLOSED):
  1. Arb enclosure of Λ(ε) ≤ 0 (s = −1) or of μ_R. This is a symmetric generalized eigenproblem on a Galerkin/FD space plus a discretisation remainder.
  2. The η > E truncation. Q_L is analytically dissipative there (q ≤ −0.41), and N, K are Gaussian-localised except for the constant ∫ηφ inside J F, so the tail error should be small, but it is not bounded here.
  3. The analytic Q_L ≤ 0 for the hybrid weight. Numerically it is 0 up to FD error.
  4. The s-sign confirmed symbolically against 195/270. If it is wrong, the worst case still passes.
- **Verdict:** item 2 of 354 is no longer the risk. G is 1.36–2.34 rather than 1.006, which uses 18–31 % of the ×7.4 room. **Z₁ = 0.0875 (worst 0.094) < 0.1327.**
- The phase factor P is still the decisive unknown (354 items 4–5). It must now satisfy P ≤ 5.5, or P ≤ 3.2 in the worst case.
