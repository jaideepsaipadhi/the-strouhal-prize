# asm-T-analytic — rigorous upper bounds for ‖T‖_H and C_T (closes A_GROUP_PROOF R2-2 / ledger M1, modulo 1-D quadrature)
Setting (A_GROUP_PROOF repair of A2): H = L²(e^{η²/4}dη), G = e^{−η²/4}, Tg = Gg − G′Jg, Jg = ∫_{−∞}^η g,
−L̃ = −L + ½Π₀, D̃(f) = ⟨−L̃f,f⟩, C_T = ‖S T S⁻¹‖, S = (−L̃)^{1/2}. Orthonormal Hermite basis e_n ∝ ∂ⁿG:
‖e_n′‖² = (n+1)/2, D̃(e_n) = max(n,1)/2, Π₀ = projection on e₀, and ∫g = ⟨g,G⟩_H, so ker(∫) = span{e_n : n ≥ 1} =: H⊥.

## Lemma 1 (exact structure of T on H⊥)
For g ∈ H⊥, Tg = G²(Jg/G)′ (since (Jg/G)′ = (Gg − G′Jg)/G²). In the μ = G dη picture (g = Gp, p = Σc_n h_n, h_n orthonormal
Hermite polynomials of L²(μ), ∂h_n = √(n/2)h_{n−1}, a† = −(∂ − η/2), a†h_n = √((n+1)/2)h_{n+1}): p = −a†(Jg/G), hence
  **T e_n = −√(1 − 1/n) · G·e_{n−2}  (n ≥ 1),  so T|_{H⊥} = −M_G ∘ S,  S e_n = √(1−1/n) e_{n−2}.**
Checks: T e₁ = T(G′) = GG′ − G′G = 0; T G″ = GG″ − G′² = −½G² (both by hand). ‖S‖ ≤ 1, ‖M_G‖ ≤ sup G = 1 ⇒ ‖T|_{H⊥}‖ ≤ 1.
(The Galerkin "tail mass" of R2-2 is exactly the M_G part: G·e_m is not a finite Hermite sum. It is bounded here without truncation.)

## Theorem 1: 1.99987 ≤ ‖T‖_H ≤ 2.00821
Write g = c₀e₀ + g⊥, v := Te₀. Then ‖Tg‖² ≤ ‖g⊥‖² + 2|c₀| b ‖g⊥‖ + c₀² t², with
- t² = ‖v‖² = **2π/3 + √3 = 3.826446** (closed form matched to 25 digits);
- b = ‖P⊥T*v‖, b² = ‖T*v‖² − t⁴ = 0.626110, T*h = Gh + G∫_η^∞ (s/2)h(s)ds (H-adjoint, derived by Fubini).
So ‖T‖² ≤ λ_max[[1,b],[b,t²]] = 4.03289, ‖T‖ ≤ 2.00821. (Lower bound: Galerkin compression, referee 2.) ‖T‖ = 2 exactly is NOT proved; it is not needed.
Robustness: doubling b² still gives ‖T‖ ≤ 2.053.

## Theorem 2: C_T ≤ 2.0412
D̃ is diagonal in e_n, so D̃(g) = c₀²/2 + D̃(g⊥), and D̃(Tg) = c₀²D̃(v) + 2c₀⟨v,Tg⊥⟩_D̃ + D̃(Tg⊥).
(a) D̃(v) = ‖v′‖² − ½‖v‖² + ½‖Π₀v‖² = **1 + π/3 = 2.047198** (closed form matched to 25 digits; = ⟨−L̃v,v⟩ checked independently).
(b) α := sup D̃(Tg⊥)/D̃(g⊥) ≤ 1.17676. Proof: Tg⊥ = G·q, q = −Sg⊥. D̃(f) ≤ ‖f′‖² and ‖(Gq)′‖ ≤ ‖q′‖ + (2e)^{−1/2}‖q‖, so
  D̃(Gq) ≤ (1+s)‖q′‖² + (1+1/s)(2e)^{−1}‖q‖². Mode by mode against D̃(g⊥) = Σ c_n² n/2:
  ratio_n = (1+s)(n−1)²/n² + (1+1/s)(n−1)/(e n²); s = 0.17 gives sup_n ≤ 1.17676 (n < 4000 enumerated; n ≥ 4000 ≤ 1.1706 analytically).
(c) cross term: ⟨v,Gq⟩_D̃ = −⟨S*y, g⊥⟩_H with y = G(−L̃)v; |·| ≤ ‖N̂^{−1/2}S*y‖·D̃(g⊥)^{1/2} and
  ‖N̂^{−1/2}S*y‖² = Σ y_m² · 2(m+1)/(m+2)² ≤ ½‖y‖², so β = ‖y‖/√2 = 0.328055.
With c̃ = |c₀|/√2: C_T² ≤ λ_max[[2D̃(v), √2β],[√2β, α]] = 4.16639, **C_T ≤ 2.04118** (Galerkin lower value 2.0353: gap 0.3%).
Robustness: β doubled ⇒ C_T ≤ 2.09; α = 1.5 ⇒ C_T ≤ 2.09. Both stay under the provisional 2.1.

## Consequences (A2 energy estimate, formulas of A_GROUP_PROOF unchanged)
A = D/√(4πν) = 2.06538. Threshold ε₀C_T < ½ ⇔ **R₀ > (2AC_T)² = 71.09** (was 75.2 under the C_T ≤ 2.1 margin; 70.7 under the non-rigorous Galerkin value).
Γ(R₀) = exp(2Ac₂/√R₀)(1+ε₀‖T‖)/(1−ε₀‖T‖), c₂ = (‖T‖/2+1)/(1−ε₀‖T‖), with ‖T‖ ≤ 2.0083, C_T ≤ 2.0412:
| R₀ | ε₀ | ε₀C_T | κ₁ | Γ |
|---|---|---|---|---|
| 75 | 0.2385 | 0.487 | 0.949 | 17.8 |
| 100 | 0.2065 | 0.422 | 0.729 | 9.95 |
| 200 | 0.1460 | 0.298 | 0.425 | **4.19** |
| 400 | 0.1033 | 0.211 | 0.267 | 2.57 |
(Γ(200) = 4.2, the same as the accepted value.)

## Status
- PROVED analytically: Lemma 1 (the shift structure), the 2×2 reduction for ‖T‖ and C_T, the per-mode α bound, and the cross-term weight ≤ ½.
- VERIFIED NUMERICALLY, NOT interval: the five 1-D Gaussian/erf integrals t², D̃(v), b², β, and the α enumeration. mpmath is at 25 digits. Two of them match closed forms (2π/3+√3, 1+π/3) to 25 digits. Every margin is at least 100% of the quantity, so the quadrature error is irrelevant in practice. For formal rigor: prove the two closed forms symbolically and evaluate b², β with interval quadrature. That is optional, and no MORNING_RUNS entry is proposed.
- Script: asm_T_bounds.py (~20 s).
- NOT addressed here (other items): the V′ boundary condition, the forcing constant, ε_ell, s, C_tr, Φ_nl.
