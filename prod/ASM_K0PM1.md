# ASM_K0PM1 — joint k ∈ {0, ±1} exterior coupling, and finiteness of E_n0 (asm_k0pm1_, round 1, awaiting referee)
Pure math. The only computation was a <1 s evaluation of the closed-form constants below (inline python, not saved; floating point).
No MORNING_RUNS entry. Notation as in ASM_N57V / ASM_K0CYL: ν = 1/25, a = 12.5, W² = (1+r)(1+d), d = r − y₁,
Y₀ = sup W²|g| (UNCAPPED, as adopted by asm-r1-adopt/R1), Φ the Oseen kernel of L = ∂₁ − νΔ.

## 1. Theorem V (unweighted k=0 velocity bound) [PROVED, whole-plane kernel, R1 data]
If Lω = ∇·g in ℝ², u = ∇^⊥Δ⁻¹ω, and G := sup W²|g| < ∞, then
  sup_x |u(x)| ≤ C_v·G,   C_v := 0.8870·38.774 + 13.960 = **48.35**.
Proof. By N57V §1 (accepted exact Hessian identity), |u(x)| ≤ ∫ [ (1/2π + 0.7278)/|x−y| + Φ(x−y) ] |g(y)| dy
(the first two Hessian entries are bounded by 0.1592/|z| and νC_Φ/(2π)·… = 0.7278/|z|, and diag(0,Φ) enters with Φ itself).
(a) Potential part. Hardy–Littlewood rearrangement: sup_x ∫|x−y|⁻¹f(y)dy ≤ 2π∫₀^∞ f*(ρ)dρ = 2√π∫₀¹√μ(t)dt, f = W⁻² ≤ 1,
μ(t) = |{W⁻² > t}|. With s = 1/t: the set needs r < s and d < s/(1+r); d ≥ 2rθ²/π² gives angular measure
≤ π√(2s)/√(r(1+r)), so μ ≤ ∫₀^s min(2πr, π√(2s))dr ≤ πs/2 + π√2 s^{3/2}. Then ∫₀¹√μ ≤ 4√(π√2) + 2√(π/2) = 10.938,
so the integral is ≤ 38.774, times 0.8870 = 34.39.
(b) Φ part. Exact slice mass: ∫Φ(s, z₂)dz₂ = 1 (s > 0), e^{s/ν} (s < 0) (integrate LΦ = δ in z₂). Also Φ(s,·) ≤ 1.4105 s^{−1/2}
(N57V), and for y₁ > 0: (1+r)(1+d) ≥ (1+y₁) + y₂²/2, so ∫W⁻²dy₂ ≤ π√2/√(1+y₁). For x₁ > 0 split y₁:
  y₁ < 0: mass 1 × sup_{y₂}W⁻² ≤ 1/((1+|y₁|)(1+2|y₁|)) → ln 2;  y₁ > x₁: ≤ ν;
  0 < y₁ < x₁/2: 1.4105·π√2·(x₁/2)^{−1/2}·2(x₁/2)^{1/2} = 12.53;  x₁/2 < y₁ < x₁: ∫dy₁/(1+y₁) ≤ ln 2.
Total ≤ 13.96; the case x₁ ≤ 0 gives ≤ ln 2 + ν. ∎
Remarks. (i) This is the V-b bound of N57V §4, now with a constant. (ii) It REQUIRES R1: under capped Ŵ_h² data it is false
(ASM_K0CX2 (c), log divergence), consistent with (a) where the upstream decay (1+r)⁻² of W⁻² is what makes μ ~ t^{−3/2}.
(iii) Restricting data to E = {r > R} only lowers the bound.

## 2. Finiteness of E_n0 (0 → ±1) [PROVED modulo items marked]
Eₙ₀h₀ = v̄₁ω₀ + v₀ω̄₁ (flux form, into the k = ±1 row). Add to X₀ the component a₀^∞ := sup_{r>R}|v₀| (unweighted).
- It is DELIVERABLE: exterior v₀ = BS(T(1_E g)) + BS(interior ω₀) + BS(h). The first is ≤ C_v·Y₀ (Thm V). The second:
  sup_{|x|≥R} ∫_{B_R}|ω₀|/(2π|x−y|) ≤ R·sup_{B_R}|ω₀| (since ∫_{B_R}dy/|x−y| ≤ 2πR), i.e. v₀ "taken from the interior solve".
  The third (velocity of the Lemma-C trace correction h) is MISSING: comparison |h| ≤ Mψ is pointwise only, and
  BS of a W⁻¹-decaying field is not bounded (Φ*|z|⁻¹ diverges logarithmically). Needs a layer representation of h.
- Then ‖v₀ω̄₁‖_{Y₁,sup} ≤ a₀^∞·b̄₁, b̄₁ := sup_{r>R} w_{Y₁}|ω̄₁| (w_{Y₁} = W² in K0CYL, Ŵ³V in R-b). b̄₁ is a property of x̄;
  finite if the exterior ω̄₁ of x̄ is built with Oseen decay e^{−β₁r}, β₁ ≈ νΩ² (ASM_DTNOMD). ESTIMATE of the size: the
  polynomial weight costs up to max x^{3/2}e^{−c₁x} ≈ 9.6e2 × the amplitude of ω̄₁ at r = R (W³ case).
- So ‖Eₙ₀‖ ≤ max(a₁, b̄₁) on X₀ ⊕ a₀^∞, FINITE. The Hölder part of Y₁ (C^α, R-b) needs [v₀]_{C^α}: log-Lipschitz from the
  same kernel, constant MISSING (same mechanism as the open e-Hölder item).
- Caveat (not this item): a₀^∞ does not repair the j=0 k=0 Lip monomial W²|ω₀u₀| (N57V §4 V-b, RBWB); that stays with u0-split2.

## 3. Joint k ∈ {0, ±1}: choice between (i) enlarging the certified block and (ii) k=0 DtN rows
Fact A [PROVED, algebra]. For the 2×2 exterior block [[E₀₀,E₀ₙ],[Eₙ₀,Eₙₙ]], the Schur/Neumann quantity
θ₀ₙ = e₀‖E₀ₙ‖·eₙ‖Eₙ₀‖ is invariant under every diagonal rescaling of the X/Y components (s₀, sₙ cancel in the product).
So no choice of weights can fix a Schur failure. A "joint" solve needs a non-diagonal preconditioner, i.e. the
0↔±1 coupling must be inverted by the certified (numerical) part.
Fact B [PROVED given accepted constants]. Option (i) does not converge in R. From K0CYL: e₀‖E₀ₙ‖ = 4C_ΦC_tot(1+C_D)a₁/(1+R) and
C_D ≤ 283.6√R (Lemma C, √R growth), so e₀‖E₀ₙ‖ ≲ 1.4e6·a₁(R)/√R, while eₙ‖Eₙ₀‖ ≥ eₙ·a₁-type has no R gain.
θ₀ₙ < 1 needs √R ≳ 1.4e6·a₁·eₙ·max(a₁,b̄₁): with the available bounds this is far beyond any certifiable R.
(Only as a statement about available bounds, per the referee's rewording in K0CYL.)
DECISION: (ii). Put the k=0 exterior into DtN rows, so the ω₀ trace on Γ is an interior unknown solved together with the
k = ±1 DtN rows inside the certified interior inverse (the numerical inverse then contains the 0↔±1 coupling exactly,
with no Neumann series). Outside Γ only the e₁-Oseen parts remain, block-diagonal in k; what is left of the 0↔±1
coupling in r > R is the background-coefficient part, bounded by §2 (E_n0) and ASM_K0N §5 (E_0n, gain 2a₁/(1+R)).
This residual enters Z₁ as η₀ₙ = ‖A‖·(‖E₀ₙ‖ + ‖Eₙ₀‖) additively, NOT as a product with e₀·C_D.
MISSING for (ii): (1) the inhomogeneous k=0 DtN row (trace and normal derivative of T(1_E g) feed the interior BC) with an
explicit constant; (2) the K0CYL caveat 2 compatibility check (circulation, ψ₀ constant on Γ) for the k=0 DtN row;
(3) a bound on η₀ₙ: it is ≤ ‖A‖·(2a₁/(1+R) + max(a₁,b̄₁)), and whether that is < 1 depends on a₁, b̄₁ at R, which are
x̄-data (forward team). ESTIMATE: not small unless b̄₁ is small, since ω̄₁ at r = R is O(ε·e^{−β₁R}).

## Status
| piece | status |
|---|---|
| Thm V: sup|u₀| ≤ 48.35·sup W²|g| (whole plane, R1) | PROVED |
| interior-source part of v₀ in r>R: ≤ R·sup_{B_R}|ω₀| | PROVED |
| velocity of trace correction h | MISSING |
| ‖E_n0‖ finite on X₀ ⊕ a₀^∞ (sup part) | PROVED given b̄₁ < ∞; C^α part MISSING |
| θ invariant under diagonal rescaling; option (i) fails with available bounds | PROVED (about bounds) |
| option (ii) k=0 DtN rows: adopted design; constants (1)-(3) | MISSING |
