# mid_ntx_EXTERIOR — r > R (DtN-continuation) part of 𝒞 : ℓ¹_ρ P → V' (item mid-nt-exterior-c, prefix mid_ntx_)
Pure mathematics. Only check: a 1 s closed-form evaluation of the constant below (inline). No MORNING_RUNS entry.
Directive (user, to all 15): hand over computation only when absolutely sure, with referee agreement, that the small
computation closes the gap. None is needed here.
Closes the caveat of MID_NORMTRANSFER §3 / MID_NTP §3 ("r > R continuation of p MISSING").

## 0. Object
Velocity form (MID_L1H §2, MID_NORMTRANSFER Thm C): for w ∈ V (div-free, H¹₀ on the whole exterior D),
⟨(𝒞p)_{k'}, w⟩ = −Σ_{j≠0,|j|≤K} ⟨u_{p,k'−j}⊗ū_j + ū_j⊗u_{p,k'−j}, ∇w⟩_{L²(D)}. Split D = D_R ∪ E, E = {r > R}.
Thm C bounds the D_R part. The E part is ĉ_E with ‖(𝒞p)_{k'}|_E‖₋₁ ≤ 2 Σ_j ‖ū_j‖_{∞,E} ‖u_{p,k'−j}‖_{L²(E)}.
The p harmonics are k₀−K ≤ |k| < k₀, so k ≠ 0. That means no D (drag) or Ω column, no log term, and no Rn source.

## 1. Two admissible bookkeepings (which one applies is a convention the assembly must fix)
(Cut) If the Schur split is done on T_R with Ũ = e₁ on E (D3_EXTERIOR; mid-coupling-divform S4, ACCEPTED), then ū_j ≡ 0 on E
  for j ≠ 0, and **ĉ_E = 0 exactly**. The r>R cross-cut terms then belong to Δ_R (η_ext, ASM_SCHUR §4 / ASM_ETACOUP), not to 𝒞.
  No new bound is needed, but η_ext must then include the P↔Q entries of Δ_R. Those entries use the same j ≠ 0 terms, so they
  must not be counted twice or dropped.
(Keep) If x̄_j (j ≠ 0, e.g. ±1 per MID_EXTPM1 lever c) is kept on E, then Theorem X below applies.

## 2. Theorem X (harmonic DtN continuation) [PROVED]
Hypothesis (H_ψ): on E, ψ_{p,k} is the decaying (bounded) harmonic extension of its trace f(θ) = ψ_{p,k}(R,θ). This is the
implemented ψ outer row (Laplace DtN, symbol |m|; MID_NTP (H), D3-q round 2). Then u_p = ∇^⊥ψ_p is curl-free on E, so the
velocity form is self-consistent there.
(a) Exact energy. ψ = Σ a_m (R/r)^{|m|}e^{imθ} gives ‖∇ψ‖²_{L²(E)} = 2π Σ_m |m||a_m|². (Direct integration: 2m²|a|²R^{2|m|}r^{−2|m|−2}·2πr.)
(b) Cauchy–Schwarz and Parseval: 2πΣ|m||a_m|² ≤ ‖f‖_{L²(dθ)}‖f_θ‖_{L²(dθ)}.
(c) Change to the computational angle at r = R: θ = φ − a sinφ, dθ = Th dφ, Th = 1 − a cosφ, a = 1 − δ_R, δ_R = ¼R^{−1/2}.
  ∫|f|²dθ = ∫|f|²Th dφ ≤ 2π sup|f|² (the mean of Th is 1). ∫|f_θ|²dθ = ∫|f_φ|²Th⁻¹dφ ≤ sup|f_φ|²·2π/√(δ_R(2−δ_R)).
(d) Trace from coefficients: T_n(1) = 1, so f = Σ_m(Σ_n ψ_{knm})e^{imφ}, sup|f| ≤ Σ|ψ_{knm}|, and sup|f_φ| ≤ Σ|m||ψ_{knm}|.
**‖u_{p,k}‖_{L²(E)} ≤ √(2π)·(δ_R(2−δ_R))^{−1/8}·(Σ|ψ_{knm}|)^{1/2}(Σ|m||ψ_{knm}|)^{1/2} ≤ C_E·ρ_t^{−|k|}‖ψ_p‖_{ℓ¹_ρ},**
C_E := √(2π M_ρ)·(δ_R(2−δ_R))^{−1/8}, where M_ρ = sup_{|m|≤M} |m|ρ_φ^{−|m|} (≤ M, and ≤ 1/(e lnρ_φ) if ρ_φ > 1).
Result (with the same ρ_t bookkeeping as Thm C):
**ĉ_E ≤ 2 A_u^E · ρ_t^{−(k₀−K)} · C_E,  A_u^E := Σ_{j≠0}‖ū_j‖_{∞,E}.**
(e) If ū_j is also continued harmonically (same row), then |ū_j| = |∇ψ̄_{j,h}| is subharmonic on E and tends to 0 at ∞
  (no m = 0 log term, since j ≠ 0). The maximum principle then gives A_u^E ≤ Σ_j sup_{r=R}|ū_j| ≤ A_u (the D_R input of Thm C). ∎
Numbers (numerical evaluation of the proved formula, ρ = 1): C_E = 20.0 (R=100, M=30), 23.1 (R=100, M=40), 16.4 (R=25, M=24).
Compare the interior Thm C constant 3.30N²+11.6M ≈ 5.6e3. **The exterior adds < 0.4 %: ĉ = ĉ_{D_R} + ĉ_E ≤ 2A_uρ_t^{−(k₀−K)}(3.30N²+11.6M+20.0)**
(R = 100, N = 40, M = 30, harmonic continuation of both p and x̄). It is R-free up to (δ_R)^{−1/8} ~ R^{1/16}.

## 3. Vortical continuation (if the ψ row is upgraded per the D3-q fix) [PROVED reduction; input MISSING]
If ψ_p on E instead solves Δψ = −ω_p with ω_p the exterior Oseen-resolvent continuation, write ψ = ψ_h + ψ_ω with ψ_ω = 0 at r = R.
Then ‖∇ψ_ω‖²_{L²(E)} = ∫ω ψ̄_ω ≤ ‖r ln(r/R) ω‖·‖ψ_ω/(r ln(r/R))‖. Log-Hardy (mid_k0x, constant 4, rescaled to R) gives
**‖∇ψ_ω‖_{L²(E)} ≤ 2‖r ln(r/R) ω_p‖_{L²(E)}**, so ĉ_E gains 2A_u^E·2‖r ln(r/R) ω_p‖ per unit ‖p‖_P.
MISSING: a bound of ‖r ln(r/R)ω_p‖_{L²(E)} by the ℓ¹ trace. Kato gives only |ω_p| ≤ sup_{r=R}|ω_p|: −νΔ|ω| + ∂₁|ω| ≤ 0 since Re(ikΩ) = 0.
That is not integrable. The modal route carries e^{R/2ν} (flag F1). Under the harmonic row this term is a row defect (Z / D3-q), not part of 𝒞.

## 4. Status
| Item | Status |
|---|---|
| (Cut) bookkeeping: ĉ_E = 0, the cross-cut r>R terms go to η_ext | PROVED (logic); assembly must pick the convention |
| Thm X: ĉ_E ≤ 2A_u^E ρ_t^{−(k₀−K)} C_E under (H_ψ) | PROVED |
| A_u^E ≤ A_u under harmonic continuation of x̄ | PROVED (maximum principle) |
| C_E = 20.0 / 23.1 / 16.4 | numerical evaluation of a proved formula |
| Vortical continuation: reduction to ‖r ln(r/R)ω_p‖ | PROVED; the trace bound is MISSING |
| A_u^E for a physically vortical x̄_{±1} on E (lever c) | input, not measured (INDICATIVE, large: MID_EXTERIOR K_A) |
Does not change the MID_NORMTRANSFER verdict: the b̂ĉ mixed-norm failure is interior-driven (N² term).
