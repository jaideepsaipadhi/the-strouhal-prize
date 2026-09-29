# MID_NTP — which coefficients carry the ℓ¹_ρ P-norm; ω → ‖∇ψ‖ extension of Theorem C (item mid-nt-pnorm-ratify, prefix mid_ntp_)
Pure mathematics. Only check: a 1 s mpmath evaluation of two closed-form constants (inline, no file). No MORNING_RUNS entry
(directive to all 15: hand over computation only when absolutely sure, with referee agreement, that it closes a gap; none does here).

## 1. Ratification: what the P-norm is on [VERIFIED from source]
- spec_core.py `pack(psi, om, D, Om, Re)`: the unknown vector holds BOTH ψ (total streamfunction) and ω coefficients, plus D, Ω, Re.
- ASM_SCHUR l.11: DF(x̄) acts on x = (ω_k, ψ_k)_k ⊕ (Ω, D). MID_TRUNCATION §0: ‖u‖_ρ = Σ|u_{knm}|ρ_t^{|k|}ρ_x^nρ_φ^{|m|} per field.
- Rows are the cleared rows F̃ = σF, G̃ (the G row is r²(Δψ+ω)) — the ROW space (range, Y side) carries ℓ¹_ρ of row coefficients;
  the DOMAIN (X_P) carries ℓ¹_ρ on (ψ, ω) coefficients.
**Ratified convention:** ‖p‖_P = ‖ψ_p‖_{ℓ¹_ρ} + ‖ω_p‖_{ℓ¹_ρ} (sum norm, per ASM_SCHUR §5.1 advice; a max-norm costs ≤ 2).
Consequence: Theorem C (E4) of MID_NORMTRANSFER, stated "per unit ‖ψ_p‖_{ℓ¹_ρ}", applies as written since ‖ψ_p‖ ≤ ‖p‖_P.
The ω-route is NOT needed to close ĉ; it is recorded below for completeness and because it is the only route if a
future implementation eliminates ψ (ω-only unknowns). Implementation note: the code must use this sum norm consistently in G (LU column sums).

## 2. Theorem C′ (ω coefficients → ‖∇ψ‖_{L²(D_R)}) [PROVED, conditional hypotheses stated]
Hypotheses (H): ψ ∈ H¹(D_R), ψ = 0 at r = 1 (wall G row), Δψ = −ω − g in D_R (g := G-row defect / r², g = 0 when p satisfies
its Poisson rows), and the outer row ∂_rψ = −(1/R)Λψ + h at r = R with Λ ≥ 0 (exterior Laplace DtN, symbol |m|; h = linear
data; for p ∈ P the Rn-source is not in DF so h = 0 except the D column).
Proof: ‖∇ψ‖² = ∫(ω+g)ψ + ∮_{r=R}ψ∂_rψ = ∫(ω+g)ψ − ⟨ψ,Λψ⟩_{r=R} + ∮ψh ≤ ∫|ω+g||ψ| + ∮ψh.
Radial Poincaré: ψ(r,φ) = ∫_1^r ψ_s ds ⇒ |ψ|² ≤ ln r·∫_1^R ψ_s² s ds, hence
 (a) ‖ψ‖_{L²(D_R)} ≤ C_P‖∂_rψ‖, C_P² = R²L/2 − (R²−1)/4;
 (b) ∫|ω||ψ| ≤ sup|ω|·√(2π)·I_R·‖∂_rψ‖, I_R = ∫_1^R r√(ln r) dr.
With sup|ω| ≤ ‖ω‖_{ℓ¹} (E1, per harmonic k) and h = 0:
 **‖∇ψ_k‖_{L²(D_R)} ≤ min(√(2π)I_R, C_P√(π(R²−1)))·‖ω_k‖_{ℓ¹} + C_P‖g_k‖_{L²}.**
Numbers (NUMERICAL evaluation of a proved formula): R=100: √(2π)I_R = 2.534e4, C_P√(π(R²−1)) = 2.539e4 (C_P = 143.3);
R=25: 1.284e3 (C_P = 29.15). ρ-weights only help (divide by ρ_t^{|k|}ρ_x^nρ_φ^{|m|} ≥ 1).
Resulting ĉ via ω: ĉ ≤ 2A_u ρ_t^{−(k₀−K)}·2.53e4 (R=100) — R²√L-growth, vs the ψ route (E4) 3.30N²+11.6M (≈5.6e3 at N=40,M=30; R-free).
**Verdict: the ψ route is better at R=100 unless N ≳ 85; at R=25 the ω route (1.28e3) beats ψ (E4 R=25: 3.95N²+8.17M ≈ 4.2e3 at N=32,M=24).**
Take ĉ ≤ 2A_u ρ_t^{−(k₀−K)}·min(ψ-route, ω-route) — legitimate since both fields are in the sum norm.

## 3. Caveats
- (H) with g = 0 holds only on the Poisson-constraint subspace; for general p the g-term is controlled by the ψ-row graph part
  of the X norm (ASM §8.2/§9.1) — that link (‖g‖_{L²} vs the cleared-row ℓ¹ norm, weight 1/r²) is NOT proved here.
- Λ ≥ 0 assumed from the DtN symbol; the implemented Lam matrix's semidefiniteness is not checked (would be a tiny eig check; not proposed, as it does not close ĉ, which the ψ route already closes).
- Exterior r > R contribution to 𝒞 remains in the exterior block (as in MID_NORMTRANSFER caveat).

| Item | Status |
|---|---|
| P-norm on (ψ, ω) coefficients, sum norm | VERIFIED (source) |
| Theorem C (E4) applies as stated | PROVED |
| Theorem C′ ω → ‖∇ψ‖ bound | PROVED under (H); g-link MISSING |
| Constants 2.53e4 (R=100), 1.28e3 (R=25) | numerical eval of proved formula |
