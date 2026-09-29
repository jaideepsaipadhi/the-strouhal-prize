# mid_ntxG1_LEMMA — the G1 constant (item mid-ntx-G1, prefix mid_ntxG1_)
Pure mathematics. Only check: a 1 s mpmath quadrature of ∫dφ/(1−a cosφ) against 2π/√(1−a²) (agrees to 1e-14 at δ=0.0125, 0.025, 0.25).
No MORNING_RUNS entry.
Closes the inherited caveat "G1 constant (mid_ntx §2(d))" of mid_vtrace_TRACE Thm V / mid_vtmono (MIDDLE_LOG caveat 3), and supplies the
missing written proof behind mid_vtrace_consts.py line 6: G1 = √(2π)(δ(2−δ))^{−1/4}·M per unit ℓ¹ trace (ρ=1).

## Setting (as in MID_NORMTRANSFER, MID_TRUNCATION)
ξ = ln r = (x+1)L/2, L = ln R, so r = R ⇔ x = 1. Angle map θ = φ − a(ξ) sinφ, a = 1−δ, δ = ¼r^{−1/2}. At r = R: a = 1−δ_R, δ_R = ¼R^{−1/2} ∈ (0, ¼] for R ≥ 1.
Field (fixed temporal harmonic k): ω_k(x,φ) = Σ_{n≤N, |m|≤M} ω_{knm} T_n(x) e^{imφ} (finite sum). Trace g(θ) := ω_k(r=R, θ); G1 := ‖∂_θ g‖_{L²(0,2π; dθ)}.

## Lemma G1. G1 ≤ √(2π)·(δ_R(2−δ_R))^{−1/4}·T1,  T1 = Σ|m||ω_{knm}| ≤ M_ρ‖ω_k‖_{ℓ¹_ρ} (≤ M‖ω_k‖_{ℓ¹} at ρ=1). Likewise G0 ≤ √(2π)·T0, T0 = Σ|ω_{knm}|.
Proof.
1. Diffeomorphism. Θ(φ) = φ − a sinφ has Θ'(φ) = Th(φ) = 1 − a cosφ ≥ 1−a = δ_R > 0 and Θ(φ+2π) = Θ(φ)+2π, so Θ is a smooth
   orientation-preserving diffeomorphism of the circle. Hence g∘Θ = G, with G(φ) := ω_k(x=1, φ), is well defined and smooth, and
   g' (Θ(φ)) = G'(φ)/Th(φ).
2. Change of variables (dθ = Th dφ): ∫₀^{2π}|g'(θ)|²dθ = ∫₀^{2π}|G'(φ)|² Th^{−2} Th dφ = ∫₀^{2π}|G'(φ)|²/Th(φ) dφ ≤ ‖G'‖²_∞ ∫₀^{2π}dφ/(1−a cosφ).
3. Exact integral: for 0 ≤ a < 1, ∫₀^{2π}dφ/(1−a cosφ) = 2π/√(1−a²) (residues: z=e^{iφ} turns it into ∮ 2i dz/(a z² − 2z + a);
   the only pole inside |z|=1 is z₋ = (1−√(1−a²))/a, with residue 1/(a(z₋−z₊)) = −1/(2√(1−a²)), giving 2π/√(1−a²)). With a = 1−δ_R: 1−a² = (1−a)(1+a) = δ_R(2−δ_R).
4. Trace: T_n(1) = 1 for all n, so G(φ) = Σ_m (Σ_n ω_{knm}) e^{imφ} and G'(φ) = Σ_m im(Σ_n ω_{knm})e^{imφ}; hence ‖G'‖_∞ ≤ Σ_{n,m}|m||ω_{knm}| = T1.
   With ℓ¹_ρ weights ρ_φ^{|m|}(and ρ_ξ^{n} ≥ 1): |m||ω_{knm}| ≤ (|m|ρ_φ^{−|m|})·ρ_φ^{|m|}|ω_{knm}|, so T1 ≤ M_ρ‖ω_k‖_{ℓ¹_ρ}, M_ρ = max_{|m|≤M}|m|ρ_φ^{−|m|} ≤ M.
5. Combine: G1² ≤ T1²·2π/√(δ_R(2−δ_R)); take square roots. G0: ∫|g|²dθ = ∫|G|²Th dφ ≤ ‖G‖²_∞·2π (mean of Th is 1), ‖G‖_∞ ≤ T0. ∎
Remarks. (i) Every step is an exact identity or a sup-bound; no numerics enter the constant. (ii) The factor (δ(2−δ))^{−1/4} is sharp
for the step "sup × ∫Th^{−1}" (the weight 1/Th concentrates at φ=0, width ~δ); it is not sharp for G1 itself, but only an upper bound is needed.
(iii) Only r = R enters; the interior values of a(ξ) are irrelevant. (iv) If Ω/k-dependent ρ_t factors are carried as in Thm C, they multiply T0,T1 unchanged.

## Numbers (closed form, exact decimal inputs; factor F = (δ_R(2−δ_R))^{−1/4})
R=25: δ=0.05, F=1.78957 · R=50: δ=0.035355, F=1.94789 · R=100: δ=0.025, F=2.12140 · R=200: δ=0.017678, F=2.31127.
G1 per unit ℓ¹ trace (ρ=1) = √(2π)·F·M: R=100,M=30 → 159.5; R=100,M=40 → 212.7; R=25,M=24 → 107.66. Matches mid_vtrace_consts.py line 6 exactly
(same formula), so the accepted mid_vtmono interval values of C_ω (7.0517 @ (100,30); 3.5525 @ (25,24)) now rest on a proved G1.

## Status
| Item | Status |
|---|---|
| Lemma G1 (and G0) | PROVED |
| Formula = the one coded in mid_vtrace_consts.py / mid_vtmono_interval.py | VERIFIED by inspection |
| Still open (not this item) | (H_ω); ψ/ω combination factor (mid-vtrace-Pnorm); B-side P←Q mirror under Keep |
