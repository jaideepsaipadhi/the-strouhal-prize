# MID_NORMTRANSFER — norm-transfer constants E_ts, E_st (middle item mid-normtransfer, prefix mid_nt_)
Pure mathematics. Only run: mid_nt_check.py (~3 s: sympy identities + closed-form sums, no orbit data). No MORNING_RUNS entry
(standing direction followed: hand over computation only when absolutely sure, with referee agreement, that it closes a gap; none does).
Reuses (not redone): ℓ¹_ρ and T/C^{(2)} bases (MID_TRUNCATION §0, T3), cleared rows F̃ = σF, σ = r²Th³ (MID_TRUNC_YWEIGHT),
tail space W_Q, ‖·‖₋₁ = V' (MID_L1H), Ŵ-seminorms (ASM_YNORM §2), time-only P/Q split (MID_NORMS N5).

## 0. Setting and the precise objects E_ts, E_st must bound
Coordinates: ξ = ln r = (x+1)L/2, L = ln R; θ = φ − a(ξ)sinφ, Th = 1 − a cosφ ∈ [δ, 2−δ], a = 1−δ, δ = ¼r^{−1/2}, a' = δ/2 ≤ 1/8.
Physical measure dx_phys = J dx dφ, J = (L/2) r² Th. Gradient: r²|∇f|² = (f_ξ + f_φ a' sinφ/Th)² + (f_φ/Th)². (G0)
Time: L²(0,2π) normalised, ‖q‖² = Σ_k‖q_k‖². Tail norm ‖q‖_W ≥ max(‖∇u_q‖, ‖u_q‖), and ‖ω_q‖_{L²(D)} = ‖∇u_q‖ (u_q ∈ V ⊂ H¹₀).
**Only the x̄-harmonics j ≠ 0 cross the time cut** (Δ, ∂_τ, wall, DtN, phase, D rows are k-diagonal or k∈{0,1}; the Ω and D columns
have no Q component since deg x̄ = K < k₀). So ℬ, 𝒞 contain only J(ψ̄_j,·)+J(·,ω̄_j), j ≠ 0, |j| ≤ K.
Hence E_ts, E_st never appear alone: what closes θ is b̂ := ‖ℬ‖_{W_Q→ℓ¹_ρ(P rows)} (= "E_ts·b") and ĉ := ‖𝒞‖_{ℓ¹_ρ(P)→V'} (= "E_st·c").
Pure embeddings ℓ¹_ρ ↔ L² are also given (§3–§4) for other uses. Orbit inputs: A_u := Σ_{j≠0}‖ū_j‖_{∞,D_R}, A_ω := Σ_{j≠0}‖ω̄_j‖_{∞,D_R}, A_∇ := Σ_{j≠0}‖∇ω̄_j‖_{∞,D_R}.

## 1. Row functionals of the cleared system [PROVED]
P row (k,n,m) of F̃ is the C^{(2)} coefficient: c_{knm}(F̃) = ⟨F̃_k, h_n⁻¹ C^{(2)}_n(x)(1−x²)^{3/2} e^{−imφ}/(2π)⟩_{dx dφ}, h_n = π p_n/8, p_n = (n+1)(n+3).
Since F̃ = σF and σ/J = (2/L)Th²: c_{knm}(F̃) = ∫ F_k Φ_{nm} dx_phys, **Φ_{nm} = κ_n Th² g_n(x) e^{−imφ}**, κ_n = 8/(π² L p_n), g_n = C^{(2)}_n(1−x²)^{3/2}.
Φ_{nm} = 0 at r = 1 and r = R (x = ±1). Facts (sympy-checked n ≤ 6, classical in general):
‖g_n‖²_{L²(dx)} ≤ h_n; g_n' = −(p_n/2)(1−x²)^{1/2}U_{n+1} ⇒ ‖g_n'‖² ≤ π p_n²/8; φ-averages of Th^{1,2,3,5} ≤ 1, 3/2, 5/2, 63/8.
**Lemma 1.** ‖Φ_{nm}‖_{L²(D_R)} ≤ (R/π)·√(63/(L p_n)),
‖∇Φ_{nm}‖_{L²(D_R)} ≤ (2√2/(π√L))·√(126/L² + c_m/p_n), c_m = 5/8 + (33/32)(4 + 6|m| + (5/2)m²).
Proof: (G0) with a'≤1/8 gives r²|∇f|² ≤ 2f_ξ² + (33/32)f_φ²/Th²; r² cancels J for the gradient (so no R), J ≤ (L/2)R²Th for Φ;
|∂_ξ(Th²)| ≤ Th/4, |∂_φ(Th²e^{−imφ})| ≤ Th(2+|m|Th); integrate in φ with the Th-averages, then use the two g_n facts. ∎

## 2. Theorem B (tail → ℓ¹_ρ P-rows; replaces E_ts·b) [PROVED given A_u, A_ω, A_∇ ]
For q ∈ W_Q and row (k,n,m), with J(ψ̄_j,ω_q) = ∇·(ω_q ū_j) and u_q·∇ω̄_j = ∇·(ω̄_j u_q) (div-free), integrating by parts (Φ = 0 on ∂D_R):
|c_{knm}(ℬq)| ≤ Σ_{j≠0, |k−j|≥k₀} [‖ū_j‖_∞‖∇Φ_{nm}‖‖ω_{q,k−j}‖ + min(‖∇ω̄_j‖_∞‖Φ_{nm}‖, ‖ω̄_j‖_∞‖∇Φ_{nm}‖)‖u_{q,k−j}‖].
Only rows k₀−K ≤ |k| ≤ k₀−1 are nonzero. Summing with ℓ¹_ρ weights:
**b̂ ≤ Σ_{k₀−K≤|k|<k₀} ρ_t^{|k|} · [ (A_u + A_ω)·S_∇ ∧ (A_u S_∇ + A_∇ S_0) ],  S_∇ := Σ_{n≤N,|m|≤M} ρ_x^n ρ_φ^{|m|}‖∇Φ_{nm}‖ (bound of Lemma 1), S_0 likewise with ‖Φ‖.**
≤ 2K ρ_t^{k₀−1}(A_u+A_ω)S_∇. Numbers (ρ=1, closed-form sums, NUMERICAL evaluation of a PROVED formula):
S_∇ = 3840 (R=100,N=40,M=30), 7920 (R=100,N=64,M=40), 3607 (R=25,N=32,M=24); S_0 = 2.47e4, 3.71e4, 5.58e3 (carries R — the Jacobian factor, mid-norms caveat 4).
Growth: S_∇ ~ (2M+1)(N+1)·√126·2√2/(πL^{3/2}) + O(M²·N^{0}) — i.e. ℓ¹ summation costs ~#modes. No extension constant needed (fixes MID_NORMS GAP 5 for this route): the tail enters only in L².

## 3. Theorem C (ℓ¹_ρ P → V' tail data; replaces E_st·c) [PROVED on D_R; exterior part: see caveat]
Velocity form (MID_L1H §2): ⟨ū_j·∇u_p + u_p·∇ū_j, w⟩ = −⟨u_p⊗ū_j + ū_j⊗u_p, ∇w⟩, so ‖(𝒞p)_{k'}‖₋₁ ≤ 2Σ_j‖ū_j‖_∞‖u_{p,k'−j}‖_{L²}.
Embeddings from coefficients of ψ_p (per harmonic k; S₂ := Σ n²|ψ_{knm}|, S₁ := Σ|m||ψ_{knm}|, S₂' , S₁' the same for ω if needed):
 (E1) sup|f| ≤ Σ|f_{nm}| (|T_n|,|e^{imφ}| ≤ 1). (E2) ‖f‖_{L²(D_R)} ≤ √(π(R²−1))·sup|f|.
 (E3) sup|∇f| ≤ sup_r r⁻¹[(2/L)S₂ + (½ + 4√r)S₁] ≤ (2/L)S₂ + 4.5 S₁  (a'/Th ≤ ½, 1/Th ≤ 4√r).
 (E4) ‖∇f‖_{L²(D_R)} ≤ √(4πL)(2/L)·sup|∂_xf| + √((33/16)πL/√(δ_min(2−δ_min)))·sup|∂_φf|, with ∫dφ/Th = 2π/√(δ(2−δ)).
  Constants: R=100: 3.30 and 11.59; R=25: 3.95 and 8.17.
Result: **ĉ ≤ 2A_u · ρ_t^{−(k₀−K)} · min{ √(π(R²−1))·[(2/L)N²ρ̂_x + 4.5Mρ̂_φ], (E4)-constants·[N²,M] } per unit ‖ψ_p‖_{ℓ¹_ρ}**,
where for ρ_x > 1 one may replace N² by sup_n n²ρ_x^{−n} ≤ (2/(e lnρ_x))² (and M by 1/(e lnρ_φ)). The E4 route is R-free: ĉ ≤ 2A_u ρ_t^{−(k₀−K)}(3.30·N² + 11.6·M) at R=100 (ρ=1).
Caveat: p is only represented on D_R; its r > R continuation (DtN) contributes to 𝒞 through ‖u_p‖_{L²(r>R)} — this belongs to the exterior block (ASM_SCHUR §4, η_coup) and is NOT bounded here.

## 4. k = 0 weighted-sup norms ↔ ℓ¹_ρ [PROVED]
On D_R, Ŵ² ≤ 2(1+r). From coefficients (per k, time weight ρ_t^{|k|} identical on both sides):
 sup Ŵ|ω₀| ≤ √(2(1+R))·‖ω₀‖_{ℓ¹};  sup Ŵ|∇f| ≤ (4/L)S₂ + 9S₁;  sup Ŵ²|∇f| ≤ W₂·[(2/L)S₂ + S₁]-type with the convex bound
 sup_{[1,R]} 2(1+r)(1/(2r)+4/√r) = max(18, (1+R)/R + 8(1+R)/√R) = 81.8 (R=100), 42.6 (R=25) for the S₁ part and ≤ 4 for the S₂ part.
Reverse, finite span only (Bernstein): ‖f‖_{ℓ¹_ρ, n≤N,|m|≤M} ≤ 2·2^{−p/2}·Σ_{n≤N}ρ_x^n·Σ_{|m|≤M}ρ_φ^{|m|}·sup Ŵ^p|f| (|Chebyshev coef| ≤ 2 sup, Ŵ ≥ √2). Infinite span: unbounded (as MID_TRUNC_YWEIGHT).

## 5. Consequence for ASM_SCHUR θ [INDICATIVE only; A_u unmeasured]
θ ≤ g_B·b̂·d·ĉ. At R=100, N=40, M=30, ρ=1, K=7: b̂ĉ ≲ 14·3840·2·(3.30·1600+11.6·30)·A_u(A_u+A_ω) ≈ 6e8·A_u(A_u+A_ω).
With A_u ~ 0.3: b̂ĉ ~ 1e8 vs the matched-norm estimate b·c = 5.76 used in ASM_SCHUR §6. **Worst-case ℓ¹ ↔ L² transfers make the
mixed-norm Schur closure hopeless (factor ~1e7).** This is a structural finding, not a numerical one: the ℓ¹ P-norm sums ~N·M rows,
each of O(1) size against an L² tail. Remedies (math, not done): (i) give P a Hilbert norm (weighted ℓ² with Bessel: ℓ²-sum
over rows is bounded by ‖∇Φ‖-type dual norms, removing the N·M factor; ℓ¹ only inside the finite LU); (ii) or compute
G = ‖𝒜⁻¹ℬ‖ directly as a finite-column map from the band Q_b with column norms given by Lemma 1 (g_B absorbs the row sum).
Route (ii) is the natural one: G ≤ Σ_{rows} |(𝒜⁻¹)_{·,row}|_{ℓ¹_ρ}·(row bound of Thm B) — a finite weighted column sum.

## Status
| piece | status |
|---|---|
| Row functionals Φ_{nm}, Lemma 1 (‖Φ‖, ‖∇Φ‖ closed forms) | PROVED (identities sympy-checked n≤6) |
| Thm B: b̂ (tail W_Q → ℓ¹_ρ P rows), no extension constant | PROVED given A_u, A_ω, A_∇ |
| Thm C: ĉ (ℓ¹_ρ → V'), interior D_R | PROVED; r>R continuation MISSING (exterior block) |
| (E1)–(E4), k=0 Ŵ-sup ↔ ℓ¹ constants | PROVED |
| numbers S_∇, S_0, E4 constants | NUMERICAL evaluation of proved closed forms |
| b̂ĉ ~ 6e8·A_u(A_u+A_ω) ⇒ mixed-norm θ fails | INDICATIVE (A_u unmeasured) |
| Hilbert P-norm / direct-G remedy | PROPOSED math, not proved |
Files: MID_NORMTRANSFER.md, mid_nt_check.py.
