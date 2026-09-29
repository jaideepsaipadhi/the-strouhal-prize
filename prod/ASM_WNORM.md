# asm-wres-norm-consistency (asm_wnorm_) — pure math, nothing run
Weight: Ŵ_h² = (1+r)(1+s_h(r−x₁)), s_h(t) = h·tanh(t/h), h = 1. Hard cap: Ŵ_c² = (1+r)(1+min(t,h)), t := r−x₁ ≥ 0.

## 1. The smoothed cap is equivalent, smooth, and has a bounded log-gradient [PROVED]
(i) tanh(1)·min(t,h) ≤ s_h(t) ≤ min(t,h). (For t ≤ h: tanh(u)/u is decreasing on [0,1]. For t ≥ h: tanh(t/h) ≥ tanh 1.)
    So (1+a m)/(1+m) ≥ a with a = tanh 1 = 0.7616 gives 0.7616 ≤ Ŵ_h²/Ŵ_c² ≤ 1, and 0.665 ≤ Ŵ_h³/Ŵ_c³ ≤ 1.
    Hence either weight may be used in the proof. The certificates should use Ŵ_h and nothing else.
(ii) t = r−x₁ is C^∞ on r > 0 (the domain is r ≥ 1/2). ∇t = x/r − e₁, with |∇t| = 2|sin(θ/2)| ≤ 2. s_h is C^∞ with 0 < s_h' = sech²(t/h) ≤ 1.
    So Ŵ_h is C^∞ on the domain (the hard cap has a gradient jump on the parabola t = h), and
      |∇ log Ŵ_h| ≤ ½[1/(1+r) + |∇t|/(1+s_h)] ≤ ½(1/(1+r) + 2) ≤ 1.34 (r ≥ 1/2).
    Consequence: commutators are bounded, e.g. |∇(Ŵ^p f) − Ŵ^p ∇f| ≤ 1.34 p Ŵ^p |f|, so X can carry Ŵ²|∇ω| with no loss.
    For |D² log Ŵ_h| ≤ C: |s_h''| ≤ (4/(3√3))/h and |D²t| ≤ 2/r give C ≤ 1/(2(1+r)²) + ½(0.77·4/h + 2/r)/1 ≤ 4 (h = 1).
(iii) Upstream (t ≥ 3h) Ŵ_h² = (1+r)(1+h) to within a factor (1+h tanh 3)/(1+h) ≥ 0.9975. On the wake axis (t → 0) Ŵ_h = W to O(t³/h²). So the parabolic wake structure is unchanged.

## 2. Consistency rule: X, Y, D_X, D_Y all use the same Ŵ [PROVED as a necessity for the Lipschitz and ‖A‖ steps]
- The Lipschitz monomials of ASM_WRES §3 are POINTWISE identities, e.g. Ŵ³|∇^⊥ψ·∇ω| ≤ (Ŵ|∇ψ|)(Ŵ²|∇ω|) and Ŵ²|ω₀∇ψ| ≤ (Ŵ|ω₀|)(Ŵ|∇ψ|).
  They hold with constant 1 only if the Y-weight equals the product of the X-weights of the SAME function Ŵ.
  With X = W and Y = Ŵ they still hold (since Ŵ ≤ W), but the reverse direction ‖A‖ breaks (§3).
  With X = Ŵ and Y = W the Lipschitz step fails: the constant becomes sup(W/Ŵ)³ ≈ 1.0e3.
- Discrete level: the NK bound uses ‖D_X A D_Y⁻¹‖ (similarity; ROUTE_B_RESIDUAL r7). For each row i (Y-power q_i at node z_i) and column j (X-power p_j at node z_j), take
    (D_Y)_ii = ρ^{|k_i|}(|k_i|)·Ŵ_h(z_i)^{q_i},  (D_X)_jj = ρ^{|k_j|}(...)·Ŵ_h(z_j)^{p_j},
  with q = 3 (ω rows, k≠0), 2 (k=0 flux row), 1 (velocity/ψ rows), DtN rows Ŵ_h(R,θ)^q, and p = 1 (∇ψ), 2 (∇ω), 3 (|k|ω_k), 1 (ω₀; the e-component).
  Both are the Ŵ_h values at the collocation nodes, with ONE shared h. The same weight is used in the continuum X/Y norms and in D_X/D_Y, so the finite certificate bounds the operator that the theorem uses, with no norm-transfer constant.
  (Rule, cf. referee note on Y4: a row carries the X-weight of the field it constrains, times its derivative count.)

## 3. A mixed setup (X = W, Y = Ŵ) inflates ‖A‖ by (W/Ŵ)³ ≈ 1.0e3 [PROVED: two-sided bound]
Ratio: W²/Ŵ_c² = (1+t)/(1+min(t,h)). Its maximum on r ≤ R is at x = (−R,0), t = 2R: (1+2R)/(1+h) = 201/2 = 100.5 (R = 100, h = 1).
  Ratio powers: W/Ŵ = 10.02, (W/Ŵ)² = 100.5, (W/Ŵ)³ = 1.008e3. (Hand arithmetic; smoothed: 1+tanh 200 = 2, identical.)
Let Â be the approximate inverse in the consistent spaces (X̂ = X_Ŵ → Y), and A_mix the same matrix measured in X_W.
 Upper: ‖v‖_{X_W} ≤ (W/Ŵ)³_max ‖v‖_{X̂} per component (powers ≤ 3), so ‖A_mix‖ ≤ 1.008e3 ‖Â‖.
 Lower: in ψ–ω form, ψ_k and ω_k are independent unknowns. Take v = (0, ω_k = φ), with φ a unit-width bump at x₀ = (−R+1, 0) and |k| large, so that the d-component (|k|Ŵ³|ω_k|) dominates the b-component (Ŵ²|∇ω_k|): b/d = O(1/|k|Ŵ).
   Then ‖v‖_{X_W}/‖v‖_{X̂} → (W/Ŵ)³(x₀) ≈ 1.0e3(1−O(1/R)).
   For any A with Z₀ = ‖I − A DF‖ < 1: ‖v‖_{X_W} ≤ (1−Z₀)⁻¹‖A_mix DF v‖_{X_W} ≤ (1−Z₀)⁻¹‖A_mix‖ C_DF ‖v‖_{X̂}, where C_DF = ‖DF(x̄)v‖_Y/‖v‖_{X̂} for such local v is O(|Ω| + ν + ‖ū‖_∞), i.e. O(1).
   So ‖A_mix‖ ≥ (1−Z₀)(W/Ŵ)³(x₀)/C_DF ≈ 1e3/C_DF.
 Same mechanism for D_X built from W but D_Y from Ŵ: entries are scaled by (W/Ŵ)^{p_j}(z_j) ≤ 1.0e3 at upstream nodes.
 Effect on the budget: ‖A‖ ≈ 150 → ~1.5e5, and the residual target 1e-9 (ASM_THEOREM §11) → ~1e-12, which is at/below double-precision reach. A mixed setup is therefore not admissible.

## Verified vs estimated
PROVED: §1 (i)–(iii), the §2 necessity argument, and the two-sided bound in §3. Hand-verified numbers: 0.7616, 0.665, 1.34, 100.5, 1.008e3, 2871 (= (101·2)^{1.5}, the upstream Ŵ³ at R).
ESTIMATED: C_DF = O(1) for local bumps (needs the actual ‖ū‖_∞ ≈ 1.18, Ω, ν; ~2–3), and the ‖A‖ ≈ 150 baseline.
Bound on the second derivative of log Ŵ_h (≤ 4): crude; enough for the commutator use only.
Remaining: D3/GALDI exterior restatement with Ŵ_h (as in ASM_WRES §4); the forward team's certificate scripts must build D_X/D_Y from Ŵ_h with h = 1 (check at audit, not here).
No MORNING_RUNS entry. Nothing here needs computation.
