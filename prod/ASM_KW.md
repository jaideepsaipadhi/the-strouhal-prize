# ASM_KW — k≠0 weight decision: uncapped vs R-b (item asm-kneq0-weight-decision, prefix asm_kw_)   [round 1, awaiting referee]
Pure mathematics. The only computation was a <1 s evaluation of the closed forms in §3. No MORNING_RUNS entry.
Conventions: W² = (1+r)(1+t), t = r−x₁ ∈ [0,2r]. Ŵ = Ŵ_h (h=1), with (1+r) ≤ Ŵ² ≤ W² ≤ (1+r)(1+2r) < 2(1+r)² (ASM_WNORM §1). V = (1+r)^σ. e = sup W|ω₀| (R1, uncapped). Y0 = inf sup W²|G| (R1).

## 1. The candidates
- (U) §8.4 uncapped: d in W³ and velocity a₁ in W. This is where 24.57/97.1 come from.
- (U′) uncapped repaired for flux form: d in W³V, a₁ in W²V, Y1 in W³V.
- (R-b) ASM_NORM_RB: d and Y1 in Ŵ³V, a₁ in Ŵ²V.

## 2. The uncapped options have Lip = ∞ or ‖A‖ = ∞ [PROVED]
(U) b₀ has been dropped, because it is undeliverable (ASM_N57 §3). So the m≠0, l=0 coupling u_m·∇ω₀ has to be carried in flux form, as G_m = ω₀∇^⊥ψ_m (NORM_RB §4). In Y1 = W³:
  W³|ω₀||∇ψ_m| = W·(W|ω₀|)(W|∇ψ_m|).
Here W is unbounded, and no other X component carries ω₀ or ∇ψ_m with more weight. So Lip = ∞. The figure 24.57 is therefore not the L_ext of any admissible norm pair, and it cannot be used as a competitor.
(U′) The flux monomial now matches: W³V|ω₀∇ψ_m| = (W|ω₀|)(W²V|∇ψ_m|). The problem moves to a₁ = sup W²V|∇ψ_j|, which is undeliverable. Off the wake (t ≥ c r), W²V ≥ c′(1+r)^{2+σ}. Outside the support of the vorticity, the velocity of ω_j is the irrotational Biot–Savart field. After Γ_j = 0 (NORM_RB §5(ii)), its leading term is the dipole M_j^⊥-type field ~ |M_j|/(2π|x|²), with M_j = ∫y ω_j. So W²V|∇ψ_j| ~ |M_j| r^σ → ∞ unless every first moment vanishes. Compactly supported Y1 data (for example, a smooth bump in f_j, placed away from the cylinder) give generic M_j ≠ 0, so ‖A‖_{Y→X} = ∞. At σ = 0 the bound is borderline at best (W² ~ 2r² upstream against r^{-2}), and the wake log of NORM_RB §5(ii) is still there. Either way U′ fails.
Under R-b the same dipole satisfies Ŵ²V|∇ψ_j| ≲ (1+r)^{1+σ}·r^{-2} → 0 off the wake. The cap is exactly what makes a₁ deliverable. This is why R-b capped k≠0.

## 3. R-b L_ext, re-derived in consistent X norms [PROVED]
Take the flux g = v̄₁ω_h + hω̄₁ (plus its conjugate, factor 2) on r ≥ R, with h measured in the R-b X norms and the background in the same norms, ā₁(R) := sup_{r≥R} max(Ŵ²V|v̄₁|, Ŵ³V|ω̄₁|). Then for each term
  W²|v̄₁||ω_h| ≤ [W²/(Ŵ⁵V²)]·(Ŵ²V|v̄₁|)(Ŵ³V|ω_h|),  W²/(Ŵ⁵V²) ≤ 2(1+r)²/(1+r)^{5/2+2σ} = 2(1+r)^{−1/2−2σ},
and the same holds for hω̄₁. So
  **L_ext ≤ 8·C_ΦC_tot·(1+R)^{−1/2−2σ}·ā₁(R)**.
At σ = 1/4 this is 49.13·ā₁ at R = 200 and 194.2·ā₁ at R = 50.
This is 2.66× (R=200) and 1.89× (R=50) better than the mixed-weight 130.8/366.9 of §10.2-R1. That bound paired the uncapped background W|v̄₁| with Ŵ³V|ω_h|. Both bounds are valid, each with its own background multiplier, so the certificate may take the minimum. ā₁(R) is part of the X-norm of x̄, which the certificate must compute anyway.
σ trade-off: the L_ext factor scales as (1+R)^{−1/2−2σ}, while the k≠0 residual cost scales as (1+R)^{σ} (NORM_RB §5(ii)). σ ∈ (0, 1/2] keeps the log fix. σ = 1/4 stays the default.

## 4. Z budget
- Under R-b, the k≠0 DtN circle blocks see a weight ratio max/min of Ŵ³V on r = R of ≤ (Ŵ_max/Ŵ_min)³ ≤ 2^{3/2} = 2.83, since V is constant on the circle.
- Under any uncapped choice, that ratio is ((1+2R))^{3/2}: 8.0e3 at R = 200 and 1.0e3 at R = 50. The crude block factor on ℓ₁, m₁ and on the k≠0 rows of ‖A‖ picks this up (ASM_WNORM §3: ≈1.0e3 at R = 100 upstream nodes). It could be avoided only if the k≠0 DtN kernel decays fast enough in |θ−θ′| [PLAUSIBLE, unproved]. This is a second, independent penalty on the uncapped route; it is not needed for the decision.
- Z₀ coupling (the K0CYL E₀ₙ analogue) under R-b: e₀‖E₀ₙ‖ ≤ 8C_ΦC_tot(1+C_D)(1+R)^{−1}ā₁. This gives 49.13·4009·ā₁ ≈ 1.97e5·ā₁ (R=200) and 194.2·2000·ā₁ ≈ 3.88e5·ā₁ (R=50), replacing 5.25e5/7.34e5. θ₀ₙ ≫ 1 still holds, so the K0CYL verdict (ii), k=0 DtN rows jointly, is unchanged.

## 5. DECISION
The k≠0 rows use the R-b weights (d, Y1: Ŵ³V; a₁: Ŵ²V; σ = 1/4). The uncapped options are closed as dead routes (§2).
L_ext = 8C_ΦC_tot(1+R)^{−1/2−2σ}ā₁ (49.13ā₁ / 194.2ā₁), or the mixed 130.8/366.9 form, whichever the certificate finds smaller.
Status:
- PROVED: §2 (U: Lip = ∞; U′: ‖A‖ = ∞ via the dipole), §3, and the §4 circle ratio under R-b.
- PLAUSIBLE: the uncapped DtN penalty could be avoidable.
- MISSING: the value of ā₁(R); C_ΦC_tot is inherited from K0F (whole-plane kernel, as in D8).
