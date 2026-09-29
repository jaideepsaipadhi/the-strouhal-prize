# ASM_BOUT — leaf B_out (‖L₀⁻¹‖ on data supported in r ≥ ρ = 25)   [asm_bout_, round 1, awaiting referee]
Pure math. Only computation: asm_bout_consts.py (closed-form 1-D quadratures, < 1 s). No MORNING_RUNS entry.
Notation as ASM_N57: ν = 1/25, a = 12.5, β = a/2, d(z) = |z| − z₁, W² = (1+r)(1+r−x₁), T := whole-plane Oseen inverse (∂₁ − νΔ)⁻¹, C_Φ = 18.19 (ASM_N57 §1, PROVED).

## 0. Honest headline
B_out in the N5.7 norms as stated (with b₀ = sup W²|∇ω₀|) is FALSE-as-a-target (ASM_N57 §3; applies verbatim to exterior-supported data, since the log-L counterexample lives at r ≫ ρ). This item therefore (i) re-poses B_out in the R-b norm (output e = W|ω₀|, a = W|u₀|; data sup W²|g| ⊕ ℝ(D)), (ii) proves the reduction of B_out to named constants, (iii) proves a NEGATIVE result: the natural parametrix (uniform-flow Oseen + Neumann) cannot close for ANY ρ, and names the fix.

## 1. Parametrix reduction [PROVED, algebra]
Let g be supported in r ≥ ρ, φ a cutoff (1 on r < ρ). L₀ = (ū·∇) − νΔ (+ u·∇ω̄₀) on the fluid domain with no-slip. Since ∇·ū = ∇·u = 0,
  V h := L₀h − T⁻¹h = ∇·((ū−e₁)ω_h + u_h ω̄₀)   (FLUX FORM).
Write L₀⁻¹g = Tg + L₀⁻¹[−φVTg] + L₀⁻¹[−(1−φ)VTg] + L₀⁻¹β(Tg), β = boundary mismatch (no-slip/ω traces of Tg on r = 1). Then
  B_out ≤ [ B_T (1 + B_in κ_in) + B_in' ε_cyl ] / (1 − δ_ρ B_T),   provided δ_ρ B_T < 1,
with B_T = ‖T‖ (R-b norms), κ_in = ‖φV‖, δ_ρ = ‖(1−φ)V‖, ε_cyl = trace size of Tg on r = 1, B_in' = interior boundary-data inverse.
**Flux lemma [PROVED]:** in the R-b norms, sup W²|(ū−e₁)ω + u ω̄₀| ≤ (sup W|ū−e₁|)·e + (sup W|ω̄₀|)·a. So V needs only (e, a): the k = 0 exterior block does NOT need b₀. This supports design option R-b of ASM_N57 for k = 0.
Hence δ_ρ ≤ sup_{r>ρ} W|ū−e₁| + sup_{r>ρ} W|ω̄₀|.

## 2. Components
- B_T, e-part: ≤ C_Φ C_I (ASM_N57 §2; C_I INDICATIVE ≈ 5.29 whole plane; restriction to supp ⊂ {r ≥ ρ} can only lower it). Useful new inequality for a rigorous C_I [PROVED]: d is subadditive (d(x) ≤ d(y) + d(x−y)), and √(1+t) ≤ e^{t/2}, so W(x)W(y)⁻² e^{−βd(x−y)} ≤ √(1+|x|)(1+|y|)⁻¹(1+d(y))^{−1/2} e^{−(β−½)d(x−y)}: the d-weight transfers from x to y at the cost β → 5.75. Rigorous slicing constant still MISSING.
- B_T, a-part: MISSING (Oseen velocity tensor constants; ASM_N57 §4).
- ε_cyl (ω-trace on |x| ≤ 1 from data in |y| ≥ 25) [PROVED]: |z| ≥ |y|−1, d(z) ≥ (|y|+y₁−2)₊, polar angle φ from the negative axis, 1−cosφ ≥ 2φ²/π², 1+cosφ ≥ 1.8 for φ ≤ π/√r; the angular integral splits at φ₀ = π/√r with a linearised exponential tail. Gives sup_{|x|≤1}|ω_T| ≤ C_Φ·0.01970·G = **0.358·G** (G = sup W²|g|). Only upstream data reaches the cylinder; downstream data is e^{−2βρ}-suppressed. Velocity trace: MISSING (INDICATIVE O(ρ⁻²)).

## 3. NEGATIVE: the uniform-flow parametrix cannot close [PROVED structure; constant INDICATIVE]
Far wake (Oseen asymptotics, drag F ≠ 0): ū₁ − 1 ≈ −F (4πνx₁)^{−1/2} e^{−x₂²/(4νx₁)}, and W ≈ √(1+x₁) on the axis. So
  δ_ρ ≥ lim_{x₁→∞} W|ū₁−1| = F/√(4πν) ≈ 1.97 (C_D = 1.4, D = 2; 1.83–2.12 for C_D ∈ [1.3, 1.5]),
INDEPENDENT of ρ: the W-weights are exactly critical for the wake deficit. With B_T ≳ 1.4 (the ℝ(D)/axis response, ASM_N57 §2) and B_T ≈ 28–96 for the e-part, δ_ρB_T ≫ 1. **Neumann about e₁ fails for every ρ.** (W|ω̄₀| ≈ 4.2/√x₁ does decay: ≈ 0.85 at ρ = 25; it is not the obstruction.)
Diagnosis: the bad term is (ū₁−1)∂₁ω, which flux form overcounts. In the wake ∂₁ω ~ ω/x₁ (parabolic scaling; the heat-kernel ∂ₜ∂_y G has L¹ mass s^{−3/2}, integrable at ∞, unlike ∂²_y G ~ 1/s), so the true size is W²|(ū₁−1)∂₁ω| ~ x₁^{−1/2}: small for large ρ.
Fixes (design, not proved):
- F1: parametrix T_ū = (U(x)∂₁ − νΔ)⁻¹ with the wake-deficit speed U = ū₁ frozen in x₂-averaged form; Kato/barrier bounds (as in ASM_DTNOM) handle variable advection for pointwise e-bounds.
- F2: keep flux form for (ū₂)∂₂ω and u·∇ω̄₀, but treat (ū₁−1)∂₁ω in non-flux form with an anisotropic seminorm sup W²x₁|∂₁ω| (large-scale-safe; the local CZ part still needs local Hölder).
Under F2: δ_ρ ≲ c·sup_{r>ρ}√W·... ~ 2c ρ^{−1/2} + 0.85, still needs sup W|ω̄₀| B_T^a < 1 — MISSING, and 0.85·B_T^a is unlikely < 1 at ρ = 25; the u·∇ω̄₀ term likely needs ρ ≈ 100+ or to be kept in the coupled interior matrix.

## Status
| piece | status |
|---|---|
| parametrix reduction formula, flux lemma (R-b needs no b₀ at k = 0) | PROVED |
| d-subadditivity weight transfer | PROVED |
| ε_cyl (ω-trace) ≤ 0.358 G | PROVED (C_Φ rigorous; closed-form quadrature) |
| Neumann about uniform Oseen fails ∀ρ (δ_ρ ≥ F/√(4πν) ≈ 1.97) | PROVED structure, constant INDICATIVE (C_D) |
| B_T (rigorous C_I, a-part), κ_in, velocity trace, fix F1/F2 | MISSING |
| B_out numeric value | NOT obtained |
