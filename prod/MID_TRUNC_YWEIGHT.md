# MID_TRUNC_YWEIGHT — the Y weight of the cleared system F̃ (middle item mid-trunc-yweight, prefix mid_ty_)
Pure mathematics. The only run was mid_ty_check.py (about 2 s). It evaluates closed-form weight ratios on a grid and uses no orbit data.
No MORNING_RUNS entry. Directive followed: hand over computation only when absolutely sure, with the referee's agreement, that it closes a gap.
This item resolves referee error 3 on mid-trunc (the "norm mismatch in T2").

## 1. The scaling, written out
Take the physical rows F_ω = Ω∂_τω + J(ψ,ω) − νΔω and F_ψ = Δψ + ω on 1 ≤ r ≤ R, and use the map coordinates (ξ = ln r, φ) of spec_core. Th = 1 − a(ξ)cos φ, and a = 1 − δ with δ = ¼e^{−ξ/2}.
Lemma T2 clears both rows by the SAME scalar function:
  F̃_ω = σ·F_ω,  F̃_ψ = σ·F_ψ,  σ(ξ,φ) := e^{2ξ}Th³ = r²Th³.
- For the ω row: e^{2ξ}Δ = Δ_{ξθ}, and the extra Th³ removes the 1/Th of the map.
- The ψ row in Lemma T2 is written Th³·r²(Δψ+ω), so its factor is also σ.
- Boundary, DtN, drag, phase and amplitude rows are unscaled (factor 1).
So F̃ = S F, where S = diag(σ, σ, 1, …, 1) is a fixed, x-independent, invertible multiplication operator. σ does not depend on Ω, because the map is fixed.
Pointwise bounds: Th ∈ [δ, 2−δ]. Therefore [PROVED, sharp]
  σ_min = min σ = r²δ³|_{r=1} = 1/64,  σ_max = R²(2 − ¼R^{−1/2})³ = 4634 (R = 25), 77037 (R = 100).
The minimum is at r = 1, φ = 0. The maximum is at r = R, φ = π. The grid in mid_ty_check.py reproduces both.

## 2. The Y weight of F̃ (DEFINITION)
Transport the ASM Y norm (ASM_YNORM §2, Y1–Y6) through S:
  ‖g̃‖_Ỹ := ‖S^{-1} g̃‖_Y.
Row by row:
- (Ỹ1) Σ_{k≠0} ρ^{|k|} sup Ŵ³σ^{-1}|g̃_k|.
- (Ỹ2) inf{ sup Ŵ²|G| : σ^{-1}g̃₀ = ∇·G } + |mass(σ^{-1}g̃₀)|.
- (Ỹ3) the ψ-row graph norm of §8.2, applied to σ^{-1}g̃_ψ.
- (Ỹ4–Ỹ6) identical to Y4–Y6, because S = 1 on those rows.
In words: the Ỹ row weight on the interior rows is Ŵ³·r^{-2}·Th^{-3} (k≠0), which includes the e^{2ξ}Th³ row scaling explicitly.

## 3. Consequences [PROVED; each is one line]
Let X be the ASM X (ASM_YNORM §2, unchanged).
(a) Residual: ‖F̃(x̄)‖_Ỹ = ‖F(x̄)‖_Y. This is an identity.
(b) Lipschitz: DF̃(x) − DF̃(x̄) = S[DF(x) − DF(x̄)], because S is x-independent. So
  Lip_{X→Ỹ}(DF̃) = Lip_{X→Y}(DF) = the ASM_YNORM §0 constant: max(1+ℓ₁+m₁, ℓ₂+m₂, 1) + L_ext + L_mix.
  There is NO factor ‖e^{2ξ}‖ or (1+aρ_φ)³. The mid-trunc statement "Lip(DF̃) ≤ (1+aρ_φ)³" is withdrawn. That bound was for the coefficient norm ℓ¹_ρ used as a Y. There it is false as written, because ‖e^{2ξ}‖_{ℓ¹, ρ_x=1} = e^L·(I₀(L)+2ΣI_n(L)) = e^{2L} = R² = 1e4 exactly. This confirms the referee.
(c) NK equivalence: take any approximate inverse Ã of DF̃(x̄), and set A := ÃS. Then
  ‖Ã‖_{Ỹ→X} = ‖A‖_{Y→X},  ‖I − ÃDF̃(x̄)‖_X = ‖I − A DF(x̄)‖_X,  Ã F̃ = A F.
  So the Newton–Kantorovich quantities Y₀, Z₀, Z₁, Z₂ for (F̃, Ã) in (X, Ỹ) EQUAL those for (F, A) in (X, Y). The NK theorem proved in ASM_THEOREM/ASM_NKLEMMA applies verbatim. The zero sets agree because σ ≥ 1/64 > 0.
Hence there is no norm mismatch: the certificate may work with F̃ throughout, provided every norm is evaluated in Ỹ.

## 4. Equivalence constants between Ỹ and the ASM Y, applied to the same vector g̃
- On the sup-weighted rows (Y1 and the Y4/Y5-type rows), for each k:
  ‖g̃‖_Y/σ_max ≤ ‖g̃‖_Ỹ ≤ ‖g̃‖_Y/σ_min = 64‖g̃‖_Y.   [PROVED, sharp constants]
  So 1/σ_max = 1.30e-5 (R = 100), 2.16e-4 (R = 25). The spread is σ_max/σ_min = 4.93e6 (R = 100).
  The unscaled rows have constant 1.
- Y2 (k = 0, div form): there is NO equivalence in general. g̃ = σ∇·G equals ∇·(σG) − G·∇σ, and that is not in divergence form. This does not matter, because only Ỹ2 enters NK, by §3. Do not measure g̃₀ in Y2.
Conclusion: the ASM Y applied to F̃ directly is equivalent, but it costs a factor up to 4.9e6 in the condition number. Use Ỹ, and never Y, on F̃.

## 5. Computability from coefficients (direction ℓ¹_ρ → Ỹ only)
The certificate holds g̃ = F̃(x̄), which is a finite polynomial object (MID_TRUNCATION §4). Since ρ ≥ 1, sup|g̃_k| ≤ ‖g̃_k‖_{ℓ¹_ρ}, and therefore
  ‖g̃_k‖_{Ỹ1} ≤ C₃·‖g̃_k‖_{ℓ¹_ρ},  C_j := sup_{1≤r≤R, φ} Ŵ^j/σ.
- Closed form at φ = 0 (θ = 0, Ŵ² = 1+r): 64(1+r)^{j/2}/r^{1/2}.
- Rigorous upper bound, using Ŵ² ≤ 2(1+r) and σ ≥ r^{1/2}/64: C_j ≤ 64·2^{j/2}(1+r)^{j/2}r^{−1/2} evaluated at its sup over [1, R].
- Values (grid sup = closed form at φ = 0 / rigorous upper bound):
  - C₃: R = 100: 6496 / 18374. R = 25: 1697 / 4800.
  - C₂: R = 100: 646 / 1293.
  - C₁ (ψ-type rows): 90.5 / 128. This is attained at r = 1.
  The grid values are NUMERICAL (a grid, not interval arithmetic). The upper bounds are PROVED.
- Sharper and still rigorous: split ξ into subintervals and bound sup(Ŵ³/σ)·sup|g̃_k| on each cell with interval arithmetic. This is a finite evaluation inside the residual script. No run is proposed here.
- The reverse direction Ỹ → ℓ¹_ρ is NOT bounded (a sup norm does not control ℓ¹ coefficients). The Schur/P–Q algebra of MID_TRUNCATION, which is done in coefficient norms, therefore still needs the transfer constants E_ts/E_st. That is a separate MISSING item. Its target norm is now fixed: Ỹ.

## 6. Status
| piece | status |
|---|---|
| S = diag(σ,σ,1…), σ = r²Th³, the same on the ω and ψ rows | PROVED |
| Ỹ := Y∘S⁻¹, explicit row weights | DEFINED |
| ‖F̃(x̄)‖_Ỹ = ‖F(x̄)‖_Y; Lip_Ỹ(DF̃) = Lip_Y(DF) (ASM_YNORM §0) | PROVED |
| NK quantities invariant under Ã = AS⁻¹ | PROVED |
| equivalence Y/Ỹ: 1/σ_max, 64 (sharp); Y2 not equivalent (not needed) | PROVED |
| coefficient → Ỹ constants C₁, C₂, C₃ (upper bounds) | PROVED; grid values NUMERICAL |
| E_ts/E_st (Ỹ vs coefficient norms for Schur/tails); the ASM Lip ingredients m₁, m₂, L_ext, L_mix | MISSING (other items) |
