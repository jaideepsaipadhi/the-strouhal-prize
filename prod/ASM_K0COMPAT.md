# ASM_K0COMPAT — velocity compatibility of the k=0 exterior block P_ee (asm_k0compat_, round 1, awaiting referee)
Pure math. The only computation was asm_k0compat_check.py (sympy, a few seconds). It checks the moment formula (M) for n=1,2,3 (ODE residual 0, ψ(R)=0, β identity exact) and evaluates the constants in §4. No MORNING_RUNS entry.
Setting: k=0, E={r>R}, Γ={r=R}, sector Fix(S) (ASM_R7_PARITY, VERIFIED in symmetry.py). In this sector ω₀ and ψ₀−r sinθ are ODD in θ, so only sin nθ modes occur. Interface Cauchy data: α=ψ₀|_Γ−R sinθ, β=∂_rψ₀|_Γ−sinθ. Convention: Δψ=−ω.

## 1. Circulation, the ψ₀ constant, and the gauge are automatic in Fix(S) [PROVED]
- The θ-mean of any odd function is 0. So for every r: ∮ω₀ dθ=0, the circulation ∮∂_rψ₀ r dθ=0 (Γ_R=Γ_∞=0), and the mean of ψ₀ on r=R is 0. The log r and constant exterior modes are absent.
- The constant value of ψ₀ on the wall r=1 is 0, because ψ₀ is odd and the wall meets θ=0. This agrees with ASM_R7_GAUGE: the R1/R3 residuals are structurally 0 at k=0.
- Green's identity with h=1 or h=log r gives only 0=0 in this sector. No compatibility condition comes from n=0.

## 2. The complete set of compatibility conditions: moments n≥1 [PROVED]
Given ω on E, a velocity field in E exists that matches the full velocity trace (α,β) and has u−e₁→0 iff, for each n≥1,
  (M)  β_n = −(n/R)α_n + R^{n−1}∫_R^∞ s^{1−n} ω_n(s) ds,   where ω_n=(1/π)∫ω sin nθ dθ.
Proof. The exterior Dirichlet Green function of the mode ODE is G_n(r,s)=(1/2n)[(r_</r_>)^n−(R²/rs)^n], and ∂_rG_n(R,s)=R^{n−1}s^{−n}. Uniqueness uses the fact that ψ_pert−(decaying part) is o(r^n) for n≥1: the Oseen far field has ψ_pert=O(1) (sink/wake jump Q/2 on either side). Checked symbolically. (M) is the Biot–Savart moment identity ∫_E ω h_n = boundary terms, with h_n=r^{−n}sin nθ. The terms at ∞ vanish for n≥1 because |u|~r^{−1} off the wake and ~r^{−1/2} across a width √r.
(M) is exactly the "Biot–Savart contribution of the exterior ω" that D3_EXTERIOR line 160 identified as missing from the k=0 ψ row (the D3 error of 17–33). So the k=0 ψ-DtN row MUST be (M), not the pure harmonic −(n/R)α_n.

## 3. Is P_ee (ω|_Γ=0) the operator the k=0 ω-DtN row assumes? [PROVED, with one fix]
(a) ω-part: consistent. For the scalar e₁-Oseen L=∂₁−νΔ, the decaying solution with trace φ is unique (MP plus decay; constants are L-harmonic but are excluded by ω→0) and exists (Lemma C barrier). Explicitly, ω=e^{ar cosθ}Σc_nK_n(ar)sin nθ. So Λ₀=P_ie P_ee⁻¹P_ei holds with P_ee = the Dirichlet-homogeneous problem of ASM_K0CYL §4. The ω-trace condition ω|_Γ=0 is CORRECT and needs no change. It is also the only admissible choice, because the no-slip condition does not give an ω trace (K0CYL §2).
(b) Velocity inside P_ee: INCONSISTENT as written in ASM_OSEENDTN §1, where v[ω]=∇^⊥Δ⁻¹(ω1_E) is the whole-plane Biot–Savart. The true exterior velocity is
  v = ∇^⊥(G_E^D ω) + ∇^⊥H[α]    (G_E^D = exterior Dirichlet Green function with ψ|_Γ=0; H[α] = decaying harmonic extension of α).
The whole-plane BS equals G_E^D ω + H[ψ_wp|_Γ]. So its error is ∇^⊥H[ψ_wp[ω]|_Γ−α], which is a spurious harmonic multipole field that is not zero in general.
FIX (adopted): inside P_ee (or in its flux data v ω̄₀), use v_E[ω]:=∇^⊥G_E^D ω, which has ψ|_Γ=0 and is the velocity analogue of ω|_Γ=0. Move ∇^⊥H[α] into P_ei, where it is driven by the interface ψ unknown. Close the k=0 ψ-row by (M). With this fix, P_ee, the ω-DtN row and the ψ-DtN row come from one exterior problem, and the Schur/DtN identity Λ=P_ie P_ee⁻¹P_ei holds for the coupled (ψ,ω) k=0 system.
(c) Redo of (R) (ASM_K0CYL): (R) is a statement about the scalar ω-problem. Its trace condition (φ=0 for P_ee) was already correct, so (R) and e₀ ≤ C_ΦC_tot(1+C_D) ≈ 4.95e6 (R=200) STAND UNCHANGED. The fix in (b) affects only what goes into g (the u ω̄₀ term now uses v_E+H[α]), and that term was already the non-closing N57V/E_{n0} item.

## 4. Can the moment row (M) be bounded in the adopted norms? [PROVED both ways]
X₀ = sup W|ω₀| (R-b e-component). Using |ω_n(s)| ≤ (e/π)∫dθ/W ≤ √2·e·s⁻¹·asinh√(2s):
- n≥2: |R^{n−1}∫s^{1−n}ω_n| ≤ √2·e·[ln(1+2√2)+½ln R+1/(2(n−1))]/(n−1). At R=200 this is 6.35e (n=2) and 3.00e (n=3), and it decays like 1/(n−1). PROVED. (For Ŵ in place of W the bound grows like √R. It is finite but worse.)
- n=1: UNBOUNDED on X₀. Take the odd test function ω=sgn(x₂)/W in the wake. Then ω₁(s)~c/s, so ∫ω₁ds diverges logarithmically. PROVED.
  For actual Oseen solutions ω₁(s)≈Q/(πs²) (Q = drag flux, ∫ωx₂dx₂=Q), so the moment converges. The n=1 row is therefore finite on the solution set but not bounded by the X₀ norm.
- Proposed closure for n=1 [ARGUED, constant MISSING]: bound it by duality on the data, M₁(P_ee⁻¹∇·g)=−⟨g,∇ζ⟩, where ζ solves the adjoint L*ζ=r⁻¹sinθ·1_E, ζ|_Γ=0. The adjoint wake runs upstream, where W²~r·2r. If |∇ζ|≤C_ζ/(1+r), then |M₁| ≤ C_ζ·G·∫W⁻²r⁻¹dA<∞ (the integrand is ~r^{−3/2} after the θ-integral). Alternatively, add ω's n=1 moment (one real scalar) as an explicit NK unknown, bordered by (M) for n=1.

## 5. Status
| piece | status |
|---|---|
| circulation, ψ₀ wall constant, θ-mean ψ₀ ≡ 0 at k=0 | PROVED (parity, Fix(S)) |
| compatibility ⇔ moments (M), n≥1; formula checked symbolically | PROVED |
| ω|_Γ=0 in P_ee matches the k=0 ω-DtN Λ₀ (same scalar e₁-Oseen Dirichlet problem) | PROVED |
| whole-plane BS v[ω] in P_ee (ASM_OSEENDTN) inconsistent; fix v_E=∇^⊥G_E^Dω, with H[α] in P_ei | PROVED/FIXED |
| (R) of ASM_K0CYL and e₀≈4.95e6 | unchanged (trace was already right) |
| moment row n≥2 bounded on X₀ (6.35e at n=2, R=200) | PROVED |
| moment row n=1 unbounded on X₀ | PROVED; closure via adjoint (C_ζ MISSING) or a bordered scalar |
Files: ASM_K0COMPAT.md, asm_k0compat_check.py.
