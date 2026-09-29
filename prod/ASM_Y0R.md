# ASM_Y0R: k=0 Y0 row redesign using a wake-scale Hölder row (asm_y0r_, round 1, awaiting referee)
This is pure math. The only computation was a <1 s evaluation of the closed-form constants in §3. There is no MORNING_RUNS entry.
Notation follows ASM_U0S2 and N57V: W² = (1+r)(1+s), s = |x|−x₁, E = {r ≥ R}, and u = ∇^⊥ψ₀.
Starting point: ASM_U0S2 uses the Lamb gauge G′ = −(u·∇u)^⊥ with seminorms (A₁, A₂, D₁, D₂). That gives Lip ≤ 4, but D₁ is short by exactly one factor ln r. RBWB and optA/optB are closed and are not reopened here.

## 1. Where the last log comes from [PROVED at kernel level]
The log has two sources, and both come from dyadic scales 1 ≤ ρ ≤ √r around x:
- (a) The Φ-block: ∂₁u₁ ⊃ ∂₁Φ*G₂. For z₁ > 0 the slice mass of Φ is exactly constant (1/a), so ∫∂₁Φ(z₁,z₂)dz₂ = 0. The bound on |∂₁Φ| alone still gives Σ_dyadic O(1/L), which is log L/L. This works only if G₂ oscillates in y₂ on every scale √z₁ ∈ [1, √L].
- (b) The E-part: ∂∂E is a Calderón–Zygmund kernel with zero angular mean. Data of the form sign(z₁z₂)·W⁻² on the annuli 1 ≤ ρ ≤ √L again gives log L/L. For ρ ≥ √L the anisotropic decay of W⁻² already gives O(1/L).
Both mechanisms need data that is rough at scales between 1 and √r. The unit-scale C^α row in the current Y₀ does not rule this out. That is exactly why U0S2's adversarial alignment exists.

## 2. The redesign: a wake-scale Hölder row [DEFINITION]
For a weight κ, write h(y) = √(1+r_y) and define
  [f]_{κ} = sup over pairs y, y′ in E with |y−y′| ≤ h(y) of κ(y)|f(y)−f(y′)|·(h(y)/|y−y′|)^α,   with 0 < α < 1.
This row implies the unit-scale C^α_κ row, so it is stronger, and it is parabolic-consistent: wake profiles vary on the scale √r.
- Y₀ = inf over G with g₀ = ∇·G on E of ( sup W²|G| + [G]_{W²} ). The Lamb gauge of U0S2 §2 is kept.
- X (k=0 exterior velocity rows) = A₁, A₂, D₁, D₂ as in U0S2, plus H₁ = [∂₁u]_{W²} and H₂ = [∂₂u]_{W²(1+r)^{−1/2}}. The e-row and a₀ are not used in the j=0 row.

### How the new row kills the log
- (a) Subtract the slice value, which is allowed because the slice mass of ∂₁Φ is exactly zero for z₁>0. The remaining term is bounded by the Gaussian kernel bound |∂₁Φ(z)| ≤ C z₁^{−3/2}e^{−cz₂²/z₁} for z₁ ≥ 1:
  ∫_1^{L/2} ∫|∂₁Φ(z)|·min(1,(|z₂|/√L)^α) dz₂ dz₁ · W⁻² ≤ C′ L^{−α/2} ∫_1^{L/2} z₁^{−1+α/2} dz₁ · W⁻² ≤ (2C′/α)·W⁻².
  So there is no log. The z₁<0 part is exponentially localised, and z₁ ≥ L/2 is O(1/L) as in U0S2.
- (b) The zero angular mean gives |∫_{ann ρ} ∂∂E(z)G(x−z)| ≤ C ρ^{−1}(ρ/√L)^α W⁻² dρ. Summed over 1 ≤ ρ ≤ √L this gives (C/α)W⁻², with no log.
- Status: PROVED given the Gaussian kernel bound for ∂₁Φ. That bound is the standard 2D Oseen asymptotics and is used in N57V/N57B, but no explicit C, c has been extracted here. Constants scale like 1/α. The off-axis points x (s ≳ 1) are only sketched; the same two cancellations apply.

## 3. The j=0 monomial lands in Y₀ [PROVED, explicit, R-independent up to R ≥ 50]
Weight comparability over |y−y′| ≤ h(y), y ∈ E:
- (1+r′)/(1+r) ≤ (1+R)/(1+R−√(1+R)).
- √s is exactly (2|x|)^{−1/2}-Lipschitz, since |∇s|² = 2s/|x|. Hence |√s′−√s| ≤ c₀ := √(1+R)/√(2(R−√(1+R))), and (1+s′)/(1+s) ≤ 1 + (c₀² + c₀√(c₀²+4))/2.
- Combined: c_W ≤ 2.470 (R=50) and 2.210 (R=200). With the extra (1+r)^{±1/2} factor, c* = c_W·√((1+R)/(1+R−√(1+R))) ≤ 2.664 (R=50) and 2.292 (R=200). These come from exact closed forms, evaluated numerically.
- Hölder of u follows from D, because |Δ| ≤ h. We get [u₁]_1 ≤ c*(D₁+D₂) and [(1+r)^{1/2}u₂]_1 ≤ c*(D₁+D₂). This uses ∂₂u₂ = −∂₁u₁ and |∂₁u₂| ≤ D₁W⁻² with |Δ|√r ≤ 1+r. The previous failure with streamwise steps of size r does not occur, because steps are only of size √r.
- Product rule: [fg]_{κ₁κ₂} ≤ c*[f]_{κ₁}|g|_{κ₂} + |f|_{κ₁}[g]_{κ₂}.
- Result: in the max-norm on (A₁, A₂, D₁, D₂, H₁, H₂), with Y₀ = sup + Hölder, the symmetrised j=0,k=0 Lip coefficient is ≤ 4(1+2c*). That is **≤ 25.3 at R=50 and ≤ 22.3 at R=200**. The sup part alone is 4, as in U0S2.

## 4. Boundedness of the Oseen solve A: Y₀ → X [ESTIMATED; constant MISSING]
- A₁, A₂, D₂: as in U0S2 §4, estimated. A₂'s ∂E half is still MISSING.
- D₁: §2(a,b) remove the only identified obstruction. There is no known counterexample left: U0S2's adversary is excluded by [G]_{W²}.
- H₁, H₂: difference-kernel versions of the same two cancellations, estimated. Caution: at the scale √r the drift a∂₁ dominates, so plain rescaled Schauder does NOT apply. The argument has to be kernel-based.
- N2 (the physical residual lies in Y₀): plausible, because smooth self-similar wake fluxes vary on the scale √r. Not checked.

## 5. L_ext
L_ext(j=0) ≤ ‖A‖_{Y₀→X}·4(1+2c*) = 25.3·C_A (R=50) and 22.3·C_A (R=200). This adds to the accepted j≠0/±1 parts, 1.40 (R=50) and 0.090 (R=200) from optB/RBW. **C_A is finite (estimated) but has no rigorous value.** So no numeric L_ext is delivered. No obstruction was found.

## 6. Open items
1. A rigorous C_A: explicit Gaussian constants for ∂₁Φ and ∂∂Φ (from K₀ asymptotics), and region-by-region sums, off-axis included.
2. A₂'s ∂E half (carried over from U0S2).
3. The H-rows through the Oseen kernel (a kernel-based difference estimate), and the cylinder/Γ_R trace in the Hölder row.
4. N2 for the forward residual in the new Y₀.
5. The Γ_R boundary term of the Lamb gauge (U0S2 open item 3).
