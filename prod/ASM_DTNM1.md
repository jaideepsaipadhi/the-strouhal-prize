# ASM_DTNM1 — m₁, m₂: ∂_Ω and ∂²_Ω of the exterior Biot–Savart map M_k, L^∞(Ŵ³) → L^∞(Ŵ) on r=R (item asm-dtn-m-prime)

Pure mathematics. Only closed-form arithmetic and 1-D quadrature of explicit majorants were run (asm_dtnm1_consts.py, asm_dtnm1_consts2.py, asm_dtnm1_final.py; each takes seconds). No MORNING_RUNS entry.
Setting: ν=0.04, R=100, h=1 (so Ŵ³ ≥ 101^{3/2} on r=R, which gives |g| ≤ ε₀‖g‖ with ε₀=9.85e-4, and output weight Ŵ(R,·) ≤ √202). Ω ∈ [0.35, 0.40] (assumed to contain the NK ball).
Reduction (ASM_DTNOM §5, reused): |∂_Ω^j M_k g(θ)| ≤ ∫_{r>R} P(θ,y)|w_j(y)|dy, with P = (|y|²−R²)/(2πR|x−y|²). Here L w₁ = −ikω, L w₂ = −2ik w₁, w_j|_R = 0, L = ikΩ+∂₁−νΔ.

## 1. Why the downstream layer is handled: the whole-plane Oseen-periodic kernel
E(z) = (2πν)⁻¹ e^{z₁/2ν} K₀(κ|z|), with κ = √(1+4iνkΩ)/(2ν). Define δ_k := Re κ − 1/(2ν) = (Re√(1+iε)−1)/(2ν), ε=4νkΩ, so δ_k ≈ νk²Ω². At k=1, Ω=0.35 this gives 1/δ = 204.3, and at Ω=0.382 it gives ≈171 (the "layer length").
- **Lemma E1 (PROVED).** |K_ν(ζ)| ≤ K_ν(Re ζ) for Re ζ>0. Proof: the representation ∫₀^∞e^{−ζ cosh u}cosh νu du. Also K₀(x) ≤ √(π/2x)e^{−x}, and e^{−x}I₀(x) ≤ √(π/8x) (from 1−cosφ ≥ 2φ²/π²). Hence
  **‖E‖_{L¹(R²)} ≤ π/(2δ_k)** (closed form). A quadrature of the exact majorant gives 1.000/δ_k (INDICATIVE, and consistent with the heuristic).
  |E| carries e^{−(|z|−z₁)/2ν}e^{−δ|z|}. The factor e^{−δ|z|} is exactly the dispersive decay that Kato cannot see (the modulus of a complex-coefficient solution). E makes this decay explicit, with no cancellation argument needed.
- **Lemma E2.** ∇E = (2πν)⁻¹e^{z₁/2ν}[ê₁K₀/2ν − κK₁ẑ]. The crude bound |K₀|/2ν + |κ||K₁| gives 2ν‖∇E‖₁ ≤ 642 at k=1 (PROVED, closed form + E₁ integral). A sharper bound splits this as ê₁[(1/2ν−κ)K₀ − κ(K₁−K₀)] + κK₁(ê₁−ẑ), then uses |K₁−K₀|(ζ) ≤ (K₁−K₀)(Re ζ) (cosh rep, cosh u−1 ≥ 0) and ∫2|sin φ/2|e^{−x(1−cos φ)}dφ ≤ min(8, 2√2/x + 8e^{−x}). This gives 2ν‖∇E‖₁ ≈ 15.3 (k=1), 7.9 (k=2). The majorant is proved; its value comes from quadrature (INDICATIVE).

## 2. Cutoff representation (PROVED)
Take a radial χ (smoothstep) with χ=0 for r ≤ R_a and χ=1 for r ≥ R_b. Then L(χw) = χLw + (∂₁χ+νΔχ)w − 2ν∇·(w∇χ). The symbol ikΩ+iξ₁+ν|ξ|² ≠ 0, and χw is polynomially bounded, so χw = E*[…] − 2ν∇E*(w∇χ). Hence
  N₀=‖χω‖₁ ≤ (‖E‖₁a₁ + 2ν‖∇E‖₁a₂)S₀,
  N₁=‖χw₁‖₁ ≤ ‖E‖₁(kN₀ + a₁S₁) + 2ν‖∇E‖₁a₂S₁,
  N₂=‖χw₂‖₁ ≤ ‖E‖₁(2kN₁ + a₁S₂) + 2ν‖∇E‖₁a₂S₂,
where a₁=‖∂₁χ+νΔχ‖₁ ≤ 4R_b + 2πνR_b(3/ℓ+1/R_a), a₂=‖∇χ‖₁ ≤ 2πR_b, and S_j = sup of |ω|, |w₁|, |w₂| on r ≤ R_b.
Near-region sup bounds (Kato + MP, ASM_DTNOM; each re-derived by hand here): S₀ = ε₀ (a constant supersolution). S₁ ≤ (kc_β/2)(2R_b+τ) and S₂ ≤ (k²c_β/4a)(2R_b+τ)², with c_β = ε₀e^{2βR}, τ=2/(β(1−2νβ)), a=1−2ν/τ, and δ'=1 in m(r). The conditions μ(τ(δ'−ν/R)−8ν) ≥ 4a and (μ/2)(τ(δ'−ν/R)−4ν) ≥ 1 are checked. I also re-verified L₀[(p+τ)E_β] ≥ 2E_β, L₀[q²E] ≥ 4aqE, and the m-term.
Final bound: m_j(k) ≤ √202·[S_j(R_b²−R²)/(2R) + (R_b+R)/(2πR(R_b−R))·N_j]. Here ∫P over the annulus equals (R_b²−R²)/(2R) exactly, and P ≤ (R_b+R)/(2πR(R_b−R)) for r ≥ R_b. **Any** choice of β and R_b is valid. The grid only selects parameters, so no grid maximum is involved.

## 3. Numbers (R=100, Ω∈[0.35,0.40])
| k | 1/δ_k | m₁ (a) PROVED | m₂ (a) PROVED | m₁ (b) | m₂ (b) |
|---|---|---|---|---|---|
| 1 | 204 | 9.4e4 | 9.0e7 | 1.6e4 | 1.2e7 |
| 2 | 51 | 4.1e4 | 4.4e7 | 9.4e3 | 8.5e6 |
| 3 | 23 | 2.9e4 | 3.8e7 | 8.0e3 | 9.4e6 |
| 4 | 13 | 2.3e4 | 3.8e7 | 7.4e3 | 1.1e7 |
| 8 | 3.4 | 1.7e4 | 4.8e7 | 7.4e3 | 2.0e7 |
(a) uses the closed-form ‖E‖₁ and ‖∇E‖₁ and is rigorous up to float rounding. (b) uses quadrature of the proved majorants and is INDICATIVE.
Structure: the far (wake) part scales like k/δ_k² ∝ k⁻³ (m₁) and k²/δ_k³ ∝ k⁻⁴ (m₂). For large k the near-field Kato part grows like k (m₁) and k² (m₂). So m₁(k) ≤ A + Bk and m₂(k) ≤ A' + B'k², which must be absorbed by the harmonic weights of X. The k=1 wake term dominates (δ₁⁻² ≈ 4e4, δ₁⁻³ ≈ 8.5e6).

## 4. Status and caveats
- CLOSED (subject to referee): m₁ and m₂ are finite with explicit PROVED bounds, uniform in Ω on the ball. The ASM_DTNOM §5 obstruction ("Kato cannot bound M′") is resolved by the whole-plane kernel E applied to cutoff solutions.
- Size: m₁ ~ 1e4–1e5 enters Lip directly. It is the same order as Λ′ (≈6e3) and multiplies Lip by ~1e4 unless the ψ-rows are down-weighted (the same trade-off as ASM_DTNOM §7). m₂ ~ 1e7 enters Z₂ as r·m₂, which is harmless for r ≲ 1e-8.
- Relies on: the ASM_DTNOM §5 Poisson-kernel reduction (bounded exterior Green function); decay of ω and w_j at ∞ (ω by construction, then w_j from the E-representation); and Ω ∈ [0.35,0.40].
- Slack: ε₀ uses the constant majorant 101^{−3/2} (factor ≤2.8 on the upstream data). The crude ∇E costs about 40× in (a). The S_j barriers are crude (p ≤ 2R_b).
- Possible upgrade (NOT proposed): an interval-arithmetic quadrature would make (b) rigorous (≈6× gain). It only sharpens a bound that is already closed, so it does not meet the MORNING_RUNS bar.
