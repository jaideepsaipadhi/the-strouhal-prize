# ASM_K0DTN — explicit constant for the inhomogeneous k=0 ψ-DtN row; circulation/ψ₀-on-Γ check (item asm-k0-dtnrow, round 1, awaiting referee)
Pure math. Only computations: asm_k0dtn_consts.py, asm_k0dtn_ctheta.py (quadrature, <5 s). No MORNING_RUNS entry.
Builds on ASM_K0COMPAT (accepted w/ caveats); does not repeat it. Weight: R1-adopted UNCAPPED W² = (1+r)(1+r−x₁) on k=0 (ASM_R1ADOPT), e = sup_E W|ω₀|, G = sup W²|g|. Convention Δψ = −ω, L = ∂₁ − νΔ.

## 1. Circulation / ψ₀-on-Γ compatibility check [PROVED; re-checked]
In Fix(S) the k=0 fields ω₀, ψ₀ − r sinθ are θ-odd (ASM_R7_PARITY). Hence on every circle: ∮ω₀ = 0, circulation ∮∂_rψ₀ r dθ = 0, mean_Γ ψ₀ = 0; wall constant ψ₀(1,·) = 0 (odd function vanishing at θ=0). Green with h = 1 and h = log r gives 0 = 0: there is NO n=0 row and no log r / constant exterior mode. The k=0 ψ-row is exactly the family n ≥ 1 below. Consistent with ASM_R7_GAUGE (R1/R3 residuals structurally 0 at k=0) and with the asm-r7-gauge sigma_min ≥ 0.0188 finding. Status: compatibility check PASSES.

## 2. The row
  ρ_n := β_n + (n/R)α_n − m_n[ω₀] = 0,  m_n[ω] = R^{n−1}∫_R^∞ s^{1−n} ω_n(s) ds,  n ≥ 1   (ASM_K0COMPAT (M)).
Inhomogeneous part = m_n. Constants below bound m_n.

## 3. Mode bound, re-derived for uncapped W [PROVED — closes K0COMPAT caveat 1 and caveat 3]
1−cosθ = 2sin²(θ/2) ≥ 2θ²/π² on |θ| ≤ π, so ∫_{−π}^{π}dθ/√(1+s(1−cosθ)) ≤ 2∫_0^π dθ/√(1+2sθ²/π²) = (2π/√(2s))·asinh√(2s). Hence
  |ω_n(s)| ≤ (e/π)(1+s)^{−1/2}·(2π/√(2s))asinh√(2s) ≤ √2·e·s^{−1}·asinh√(2s).
The constants are for uncapped W (R1). Capped Ŵ is not used on k=0 rows.

## 4. n ≥ 2: explicit constants [PROVED; quadrature of an explicit 1-D integral]
|m_n| ≤ K_n(R)·e, with K_n(R) = √2 R^{n−1}∫_R^∞ s^{−n} asinh√(2s) ds (exact quadrature, smaller than K0COMPAT's closed-form 6.35):
| R | K_2 | K_3 | K_4 | (Σ_{n≥2} K_n²)^{1/2} |
|---|---|---|---|---|
| 50 | 4.945 | 2.296 | 1.492 | 6.107 |
| 100 | 5.435 | 2.541 | 1.655 | 6.733 |
| 200 | 5.924 | 2.786 | 1.818 | 7.361 |
Row norm (K0COMPAT caveat 2): the ψ-interface row is to be measured in ℓ²_n (equivalently L²(Γ, dθ/π)). Then ‖(m_n)_{n≥2}‖_{ℓ²} ≤ 7.361·e at R = 200 (sum truncated at n = 4000; the tail is Σ K_n² with K_n ~ ln(8R)/(√2 (n−1)), < 1e-3 relative). A sup-in-θ row would lose a log N factor. So ADOPT ℓ² for the k=0 ψ-row.

## 5. n = 1: explicit constant in the DATA norm [identity PROVED; constant PROVED modulo the Γ-corrector χ_Γ]
(a) Identity. h₁ = x₂/r² = r^{−1}sinθ is harmonic, and m_1 = ∫_R^∞ω₁ds = (1/π)∫_E ω h₁ dA.
(b) KEY OBSERVATION. The polar angle θ satisfies ∂₁θ = −x₂/r² = −h₁ and Δθ = 0. So L*θ = (−∂₁ − νΔ)θ = h₁ EXACTLY. The adjoint corrector of K0COMPAT §4 is the angle itself, and C_ζ is no longer a free unknown. Put the 2π branch cut on the UPSTREAM ray (θ = ±π), which is where the adjoint transport goes. The jump is then resolved by a parabolic layer χ_up that solves L*χ_up = 0 off the ray. Its profile is monotone across the ray, so ∫|∂₂χ_up|dx₂ ≤ 2π on each vertical line. Then ζ = θ + χ_up + χ_Γ, where χ_Γ solves L*χ_Γ = 0 in E with χ_Γ = −(θ+χ_up) on Γ, so that ζ|_Γ = 0.
(c) With ω = P_ee⁻¹(∇·g) and trace φ = ω|_Γ:
  π·m_1 = −⟨g, ∇ζ⟩_E − ν∫_Γ φ ∂_nζ.
The g·n ζ and ζ∂_nω boundary terms vanish because ζ|_Γ = 0.
(d) Bounds. |∇θ| = 1/r, and ∫_{−π}^{π}dθ/(1+r(1−cosθ)) = 2π/√(1+2r) exactly. So
  C_θ(R) := ∫_E W^{−2} r^{−1} dA = ∫_R^∞ 2π/((1+r)√(1+2r)) dr = 1.246 / 0.885 / 0.627  (R = 50/100/200).
For the layer, W² ≥ (1+r)(1+2r)·(1−o(1)) upstream, and the layer total variation is ≤ 2π. This gives ≤ 2π∫_R^∞dr/((1+r)(1+2r)) = 0.062 / 0.031 / 0.016.
  ⇒ |m_1| ≤ (1/π)[(C_θ + C_lay)·G + C_Γ(ν,R)·(G + sup_Γ|φ|)]
     = 0.416·G / 0.292·G / 0.205·G  (R = 50/100/200)  + (1/π)·C_Γ-term.
The first bracket is PROVED except for the o(1) in the layer's W lower bound (the layer half-width is √(ν r) ≪ r, relative error O(r^{−1/2})). Treat that bracket as ESTIMATED to ±10%.
(e) χ_Γ: bounded by the maximum principle, |χ_Γ| ≤ π. Explicitly χ_Γ = e^{−ar cosθ}Σ c_n K_n(ar) sin nθ with a = 1/(2ν), and c_n comes from the Fourier series of the trace of θ + χ_up, θ = Σ 2(−1)^{n+1}sin nθ/n. Off the upstream ray it decays like e^{−ar(1+cosθ)}. Upstream it forms a second layer of the same type, but the ∫|∇χ_Γ|W^{−2} constant and ∂_nχ_Γ on Γ are NOT evaluated. So C_Γ is MISSING. It is a single explicit Bessel series, so it is a closed-form item, not a run.
(f) Consequence. The n=1 row is bounded in the data norm (G, φ), not in X₀. This matches K0COMPAT §4, where it is unbounded on X₀. Recommended assembly: carry m_1 through A's k=0 exterior block as the functional −(1/π)[⟨g,∇ζ⟩ + ν∫φ∂_nζ] applied to the Y-data. No bordered scalar is needed. The bordered-scalar option (referee's preference) remains a fallback, and its border entry is exactly this functional.

## 6. Status
| piece | status |
|---|---|
| no n=0 row; circulation, mean ψ₀ on Γ, and wall constant vanish (Fix(S)) | PROVED, check passes |
| mode bound for uncapped W | PROVED (closes caveats 1, 3) |
| n≥2 constants K_n(R); ℓ² row constant 6.11/6.73/7.36·e | PROVED (1-D quadrature) |
| row norm = ℓ²_n | ADOPTED (closes caveat 2) |
| n=1 identity and L*θ = h₁ (exact adjoint) | PROVED |
| n=1 constant 0.416/0.292/0.205·G + C_Γ | bulk PROVED/±10% ESTIMATED; C_Γ MISSING |
Remains: C_Γ (Bessel series for χ_Γ, including ∂_nχ_Γ on Γ); a rigorous version of the layer W lower bound; K0COMPAT caveat 5 (re-audit of numerics that used the whole-plane BS) is untouched.
Files: ASM_K0DTN.md, asm_k0dtn_consts.py, asm_k0dtn_ctheta.py.
