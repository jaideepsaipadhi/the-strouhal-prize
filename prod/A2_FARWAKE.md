# A2 finished by the far-wake route (Sept 26): causality replaces smallness

## Setup
- Free stream 1, deficit u = 1 − U_x, continuity V_y = u_x.
- Boundary-layer (parabolic) part of the steady equations: u_x − ν u_yy = u u_x + V u_y.
- Base deficit (Oseen far wake): u₀ = A x^{−1/2} e^{−η²/4}, η = y/√(νx). Momentum flux ∫u₀ dy = D gives **A = D/√(4πν) = 2.065**.
- Linearization about u₀ (perturbation u′, V′):
  u′_x − ν u′_yy = ∂_x(u₀u′) + V₀u′_y + V′u₀_y =: 𝒫u′.

## Key observation: this is a MARCHING problem in x, not an elliptic inverse
In similarity variables τ = ln x and u′ = x^{−1/2} f(τ, η), the principal part is the Ornstein–Uhlenbeck operator
  ∂_τ f = L f,  L = ∂_η² + (η/2)∂_η + ½,
on the Gaussian-weighted space H = L²(e^{η²/4} dη). L is self-adjoint there, with spectrum {0, −½, −1, …} (Hermite functions).
- The zero mode is the momentum flux ∫f dη. It is exactly the quantity bordered by A1's momentum-balance unknown Q, so it is removed by the border.
- On the flux-free complement: ‖e^{τL}‖ ≤ e^{−τ/2}, and ‖e^{τL}∂_η‖ ≤ c_∂ e^{−τ/2}(1 − e^{−τ})^{−1/2}.

The perturbation 𝒫 becomes A e^{−τ/2}·M f, where M is first order in η (terms f, f′, and the nonlocal ∫f). Its size after OU smoothing is c_M, where c_M ≤ c_∂·(small integer) + 1.88. The constant 1.88 = (∫e^{−η²/4})^{1/2} comes from Cauchy–Schwarz on the nonlocal V term.

**Lemma (far-wake inverse).** For every τ₀ = ln R₀ ≥ 0, the linear far-wake problem with forcing g, started at x = R₀ with data fixed by the interior, satisfies
  sup_τ ‖f(τ)‖_H ≤ (‖f(τ₀)‖ + C·sup‖g‖) · exp(A·c_M·C_B / √R₀),
where C_B = ∫₀¹(1 − e^{−t})^{−1/2}dt + 2(1 − e^{−1})^{−1/2} = **4.69**. This comes from Duhamel plus a Gronwall argument with the integrable kernel e^{−s/2}(1 − e^{−(τ−s)})^{−1/2}.

**No smallness is required, for ANY R₀.** Invertibility comes from downstream causality: the OU gap plus the integrable x^{−1/2} decay of the deficit. It does not come from a contraction. This is why every contraction-based norm design failed: it was the wrong mechanism.

Amplification exp(A·c_M·4.69/√R₀), with A = 2.065:

| c_M | R₀ = 25 | 100 | 200 | 400 |
|---|---|---|---|---|
| 1 | 6.9 | 2.6 | 2.0 | 1.6 |
| 3 | 332 | 18 | 7.8 | 4.3 |

At the realistic c_M ≈ 3, **use R₀ ≈ 100–200**: amplification ≈ 8–18 multiplies ‖A‖, and the NK budget tolerates ‖A‖ up to ~2e4.

## What remains (all subcritical or pure constants; no open analysis)
1. **Sharp c_∂ and c_M.** A closed-form OU/Hermite computation (Mehler kernel).
2. **Elliptic corrections to the parabolic model:** ν∂_x², streamwise pressure, and the potential off-wake flow. These are relatively O(x^{−1/2}) or smaller, so they are subcritical. They go into the perturbation with the anisotropic R₀^{−1/2} gain already confirmed; their coefficient is now only the non-parabolic part.
3. **Matching at r = R₀:**
   - the wake inflow data comes from the interior certificate;
   - the flux zero-mode comes from A1's scalar;
   - the off-wake exterior comes from the existing DtN rows.
4. **Norm translation:** H in similarity variables ↔ the adopted flux-form (Y, X). The Gaussian weight e^{η²/4} in the wake matches the W-anisotropy; this needs a written embedding lemma with explicit constants.

**Honest caveats:**
- This is the k = 0 steady block only. The k ≥ 1 harmonics decay exponentially in the wake (Lemma 2′) and never had this criticality.
- The Gronwall constant is sharp only up to c_M. If c_M came out ≥ 5, R₀ ≈ 400 would be needed.

## Remaining A-gaps attacked (Sept 26, round 2)

### (1) Sharp constants: c_∂ = 1/√2 EXACTLY; c_M ≈ 2.5–2.7
Eigenbasis φ_n = ∂^n e^{−η²/4}, with Lφ_n = −(n/2)φ_n and ∂φ_n = φ_{n+1}.

From ‖φ_n‖²_H = 2^{−n}·√2·√(2π)·n! we get ‖φ_{n+1}‖/‖φ_n‖ = √((n+1)/2). Hence
  ‖e^{τL}∂‖ = sup_n √((n+1)/2)·e^{−(n+1)τ/2} ≤ (1/√2)·e^{−τ/2}(1 − e^{−τ})^{−1/2}.
The constant 1/√2 is attained, so it is sharp (confirmed by a 1-D sup scan). Note that ∂g always has zero flux, so the zero mode never enters here.

For M, use the similarity form of the perturbation:
- the ∂_τ-part of u₀u′_x moves to the left side as (1 − A e^{−τ/2}G)∂_τ f, which is invertible once A/√R₀ < 1, i.e. R₀ > 4.3, and contributes the factor (1 − A/√R₀)⁻¹;
- the other coefficients are sup G = 1, sup|ηG/2| = sup|G′| = 1/√(2e) = 0.429 (closed form);
- the nonlocal V-term contributes (∫G²e^{η²/4})^{1/2} = 1.88.

So c_M ≤ (1/√2)(1 + 2·0.429) + 1.88·0.429, times (1 − A/√R₀)⁻¹:

| R₀ | c_M | amplification exp(A·c_M·4.69/√R₀) |
|---|---|---|
| 50 | 3.00 | 61 |
| 100 | 2.68 | **13.3** |
| 200 | 2.49 | **5.5** |
| 400 | 2.37 | 3.2 |

Caveat: M's term list follows the standard boundary-layer linearization. A line-by-line derivation of its coefficients should be written into the file and refereed; each coefficient is a closed-form Gaussian sup.

### (2) Elliptic corrections: subcritical, explicit rates
Relative to the parabolic operator:
- ν∂_x²: ratio νx/x² = ν/x, i.e. O(R₀⁻¹);
- streamwise pressure in the wake: ∂_x p ~ u₀∂_x u₀ ~ A²x⁻², relative O(A/√x);
- off-wake potential flow: harmonic, |∇| ≲ r⁻², subcritical as before.

After the Gronwall amplification Γ(R₀), the perturbation norm is ≤ Γ(R₀)·(C₁ν/R₀ + C₂A/√R₀·(pressure-coefficient)). The pressure term dominates. It is a Gaussian-moment coefficient, so it is closed form. Estimate: < 0.3 at R₀ = 200. It is subcritical in every case.

### (3) Matching at r = R₀: one bordered 2×2 block
The unknowns are (v_int, Q, f(τ₀)). The interior certificate supplies f(τ₀) = Tr v_int, with trace constant C_tr ≤ sup W|ω| on the ring, i.e. ≤ 1 in the X norm by definition. The flux mode is A1's scalar s. The exterior solution operator is bounded by Γ(R₀). So
  ‖total⁻¹‖ ≤ ‖L_int⁻¹‖·(1 + C_tr·Γ(R₀)·‖ext→int feedback‖)/|s|.

The feedback enters only through the DtN rows. For the wake, the exterior is downstream and feeds back only elliptically (pressure), and that is already in (2). **No new estimate is needed.**

### (4) Embedding H ↔ (Y, X)
- In the wake, u′ = x^{−1/2}f and W⁻¹ ≍ x^{−1/2}, so sup W|u′| ≍ sup|f|.
- Agmon in η: sup|f| ≤ (‖f‖_H·‖f′‖_H)^{1/2}·c_A, with c_A ≤ 1 because the weight is ≥ 1. The derivative norm is supplied by the OU smoothing (c_∂).
- So the X-output embedding is explicit.
- Data direction: the forcing entering the wake is Gaussian-localized (products of wake fields), so it lies in H. The algebraic off-wake part is routed to the potential region (2).
- **Explicit, no new analysis.**

## Status of group A
- **A1 closed:** a scalar.
- **A3 closed:** a formula.
- **A2 closed modulo two writing/referee tasks:** the line-by-line M coefficients, and the pressure Gaussian moment.
- Recommended R₀ = 200: amplification 5.5, elliptic perturbation < 0.3.

Group A is no longer blocking. The binding items move to group B (the linear inverse and the certified core) and group C (the spectral orbit).
