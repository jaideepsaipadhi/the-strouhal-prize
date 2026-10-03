# 290. REG-𝒪: upper bound on ‖X‖ into θ_𝒪H²_A(𝒪) at θ_𝒪 = 30.646

Inputs: 285 (+Referee v62), 276 §2.1 step 5, 105 §2 (Y_e, X_e) and §5.5 (Z₂), 260 §2 (𝒪 ⊂ [20, 50]), ledger v29 item 40 (I_Ω = [0.4355, 0.4375]).
Script: `scripts/a290/reg_o.py` → `reg_o.log` (python-flint arb, 80 bits, about 2 s).
Conventions, stated because 105 does not fix them:
- H²_A(𝒪) is the Fourier-weight norm (1+|ξ|²)|û|, restricted to 𝒪.
- 𝒪 = {20 ≤ r ≤ 50}, so |𝒪| = 2100π.
- Harmonic weights are the same on Y_e and X_e, so per-k bounds suffice.
- ν = 2/65, λ_𝒪 = 0.4, M₀ = 2490, θ_𝒪 = νλ_𝒪M₀.

## 0. Verdict
| item | result | status |
|---|---|---|
| (A) loc class → θ_𝒪H²(𝒪), k ≠ 0 | M_REG(k) = θ_𝒪 s(|k|Ω)/λ_𝒪 = M₀·νs(a). The sup is at k = 1: **1.5631e4 = 6.278 M₀**. It tends to M₀ as k → ∞ (1.0083 M₀ at k = 26) | **PROVED (arb)** |
| (B) loc class, k = 0 | The whole-plane symbol is unbounded (ξ → 0 along ξ₂). The local L¹–L^∞ route gives C_H2(0) ≤ 7075.94, so **M_REG(0) ≤ 5.4213e5 = 217.7 M₀** | **PROVED (arb), crude** |
| (C) flux class → H²(𝒪) | **Unbounded (∞)**: sup-weighted G controls no derivative of ∇·G. Only the band slot (276/285, which carries ‖∇·G‖_{L²}) is bounded | **REG-𝒪 as posed is FALSE.** Norm repair needed (§3) |
| N-part of a loc datum (ring → N, FORCE) | not addressed here | OPEN (105 item FORCE) |
| Z₂ | The e-row of ‖A‖ scales by M_REG/M₀. Z₂ is ×(6.28)² ≈ 39.4 excluding k = 0, ×(217.7)² ≈ 4.74e4 including it, and ∞ until (C) is repaired | REDUCED / BLOCKED |
| K* = 1.394e6 (W2) / 2.170e6 (W0) [v68 DTN: 1.5175e6 / 2.3658e6] | **Unchanged.** The x·y gate reads the c-row and Δw only. The flux slot is normalised by M₀ ≤ M, as the 285 Referee note says | REDUCED (as before) |
| Exterior threshold | **Does not change.** REG-𝒪 enters Z₂ only, which moves the Y₀ target (§4) and not K* | — |

## 1. (A) Loc class, k ≠ 0 [PROVED]
Setup:
- u_k = P f̂/m with m = i(a+ξ₁) + ν|ξ|² and a = |k|Ω. Leray's |P| ≤ 1.
- The data are extended by 0, and ‖u‖_{H²(𝒪)} ≤ the whole-plane norm.
- So ‖u_k‖_{H²(𝒪)} ≤ s(a)‖f‖_{L²(𝒪)}, where s(a) := sup_ξ (1+|ξ|²)/|m|.

Bounding s(a) at fixed ρ = |ξ|:
- For ρ ≥ a, the minimum of |m| is νρ², reached at ξ₁ = −a.
- For ρ < a, the minimum is √((a−ρ)² + ν²ρ⁴).
- On ρ ≥ a the bound (1+ρ²)/(νρ²) is decreasing, with value (1+a²)/(νa²) at ρ = a.
- On [0, a) the script runs an arb branch-and-bound.

**s(a) is non-increasing in a.** If a < a′, then g_{a′}(ρ) ≤ g_a(ρ) for every ρ: the case ρ < a is monotone in the denominator, and the case a ≤ ρ < a′ uses νρ² ≤ |m|. So sup over k ≥ 1 is attained at k = 1 with Ω = Ω_lo = 0.4355.

| k | 1 | 2 | 3 | 5 | 8 | 26 | 100 | ∞ |
|---|---|---|---|---|---|---|---|---|
| νs(a) = M_REG/M₀ | 6.2773 | 2.3204 | 1.5873 | 1.2118 | 1.0831 | 1.0083 | 1.0010 | 1 |

The analytic form is νs ≈ 1 + 1/a², which matches. At k → ∞ it gives exactly 285's lower bound, so 285's lower bound is sharp for high k. The low harmonics are where M₀ is not enough.

## 2. (B) Loc class, k = 0 [PROVED, crude]
At k = 0, |m| ~ νξ₂² as ξ → 0, so loc L² → whole-plane H² is unbounded. Split the frequencies at |ξ| = 1.
- **High part, |ξ| ≥ 1.** The symbol is ≤ 2/ν.
- **Low part, |ξ| < 1.** Use
  ‖u_low‖_{H²(𝒪)} ≤ |𝒪|^{1/2} sup_x(…) ≤ |𝒪|^{1/2}(2π)^{−2}∫(1+|ξ|²)|f̂|/|m|,
  and |f̂| ≤ ‖f‖_{L¹} ≤ |𝒪|^{1/2}‖f‖_{L²}.
- **Angular integral.** ∫_0^{2π}dφ/√(cos²φ + b²) ≤ 2π asinh(1/b), using cos φ ≥ (2/π)(π/2 − φ).
- Hence the low part is ≤ |𝒪|(2π)^{−2}·2π∫_0^1(1+ρ²)asinh(1/(νρ))dρ. This integral has a closed form.

Total: C_H2(0) ≤ 2/ν + 7.01e3 = **7075.94**, and M_REG(0) = θ_𝒪C/λ_𝒪 ≤ **5.42e5**.

The bound is crude: it puts sup-norms on the whole annulus. The k = 0 mode is better routed through 07's inverse (local Oseenlet, with the log growth handled in N). That refinement is OPEN, and the realistic gain is ×10–100.

## 3. (C) Flux class: no bound exists [PROVED, counterexample]
Take G = φ(x)e₁sin(Nx₁) with φ a bump in 𝒪. Then n(G) = O(1) uniformly in N, f = ∇·G has |f̂| ~ N on |ξ| ~ N, and the H²-symbol from G to u is |ξ|(1+|ξ|²)/|m| ~ |ξ|/ν. So

  ‖Xf‖_{H²(𝒪)} ≳ N/ν → ∞.

Hence ‖X‖_{Y_e→X_e} = ∞ for the norms as defined in 105 §2. The finite M₀ never controlled the H² slot on the flux class.

**Repair (definition, not yet adopted).** Add to the flux-class cost the term (2θ_𝒪/(νM₀))·‖∇·G‖_{L²(𝒪)} = 2λ_𝒪‖∇·G‖_{L²(𝒪)}, on all k, exactly as 285 did on the band. Then (A)/(B) bound the H² part, at the cost of extra e-row Δw wherever flux data touch 𝒪.

The alternative is an interior (Caccioppoli) estimate on 𝒪 ⋐ 𝒪⁺ from N(u) together with ‖f‖_{L²(𝒪⁺)}. That needs explicit Oseen interior constants with pressure, and is OPEN.

Every consumer that feeds flux data into 𝒪 must be checked against the repair. The known ones are E_ee loc/flux (260 §2.3, which uses the loc slot below r = 50, so it is fine) and Y₀^e. Not yet audited.

## 4. Propagation
- **Z₂.** 105 §5.5 gives ‖A‖ ≥ θ_Xθ⁻¹‖X‖_{Y_e→X_e}. With the repair and the bounds here, ‖X‖_{H² part} ≤ max_k M_REG(k).
  - Excluding k = 0 (if k = 0 is routed via 07): ×6.28 over M₀, so Z₂^e is ×39.4.
  - Including the crude k = 0: ×217.7, so Z₂^e is ×4.74e4.
  - The admissible Y₀ (2Z₂Y₀ < (1−Z₀−Z₁)²) shrinks by the same factor whenever the e-row dominates ‖A‖.
- **The 276/285 flux slot is unchanged.** It is normalised by M₀ and needs only M₀ ≤ M, which still holds, since M_REG ≥ M₀.
- **K\*: 1.394·10⁶ (W2) / 2.170·10⁶ (W0), unchanged.** (v68 DTN: 1.5175·10⁶ / 2.3658·10⁶, 316.) The exterior threshold does not move.

## 5. Honest status
- REG-𝒪 upper bound, loc class: **PROVED (arb)**. For k ≥ 1 it is 6.28 M₀ = 1.563e4, and for k = 0 it is 5.42e5 (crude).
- REG-𝒪 for the flux class as posed: **FALSE (unbounded)**. A norm repair is proposed (§3) and not yet adopted or audited.
- Z₂: **BLOCKED** on that repair. After it, Z₂^e is ×39.4 (k ≥ 1), or ×4.7e4 with the crude k = 0.
- K*: unchanged. The exterior threshold is unaffected.
- Not addressed: the ring → N part of a loc datum (FORCE), H²_A's exact definition, and the per-k weight convention.


## Referee (v63, 2026-10-01)
ACCEPTED.
- **(A) PROVED.**
  - The monotonicity argument for s(a) is correct.
  - νs ≈ 1 + 1/a² at a = 0.4355 gives 6.27, which matches.
- **(B) PROVED but crude.** The routing of k = 0 through 07 is the right next step.
- **(C) Sound, and standard.** Divergence-form data gain only H¹, so the H² symbol is |ξ|/ν, which is unbounded. REG-𝒪 as posed in 105 is therefore FALSE. This is a definition error in 105 §2, not an estimate gap.
- Notes:
  - (i) An alternative to the ‖∇·G‖ repair is to ask only for H¹(𝒪) on the flux class, if L_𝒪/Z₂ can live with H¹. Check this before adopting the repair.
  - (ii) Z₂ ×39.4 is an upper bound that assumes the e-row dominates ‖A‖. It is not yet a measured change.
  - (iii) The consumers of the flux class (Y₀^e, E_ee) are unaudited.
- STRUCTURAL: yes, a norm-definition defect in the parametrix's X_e. It is repairable, but Z₂ stays BLOCKED until then.
