# 302 — Item 3 bookkeeping: L_Ω, Y₀^e in n_Ω, 105 consistency, Theorem N

Inputs: 298 (+ Referee), 297 (+ Referee v64), 290, 105 v65, 260 §1 (layout and C² ramp), 154 (X_c = energy norm), 12 §6.1.
Script: `scripts/a302/lomega.py` → `lomega.log` (python-flint arb, 80 bits, acb.integral, < 1 s).
Edited: 105 only (v66). Backup: `105_PARAMETRIX.md.bak_v66`.
Layout used (260/276): ρ₀ = 20, ρ₀′ = 24, ρ_a = 28.9, ρ_b = 34.7, ρ_c′ = 37, ρ_c = 50. The ramp is s = 10t³ − 15t⁴ + 6t⁵, with t = ln(r/r₀)/L.

## 0. Verdict
| task | status |
|---|---|
| (1) new L-entry L_Ω | **CLOSED (arb)**: L_Ω = 2λ_Ωθ·max(G_c, G_e/θ_X) = θ·max(242.06, 442.92/θ_X). It is crude (§1) |
| (2) Y₀^e in n_Ω | **REDUCED**: the formula and the cut coefficients are closed (arb). The orbit inputs are listed in §2. Monomial-wise splitting is not admissible (O(1)) |
| (3) 105 stale lines | **DONE (v66)**: l.192, the z_ce row, the Y₀^e row, §5.5 (L_Ω, ζ-row), §8 norm row, the v64 Ω bullet (superseded) and the v65 μ-monotonicity claim (298 Referee note 1) |
| (4) Theorem N in the new norm | **PROVED** (§3). The two definitions of X(ik m) have equal gradients |

## 1. L_Ω [CLOSED, arb]
**Setup.** B(a, b) ⊃ ik(δΩ_a v_b + δΩ_b v_a), at k ≠ 0 only.
- Π₂ commutes with ik. So the Π₂ part is ik·m with m = δΩ_a Π₂v_b = δΩ_a∇^⊥(χ̃₂ψ_b). This m is div-free, supported in r ≥ ρ_a, and smoothly zero-extended.
- The Ḣ¹ part of its cost is θλ_Ω|δΩ_a|‖∇Π₂v_b‖_{L²(R²)}.
- The sup W|m| part is the pre-existing Lemma Q′ entry.

**Bound on ‖∇Π₂v‖.** Write v = 𝒞_{χ₁}v_c + 𝒞_{χ₂}v_e. On r ≥ ρ₀′, 𝒞_{χ₂}v_e = v_e. Pointwise,

  |∇∇^⊥(φψ)| ≤ φ|∇u| + 2|φ′||u| + |ψ||∇²φ|.

- **Exterior piece** (φ = χ̃₂, ring [ρ_a, ρ_b]):
  - Ingredients:
    - ‖∇v_e‖ ≤ ‖v_e‖_{X_e}/θ_𝒪, from the global slot;
    - sup_ring|v_e| ≤ sup W|v_e|/√(1+ρ_a), since W² ≥ 1 + r;
    - |ψ_e| ≤ (1+π)r·sup W|v_e|, from the ψ₀(1) = 0 gauge plus the oscillation of ψ on a circle being ≤ πr sup|u_r|.
  - Result: **G_e = 1/θ_𝒪 + 2A₁/√(1+ρ_a) + (1+π)A₂ = 553.647**, with A₁ = ‖∇χ̃₂‖ = 7.00545 (closed form √(20π/(7L_a)) matches) and A₂ = ‖r∇²χ̃₂‖ = 133.053.
- **Core piece** (φ = χ̃₂χ₁, rings [ρ_a, ρ_b] ∪ [ρ_c′, ρ_c]):
  - X_c = ‖∇u‖_{L²(D₂)} (154), with no-slip and ψ_c(1) = 0.
  - ∫|u(r,·)|²dθ ≤ ln r·‖∇u‖².
  - ∫|ψ(r,·)|²dθ ≤ Ψ(r)²‖∇u‖², where Ψ ≤ (r−1)√(ln r).
  - Result: **G_c = 1 + 2B₁ + B₂ = 302.574**, with B₁ = 16.784 and B₂ = 268.006.
- Hence ‖∇Π₂v‖ ≤ max(G_c, G_e/θ_X)‖v‖_X. Together with |δΩ| ≤ ‖·‖_X and the symmetric factor 2:

  **L_Ω = 2λ_Ωθ·max(G_c, G_e/θ_X) = θ·max(242.059, 442.917/θ_X)** (λ_Ω = 0.4). The crossover is at θ_X = 1.8298. There is no k factor, so the harmonic weights match.

**Honest notes.**
- L_Ω is dominated by the crude ψ-cut terms ((1+π)A₂ and B₂). Against the old exterior entry 4.5θ/θ_X², it is likely to be **the largest L entry** unless it is sharpened. Two routes would do that: per-m ψ bounds, |ψ_m| ≤ (r/|m|)|u_r|, which leave only the m = 0 circulation part, or a wider ramp.
- λ_Ω is free. L_Ω ∝ λ_Ω, while the Ω slot constant is ∝ 1/λ_Ω (5.275 M₀ at 0.4). Choose it when Z₂ is assembled.
- The ‖∇ζ‖ term listed in 298 §3 belongs to ‖A‖ (the ζ-row), not to L, because L is defined on X. It is now booked there in 105 §5.5.

## 2. Y₀^e in n_Ω [REDUCED]
Y₀^e = θ Σ_k w_k inf{ flux + λ_𝒪 loc + Ω-class cost } of Π₂F(x̄)_k. Only the Ω-class part changes: it gains θλ_Ω‖∇m_k‖_{L²(R²)}.

**Monomial-wise splitting is not admissible.** Assigning the source-3 monomial ikΩ̄v̄_k to the Ω-class gives m = Ω̄Π₂ū_k. Its cost θλ_ΩΩ̄‖∇Π₂ū_k‖ is an O(1) orbit quantity, not a small residual. This is the same scale-criticality 105 §5.1 already records for n(v̄₀⊗v̄₀) ≈ 4.8. The Ω-class representative must therefore be taken from the residual as a whole.

**Certified form.** For k ≠ 0, write Π₂F(x̄)_k = ∇·G_k + ik m_k + f_k^loc. Then

  Y₀^{e,Ω} ≤ θλ_Ω Σ_k w_k‖∇m_k‖_{L²(R²)}.

The cut coefficients are closed (arb): if m_k = Π₂h_k for an orbit-derived field h_k, then

  ‖∇Π₂h_k‖ ≤ ‖∇h_k‖_{L²(r≥ρ_a)} + 14.011·sup_{[ρ_a,ρ_b]}|h_k| + 133.05·sup_{[ρ_a,ρ_b]}|ψ_{h,k}|/r.

**Orbit inputs** (k ≠ 0; not closable here):
- (O1) ‖∇h_k‖_{L²(r≥ρ_a)} for the Ω-class representative h_k of the residual. On [ρ_a, R_G] this is pipeline-evaluable from x̄_G. Beyond R_G it needs the certified far field x̄_ext (**Y-ext, OPEN, decisive**). On the natural route h_k = residual/(ik), this requires ∇ of the residual, i.e. up to ∇³ū_k. On the monomial route it requires ‖∇ū_k‖_{L²(r≥ρ₀)} (298), but at O(1) size.
- (O2) sup_{[ρ_a,ρ_b]}|h_k| and |ψ_{h,k}| on the ring. These are inside the Galerkin domain (pipeline, B12-class).
- (O3) For the ζ-row of ‖A‖: ‖∇((1−χ₁)ū_k)‖_{L²(R²)}, with ζ-slot ≤ θ_𝒪μ(k)·(O3). This is again Y-ext beyond R_G.

Everything else in Y₀^e (sup W parts, loc parts) is unchanged from v64. Y₀^e stays **OPEN, decisive** through Y-ext; no new open item is created.

## 3. Theorem N in the v65 norms [PROVED]
**Claim.** Fix k ≠ 0. Let m be div-free with sup W|m| < ∞ and ∇m ∈ L²(R²). Let u₁ = ik G_λ∗m be 12's Lemma M solution, and let u₂ = F⁻¹[ik m̂/m_k] be the Lemma 298-1 solution. Then ∇u₁ = ∇u₂, so Lemma 298-1 bounds 105's X.

**Proof.**
1. **Both are tempered.**
   - |m| ≤ sup W|m|·(1+r)^{−½}, so m ∈ S′.
   - u₁ is bounded (N(u₁) < ∞), so u₁ ∈ S′.
   - |m_k| ≥ min|m_k| > 0 (298 §2). 1/m_k is smooth with polynomially bounded derivatives, i.e. in O_M, so u₂ ∈ S′.
   - ξ·m̂ = 0 gives ξ·û₂ = 0 (no pressure needed). Also |ξ||û₂| ≤ μ(k)|ξ||m̂| ∈ L².
2. **The difference is a polynomial.** w := u₁ − u₂ is div-free and satisfies (λ + ∂₁ − νΔ)w = −∇q.
   - Taking the curl gives m_kω̂ = 0. Multiplying by 1/m_k ∈ O_M gives ω = 0.
   - With div w = 0, this gives Δw = 0, so ŵ is supported at 0 and w is a polynomial.
3. **The polynomial is constant.** u₁ is bounded. u₂ ∈ Ḣ¹(R²) ⊂ BMO, so ball averages satisfy |⨍_{B_R}u₂| ≲ log R. A polynomial whose ball averages grow at most like log R is constant. Hence ∇u₁ = ∇u₂. ∎

**Consequences.**
- 12 Theorem N (bijection, uniqueness in {N(u) < ∞}) is unaffected. The v65 X_e adds a slot, so the solution class shrinks. The v65 Y_e adds a cost, so the data class shrinks. By the claim, existence in the smaller class holds with the 298 constant.
- 298's caveat ("stated in 12 and not re-proved") is discharged.
- Only constants were needed, not 12's decay, so no k = 0 issue arises (there is no Ω-class at k = 0).

## 4. Honest status
- **Item 3 is CLOSED in structure and constants.** The constants are:
  - Ω slot 5.275 M₀ (298);
  - L_Ω = θ·max(242.06, 442.92/θ_X) (arb, crude);
  - Theorem N identification PROVED;
  - 105 consistent at v66.
- **Not closed, and not new:** the orbit inputs (O1)–(O3). These are Y-ext / pipeline. Y₀^e remains OPEN, decisive.
- **Flag:** L_Ω may dominate L (×≈100 at θ_X = 1, ×≈215 at θ_X = 2, over 4.5θ/θ_X²). Sharpening via per-m ψ bounds is script-sized and is the obvious next step before Z₂ is assembled.
