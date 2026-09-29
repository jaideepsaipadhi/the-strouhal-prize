# NK_ASSEMBLY.md: Newton–Kantorovich assembly for Route B (item "nk-assembly", prefix nk_)

Everything here is mathematics. No runs were made or proposed: no small computation is certain to close any gap below, so MORNING_RUNS.md is unchanged.
Builds on: ROUTE_B_RESIDUAL.md round 7 and ASM_THEOREM.md §8.2–8.5, whose design decisions are adopted.
Tags: [PROVED] = the argument is complete here; [GIVEN X] = proved once the named constant is supplied; [INDICATIVE] = numbers from the FD orbit or from estimates; [MISSING] = no argument yet.

## 0. Setting
- Unknown: x = (ψ_k, ω_k)_{k∈Z}, Ω, D, taken in Fix(S) (the half-period shift-reflection symmetry). Re = 50 is fixed.
- Equation: F(x) = 𝓛₀x + N(x), plus a phase condition and the no-slip and DtN rows.
  - 𝓛₀ = Ω̄∂_s − νΔ + ∂_{x₁} is linear.
  - N(x) = J(ψ, ω) + (Ω − Ω̄)∂_s ω. Each term is bilinear in x.
- Domain: the truncated disk r ≤ R = 100 with DtN rows. Weight W = √(1+r)·√(1+r−x₁).

## 1. The Lipschitz gap: resolved by BOTH fixes together (they are not alternatives)
The problem: J(ψ, ω) = u·∇ω needs ∇ω, and the old X (ψ/r, W²|ω|) does not control it.

- **The fixed-point form alone does NOT fix this.** T(x) = x − A F(x) needs F: X → Y well defined and DF Lipschitz X → Y (or at least A·DF Lipschitz X → X). If X lacks ∇ω, then u·∇ω ∉ Y for general h ∈ X, and ‖A(DF(x) − DF(y))‖ is only bounded if A smooths by one derivative in the weighted-sup scale. For the sup-type finite block, that bound would be a Bernstein factor ~N, not a constant. So the fixed-point form is necessary (§3) but not sufficient. [PROVED]
- **Resolution.** X₀ carries the gradient row explicitly, with the weights of ASM §8.4:
  - k = 0: sup W|ω₀| + sup W²|∇ω₀|.
  - k ≠ 0: sup W³|ω_k| + sup W³|∇ω_k|. W³ is chosen over W² for the gradient, so that no weight ratio > 1 appears.
  - Harmonics are combined in the weighted Wiener norm Σ_k ρ^{|k|}(1+|k|)·n_k.
  - Y: Σ_k ρ^{|k|} sup W³|·_k|, with no (1+|k|) factor.
  - X = graph norm ‖x‖_{X₀} + ‖𝓛₀ω‖_Y + |Ω| + |D| (ASM §8.2).
  - Then DF(x̄): X → Y is bounded, and NK runs in the fixed-point form.
- **Explicit bilinear bound.** For h, g ∈ X:
  - ‖J(ψ_h, ω_g)‖_Y ≤ C_BS·‖h‖_X·‖g‖_X.
    - Per harmonic pair (j, l): |u_{h,j}| ≤ C_BS·W⁻¹·n_j(h) (Lemma 2′ / N4c) and |∇ω_{g,l}| ≤ W⁻²·n_l(g) (the worst row is k = 0). So W³·|u||∇ω| ≤ C_BS·n_j·n_l.
    - Summing j + l = k with ρ^{|k|} ≤ ρ^{|j|}ρ^{|l|} and 1 ≤ (1+|j|)(1+|l|) gives the Wiener submultiplicativity.
  - ‖(Ω_h)·∂_s ω_g‖_Y ≤ |Ω_h|·Σ ρ^{|k|}|k|·sup W³|ω_{g,k}| ≤ ‖h‖·‖g‖. This uses |k| ≤ 1+|k|, and the k ≠ 0 weight W³ matches Y.
  - Hence ‖N(h, g)‖ ≤ (C_BS + 1)‖h‖‖g‖, and ‖DF(x) − DF(y)‖_{X→Y} ≤ **2(C_BS + 1)·‖x − y‖_X**. [PROVED given C_BS]
- **Lipschitz constant of the fixed-point map.** Z₂ := Lip(A·DF) ≤ 2(C_BS + 1)·‖A‖_{Y→X}.
- **Correction to ASM §8.5.** The radii polynomial is p(r) = Y₀ − (1 − Z₀)r + Z₂r²/2, with Y₀ := ‖A F(x̄)‖_X ≤ ‖A‖·‖F(x̄)‖_Y. It has a root in (0, r*] iff
  - **(1 − Z₀)² > 2·Z₂·Y₀ = 4(C_BS + 1)‖A‖·Y₀ ≤ 4(C_BS + 1)‖A‖²‖F(x̄)‖_Y.**
  - ASM's constant 8 is conservative by a factor 2. That is harmless, but use 4.
  - Indicative: ‖A‖ ~ 75 and C_BS ~ 4 give ‖F‖_Y < (1 − Z₀)²/1.1e5. With Z₀ ≤ 0.5, this means ‖F‖_Y ≲ 2.2e-6.
  - The radius is r ∈ [r₋, r₊], with r₋ = ((1 − Z₀) − √((1 − Z₀)² − 2Z₂Y₀))/Z₂.
- **What F = 0 needs beyond p(r) < 0.** T being a contraction gives a fixed point with A F(x) = 0. To conclude F = 0, A must be injective. This holds because Z₀ < 1 makes A·DF(x̄) invertible X → X, so A is surjective onto X. Injectivity needs A: Y → X to be the block operator of §2 with an invertible finite matrix and 𝒟⁻¹ on the tail. Both are injective by construction, and so is the block-triangular composition. [PROVED, given that A is built as in §2]

## 2. Schur complement: finite block + tail
Split X = X_fin ⊕ X_tail.
- P projects onto k < k₀ = 36 and spatial modes m ≤ M (M ≈ 20–30 by round 6). Q = I − P.
- Norm: ‖v‖ = max(‖Pv‖_s, κ‖Qv‖_t). Here s is the weighted sup / Wiener norm of §1, and t is the Lemma 1 H¹-type norm. κ > 0 is free.
- Blocks: DF = [[𝒜, ℬ], [𝒞, 𝒟]], with 𝒜 = PDFP, ℬ = PDFQ, 𝒞 = QDFP, 𝒟 = QDFQ.

Inputs, as scalars:
- a := ‖𝒜⁻¹‖_{s→s}, from the coupled finite certificate (item 8, sparse LU + comparison matrix, or the block-tridiagonal fallback). [INDICATIVE ~ 54–100]
- d := ‖𝒟⁻¹‖_{t→t} ≤ 1/μ, with μ = min(k₀Ω − Y₀^{L1}, min_{m>M}(ν m² − |∇Ω̄|_∞/m)).
  - With Ω = 0.38249 and Y₀^{L1} = 12.8: k₀Ω − Y₀ = 13.770 − 12.8 = **0.970**, so d ≤ 1.031. [GIVEN Y₀^{L1}; the margin is thin, see gap G3]
- b := ‖ℬ‖_{t→s}: the tail feeds the finite rows only through products with x̄ (bandwidth N_x̄). So b ≤ E_ts·(‖∇ω̄‖ + ‖ū‖)_{weighted}, where E_ts is the embedding constant from the t-norm into the s-norm on the image band (gap G1).
- c := ‖𝒞‖_{s→t} ≤ E_st·(the coefficients of x̄ beyond M − N_x̄ and k₀ − K). This is super-geometrically small.

Scaled blocks: b̃ = b/κ and c̃ = κc. Then θ := a·b̃·d·c̃ = a·b·c·d, which is independent of κ.

Explicit inverse, valid if θ < 1:
- S = 𝒜 − ℬ𝒟⁻¹𝒞, with ‖S⁻¹‖ ≤ a/(1 − θ).
- DF⁻¹ = [[S⁻¹, −S⁻¹ℬ𝒟⁻¹], [−𝒟⁻¹𝒞S⁻¹, 𝒟⁻¹ + 𝒟⁻¹𝒞S⁻¹ℬ𝒟⁻¹]].
- In the max-norm, ‖DF⁻¹‖ ≤ max( (a/(1−θ))·(1 + b̃d),  d·(1 + c̃·(a/(1−θ))·(1 + b̃d)) ).
  - Choose κ with b̃d = 1, i.e. κ = b·d. Then ‖DF⁻¹‖ ≤ max(2a/(1−θ), d + 2θ/(b(1−θ))·…).
  - In practice, with c tiny: **‖DF⁻¹‖ ≈ 2a/(1 − θ).** [PROVED as algebra]
- **Closure inequality: θ = a·b·c·d < 1.** With a ≈ 75 and d ≈ 1.03, this needs b·c < 0.013. That holds comfortably if c is at the level of the x̄ coefficient tail (≪ 1e-6), even for b as large as 1e3. [GIVEN a, b, c, d]

The NK operator A: take A = block-LU approximation to the formula above.
- The finite part uses the computed inverse Ã of 𝒜 (or of S), with defect δ_fin = ‖I − Ã𝒜‖ from Higham γ_n |L̃||Ũ|.
- The tail part uses 𝒟⁻¹ exactly (as an operator; it is never computed).
- Then **Z₀ ≤ δ_fin + a'·b·d·c + (the ℬ term if A drops the off-diagonal: ‖Ã‖·b·d·c)**, with a' = ‖Ã‖.
- With c tiny, Z₀ ≈ δ_fin. ‖A‖ ≤ max(a'(1 + b̃d), d(1 + c̃a'(…))).

## 3. Final NK inequality: checklist
Prove: (1 − Z₀)² > 4(C_BS + 1)·‖A‖·Y₀, together with θ < 1.

| input | meaning | source | status |
|---|---|---|---|
| x̄ | the spectral orbit in Fix(S) | spec_orbit.py (withdrawn from handover) | MISSING |
| Y₀ ≤ ‖A‖·‖F(x̄)‖_Y | the residual in the W³/Wiener Y norm, including DtN rows and the phase row | d5fast-style interval evaluation on x̄ | MISSING (needs x̄) |
| C_BS | weighted Biot–Savart constant: sup W|u − e₁| ≤ C_BS·‖ω‖_X, exterior, no-slip, Γ = 0 | Lemma 2′ / N4c | MISSING (math) |
| a = ‖𝒜⁻¹‖ | coupled k < 36, m ≤ M certificate | item 8 method (ROUTE_B_RESIDUAL R7) | MISSING (needs x̄) |
| δ_fin | ‖I − Ã𝒜‖ | Higham γ_n bound, d5fast | MISSING (needs x̄) |
| d = 1/μ | tail resolvent: Lemma 1 + round 6 coercivity | ROUTE_B_RESIDUAL R6–7 | GIVEN Y₀^{L1}; the margin 0.97 is INDICATIVE |
| b, E_ts | tail → finite coupling and the norm embedding | §2 + gap G1 | MISSING (math) |
| c, E_st | finite → tail coupling | the x̄ coefficient tail | MISSING (needs x̄) |
| k = 0 inverse in the W³ → W weights | part of a on the k = 0 exterior | N5.7 (ASM §8.4) | MISSING (math) |
| Lip | 2(C_BS + 1) | §1 | PROVED given C_BS |
| injectivity of A | F = 0 from A F = 0 | §1 | PROVED given the §2 construction |

## 4. Further hidden gaps (new or sharpened)
- **G1: the embedding between norm types, both ways. This is the most serious.**
  - The tail t-norm is H¹-type and unweighted in space. The s-norm is sup W³.
  - On R = 100, W ≤ √101·√201 ≈ 142.5, so W³ ≤ 2.9e6. A naive embedding makes b ~ 1e6·√N_fin.
  - Closure then needs c < 1e-8/…. This is plausibly still fine, since c is super-geometric, but it must be computed, not assumed.
  - Better: give the tail norm the same spatial weight (weighted H¹ with W³). Lemma 1 must then be re-proved with the weight: the commutator [W³, Δ] gives terms ≲ 3ν|∇W/W|·‖∇v‖, and |∇W/W| ≲ 1/(1+r) is small. [MISSING, but looks cheap]
- **G2: sup vs L² in Lemma 1 on the finite–tail interface.** In the §2 formulas, 𝒟⁻¹ must be bounded Y_t → X_t. But the data 𝒞h lives in the s-type Y. An embedding sup W³ → weighted L² on the disk costs √(area-weight). This is an explicit constant ≤ √(π R²)·max W^{-...}, and it must be written.
- **G3: the tail margin μ = 0.97 is thin and rests on Y₀^{L1} = 12.8, a "crude" constant.** If the rigorous Y₀^{L1} for the spectral orbit exceeds 13.77, k₀ = 36 fails and k₀ must rise; the finite block grows linearly. This must be recomputed on x̄ with sup_t ‖U(t)‖_∞ and G_s.
- **G4: the graph-norm component on the tail.** ‖𝓛₀𝒟⁻¹‖ ≤ 1 + ‖(𝓛₀ − 𝒟)𝒟⁻¹‖. The difference contains x̄-advection, which is not bounded H¹ → Y in the sup-weighted Y. This returns to G1 in the other direction.
- **G5: the phase condition and Ω, D rows.** The Schur split must put Ω and D (and their rows) in the finite block. The ∂_Ω F column (∂_s x̄) has full harmonic support, but it decays like the x̄ coefficients, so it adds to b and c only at the x̄-tail level. It must be included explicitly.
- **G6: the symmetry reduction.** In Fix(S), the Wiener sum runs over odd/even k as appropriate. Submultiplicativity survives (the S-action is an isometry), but the certificate must use the same restriction consistently in A, Y₀ and Z₀.
- **G7: the DtN rows at r = R under the W³ weight.** The DtN operator for k ≠ 0 is nonlocal in θ. Its bound in the weighted sup norm at r = R is not in any document. It is linear, so it enters a and δ_fin only; it is needed for the finite certificate to be meaningful.
- **G8: the ASM Z₂ factor.** Use the constant 4, not 8 (§1). No correctness problem.

## 5. Status summary
- PROVED here: the Lipschitz constant 2(C_BS + 1) in the §1 norm; the corrected radii polynomial condition; the Schur-complement inverse formula and bound ‖DF⁻¹‖ ≲ 2a/(1 − θ); the closure θ = abcd < 1; injectivity of A.
- INDICATIVE: μ ≈ 0.97, d ≈ 1.03, a ~ 75, ‖F‖_Y tolerance ≈ 2e-6.
- MISSING: C_BS, N5.7, G1/G2 embeddings (math); x̄, Y₀, a, δ_fin, c (need the spectral orbit, which is not handed over).
