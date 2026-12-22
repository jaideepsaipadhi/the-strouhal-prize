# 893 — Lemma P (892): attack, and the core size N

This is a self-check by the same author, not an independent referee.

## 1. Attack
**Direct test (referee.py).** Built the exact quadratic form Re⟨·,(λ+i)u⟩ from gal's basis with none of the lemma's inequalities, and computed its smallest eigenvalue over all u supported in r < 5. In units of Ω, λ = 4:

| test | true threshold | Lemma P |
|---|---|---|
| mean flow, one harmonic, \|m\| ≤ 20 | 4.58 | 11.0 |
| same, \|m\| ≤ 30 | 4.58 | 11.0 |
| two coupled harmonics, ρ = 1, \|m\| ≤ 20 | 4.58 | 11.0 |
| two coupled harmonics, ρ = 2, \|m\| ≤ 14 | 4.55 | 11.2 |

No violation. The lemma is lossy by about 2.4× near the body.
**Not tested:** r > 5; ρ < 1, whose worst point is in the wake at r ≈ 21–24; three or more coupled harmonics.

**Read-through of the proof.**
- Gap found and filled: 892 gives a lower bound, hence injectivity only. Surjectivity follows because the adjoint −∂_t − U·∇ + (∇U)ᵀ − νΔ, paired with (λ − i)u, gives the same terms and the same γ.
- The frequency split needs 2k₀ > K. It holds (26 > 10) for x̄, which has exactly K harmonics. It would not hold for the true orbit, and is not needed there.
- λ must be constant. A variable λ reintroduces the pressure.

## 2. The constant
Keep back ε of the viscosity in 𝓗 (ε = 0.15). With C₀ = √(1+λ²)/γ this gives an H¹ bound: ‖u‖²_{H¹} ≤ (C₀² + √(1+λ²)C₀/(ελν))‖f‖².

Coupling: c(ρ) = Σ_{l≥1} ρ^l (sup|U_l|² + sup|∇U_l|²)^{1/2}. Values: c(2) = 0.759, c(1.667) = 0.513.

Schur error from cutting at N, from T⁻¹ − T_N⁻¹ = −T_N⁻¹ Q L Q′ T⁻¹:

  ‖δS‖_{H¹→L²} ≤ C′ (ρσ)^{−(N−k₀)},  C′ = 2 · c(ρ)/ρ · C₁(ρ) · c(σ) · C₁(1/σ) · c(σ)/σ.

Thresholds with ε kept back: ρ = 2: 12.38; ρ = 0.6: 12.32; ρ = 0.5: 16.58. Best choice: k₀ = 13, ρ = 2, σ = 1/0.6, **C′ = 374, decay 3.3× per harmonic** (892's 4× needs ρ = 1/2, which costs too much here).

Requirement ‖S⁻¹‖_{L²→H¹} ‖δS‖ ≤ tol. ‖S⁻¹‖ is **not measured** at Re 50:

| ‖S⁻¹‖ | tol 0.05 | tol 0.3 |
|---|---|---|
| 1e2 | N = 25 | 23 |
| 1e3 | **27** | 25 |
| 1e4 | 29 | 27 |

**Plan on N = 27** (k = 0…26). Each factor of 10 in ‖S⁻¹‖ costs two harmonics, so the size is robust to that unknown. At 0.9 GB per harmonic the preconditioner is ≈ 24 GB. Since the lemma is lossy, the true operator probably needs fewer; that would need a sharper proof.

All inputs are floating point, from sampled fields on r ≤ 48.

## 3. Compute estimate (from this week's logs on this box, Re 65 runs)
- Probes and rows: ≈ 7 core-hours per harmonic, ≈ 190 core-hours for 27. Splits across cores.
- Preconditioner build: ≈ 40 min per harmonic, a few GB each. Splits by harmonic.
- Machine: 32 cores and 128 GB is comfortable; 64 GB is the minimum. Roughly a day including the build and first measurements, if it parallelises as expected (untested).

## 4. Before renting
1. The reduced code ties the operator's harmonics to the orbit's (K = 10). It must run the operator at K = 26 with x̄ padded by zeros.
2. Z₀ and ‖𝒜‖ in the H²/L² pair (891 §2).
3. Γ (846) inside DF_true.
4. A small end-to-end run at Re 50 here, checked against the guard and the ν/4 pairing test.
