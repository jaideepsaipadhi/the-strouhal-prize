# 175 — Lemmas V′ and V, and the corrected high-k assembly of a_k at the R₂ = 100 layout (v29)

Script: scripts/hk_assembly.py → scripts/hk_assembly.log (float, IND; proxy sups C̄ = 1.2, Ḡ = 12 as in 119/173; ring sups U₁ = 1.05, G₁ = 0.02).
Setting: 174. Harmonics |k| ≥ 120 are Dirichlet-edged. f ∈ L²(r ≤ ρ_b); S₁ = [37, 50], ρ_b = 34.7, d = ρ_c′ − ρ_b = 2.3, λ = ikΩ.

## 0. Correction to 174 §3 (found while writing V) — and v2 after referee 175
- 174 assumed that, given V and V′, only A + Π_S survives.
- That is wrong. The pressure q_N of Nu, where N v = (Ū·∇)v + (v·∇)Ū, has a CORE part: Nu restricted to r ≤ ρ_b is a datum supported in the core, exactly like f.
- By linearity, Lemma 174-A applies to the combined core datum f − 1_{r≤ρ_b}Nu. Its norm is ≤ (1 + C̄ρ₁ + Ḡρ₀)‖f‖ (119-S).
- The potential part of a_k is therefore ≤ A(1 + C̄ρ₁ + Ḡρ₀), not A.
- At k = 120, C̄ρ₁ + Ḡρ₀ = 1.2·2.30 + 12·0.093 = 3.88. That is the dominant term, and it comes from the wall Stokes layer (large ∇u) multiplied by the GLOBAL proxy sup C̄.

## 1. Exact identity on S₁ (v3, re-referee fixes) [PROVED]
Helmholtz (119-S) gives everywhere
  λu = −∇q_f + ∇q_N − ∇π − Nu + ν∇^⊥ω,  ∇q_N := (I−P)Nu,  ∇π := ν(I−P)Δu.
Correspondingly ∇p = ∇q_f − ∇q_N + ∇π (sign fixed).
Nu is NOT divergence-free, so q_N is not harmonic where Nu lives. Split q_N = q_N^core + q_N^out by supp Nu, relative to r ≤ ρ_b′ := ρ_b + δ, and define
  Φ := −q_f + q_N^core − π   (harmonic on r > ρ_b′),
  E := −Nu + ∇q_N^out + ν∇^⊥ω   (div-free),
so that λu = ∇Φ + E on S₁. Then λψ = Φ̃ + ψ_E; the core-vorticity far field is inside the identity.

## 2. Bounds (nested regions S₁ ⊂ S₁′ ⊂ S₁″ ⊂ plateau)
- **Core potential [PROVED, 174-A]:** ≤ A′(1 + C̄ρ₁ + Ḡρ₀), with A′ = A(ρ_b′) = 2.362 (δ = 0.3) or 2.376 (δ = 0.5).
- **π:** (1.5/ℓ)Π_S (172).
- **Outer:** (1.5/ℓ)(‖Nu‖_out + ‖E‖) with ‖E‖ ≤ 2‖Nu‖_out + ν‖∇ω‖.
  - ‖Nu‖_out is bounded on the whole weight plateau (ρ_b′, R_F = 90).
  - The part beyond R_F is harmonic and decays inward by (ρ_c/R_F)^m: far term ≤ (1.5/ℓ)(ρ_c/R_F)(U₁ρ₁ + G₁ρ₀).
  - The v2 "3‖E‖" model is withdrawn.
- **Lemma V′ [PROVED form].**
  - Gaffney for compact support in ℝ² is exact: ‖∇(ζu)‖² = ‖curl(ζu)‖² + ‖div(ζu)‖². It gives ‖∇u‖ ≤ ‖ω‖ + √2‖u‖/δ on the inner region.
  - With u = (∇Φ + E)/λ on the region, a := (√2U₁/δ + G₁)/|λ|, and
    ‖Nu‖_out(1 − 3a) ≤ U₁‖ω‖ + a‖∇Φ‖ + aν‖∇ω‖   (a ≤ 0.095 logged, so 1 − 3a > 0),
    ‖∇Φ‖ ≤ (ρ_b′/ρ_c′)(1 + C̄ρ₁ + Ḡρ₀) + Π_S.
- **Lemma V [PROVED modulo ρ^ω = ρ (IND)].**
  - Weight plateau at h = d − 3δ out to R_F.
  - Condition b₀ρ₀ + b₁ρ₁ ≤ ½ with b₀ = σC̄ + νσ² + νσ(1/ρ_b + 1/δ) and b₁ = 2νσ.
  - Estimate: ‖ω‖, ‖∇ω‖ ≤ 2ρ₀, 2ρ₁ × e^{−σh} × Src, with Src = ν(2/δ)ρ₂ + (ν/δ² + U₁/δ)ρ₁ and ρ₂ = c_A N_k/ν.
  - Coupling u·∇ω̄: 2ρ₀·sup|∇ω̄|·‖u‖, which is negligible assuming ‖u‖_{S₁} ≲ 0.1 (IND).
  - σ ≈ 1/(2C̄ρ₀) at leading order; this is not phase diffusion.

## 3. Assembled a_k (scripts/hk_assembly3.py → hk_assembly3.log, IND). Per-k min over {new (δ = 0.3 or 0.5), crude 119-U} is legitimate (referee).
| k | 120 | 150 | 200 | 250 | 300 | 400 | 10³ | 10⁴ |
|---|---|---|---|---|---|---|---|---|
| new, best δ | 164 | 22.3 | 11.4 | 8.80 | 7.54 | 6.36 | 4.50 | 2.99 |
| crude 119-U | **48.9** | 31.5 | 23.4 | 20.2 | 18.4 | 16.4 | 13.2 | 10.8 |
| of which far-edge term | 7.0 | 3.9 | 2.6 | 2.1 | 1.8 | 1.5 | 0.84 | 0.25 |

Uniform y = sup_{k≥k₁} a_k, and the R3 loss (138 `best`), by the core threshold k₁:

| k₁ | 120 (now) | 200 | 250 | 300 | 10³ |
|---|---|---|---|---|---|
| y | 48.9 | 11.4 | 8.80 | 7.54 | 4.50 |
| R3 loss | 0.0015 | 0.022 | 0.034 | 0.043 | 0.093 |

For comparison, 138 assumed 0.42.

## 4. Verdict and levers
- **Route (a) fails at k ≲ 150.** The weighted decay across a gap d = 2.3 is too weak against the bootstrap ρ₂. The uniform y is unchanged unless route (c) is added.
- **With route (c)** the loss becomes 0.02–0.09 (k₁ = 200 → 10³). That is still ×5–20 short of 138's 0.42, so 161's budget must absorb this factor, or the levers below must deliver.
- **Levers (OPEN):**
  - (i) localized transport (Ū ≈ 0 in the wall layer, Lemma 3L-type), which targets the core-potential term (≈ 4.5 at k = 300);
  - (ii) the far-edge term, via a better R_F or a sharper decay constant;
  - (iii) the layout: a wider gap d or a wider S₁. [37, 90] gives A = 1.08.

## Status
| item | status |
|---|---|
| Exact identity λu = ∇Φ + E on S₁ (non-harmonic q_N^out moved to E) | **PROVED** |
| Lemma V′ (Gaffney √2, nested absorption, 1 − 3a > 0) | **PROVED form** (ring sups IND) |
| Lemma V (weighted ω, ∇ω decay; ρ₂ bootstrap) | **PROVED modulo ρ^ω = ρ (IND)** |
| Route (a) alone | **FAILS at k ≲ 150**; ×3–4 gain for k ≳ 250 |
| y at the R₂ = 100 layout | 48.9 at k₁ = 120. With route (c): 11.4 / 8.8 / 7.5 / 4.5 at k₁ = 200 / 250 / 300 / 10³ (loss 0.022 / 0.034 / 0.043 / 0.093). IND |

## Referee log
- Round 1: REJECT V_k and outer-q_N; AMEND the rest. Answered in v2.
- Round 2 (on v2): AMEND the identity (q_N non-harmonic, sign), REJECT the 3‖E‖ model, AMEND Gaffney (c = √2 proved) and the absorption (nested regions), and require the route (c) losses from the log. ACCEPT the bump height, ρ₂, the coupling term, σ and min(new, crude). All applied in v3 (hk_assembly3.log prints the k₁ table). v3 was not re-refereed a third time.
