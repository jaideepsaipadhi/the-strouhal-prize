# 385 — Per-harmonic exterior truncation via the exact Oseen-periodic resolvent (closed: the street amplitude blocks it)

Status: 2026-11-18. Self-refereed (§5). Computation: symbol sups (pure arithmetic, < 1 s).

## 0. Goal
Certify each per-harmonic block k ∈ [k_c, k₀ ≈ 71] (384) only on r ≤ R_k < 100 (the current core D₂), and replace r ≥ R_k by the
exact whole-plane Oseen-periodic inverse E_k⁻¹, E_k = ikΩ + ∂₁ − νΔ (Leray), as 105's X does at fixed ρ₀.

## 1. Lemma 385 (sufficient condition, L²)
On r ≥ ρ, write L − E = B_w = ((U − e₁)·∇)· + (·∇)U, including the street harmonics ū_j (105 §4). Then

  ‖B_w E_k⁻¹‖_{L²(r≥ρ)} ≤ [a(ρ) + Λ(ρ)]·g₁(k) + [b(ρ) + Λ′(ρ)]·g₀(k),

with a = sup_{r≥ρ}|U₀ − e₁|, b = sup_{r≥ρ}|∇U₀|, Λ = sup Σ_{j≠0}|U_j|, Λ′ = sup Σ_{j≠0}|∇U_j|, and the exact symbol sups

  g₁(k) = sup_ξ |ξ| / |i(kΩ + ξ₁) + ν|ξ|²|,   g₀(k) = sup_ξ 1 / |i(kΩ + ξ₁) + ν|ξ|²|.

Proof: Plancherel (E_k is a Fourier multiplier on ℝ²; Leray commutes), then the multipliers act pointwise. ∎ A Neumann splice at ρ
needs this to be ≤ ½ (ring constants of 105 come on top).

## 2. Symbol values (ν = 2/65, Ω = 0.4392; the peak is at ξ ≈ (−kΩ, 0), the resonant streamwise wave)

| k | 16 | 30 | 40 | 50 | 60 | 71 | 100 |
|---|---|---|---|---|---|---|---|
| g₁ | 4.72 | 2.62 | 2.03 | 1.68 | 1.44 | 1.26 | 0.97 |
| g₀ | 0.71 | 0.23 | 0.14 | 0.10 | 0.078 | 0.061 | 0.038 |

g₁ ≈ 1/(νkΩ) (1.04–1.06 × that): there is **no k-gain beyond 1/k on the advective term**.

## 3. Verdict: no truncation below the present core inside the band
- Mean deficit alone (a ≈ 2.49 r^{−1/2}, the Oseenlet constant A of v42): ρ(k) ≥ (2·2.49·g₁)², i.e. 171 / 103 / 40 at k = 30 / 40 / 71. So the
  truncation beats R = 100 only for k ≳ 41.
- **The street term decides.** Λ(100–200) ≤ 0.174 (v52b) and Λ([20, 34.7]) ≈ 0.88 (241). At k = 71 the budget ½ minus the deficit term at
  ρ = 100 (0.314) leaves 0.186/g₁ = **0.15 < 0.174** for Λ. **The condition fails even at ρ = 100 for every k ≤ 71**,
  and it fails more strongly at smaller ρ. Street and deficit together need k ≳ 75–80 at ρ ≥ 100.
- This matches 105/178–184, where the exterior coupling y stays O(1–50) up to k ~ 120 and is closed there only with refined, measured
  ring constants, not with a symbol bound.

**Conclusion:** within the certified band [k_c, 71], the analytic exterior cannot replace any part of r ≤ 100. Lever (b) of
384 §4 is closed. ∎

## 4. What the four docs (382–385) show together
Every reduction fails on the same quantity: **the oscillation amplitude of the street**, entering as β (382), as the
coupling in the coupled core (383 §3), and as Λ·g₁ here, with g₁ ≈ 1/(νkΩ) carrying no further k-gain. The wall shear (384) is a
separate, Re-insensitive floor. So the only parameter that moves the compute at all is the amplitude:
Λ ∝ ε ∝ √(Re − Re_c) near onset (Landau). Re_c ≈ 46.4 gives ε(50)/ε(65) ≈ √3.6/√18.6 ≈ 0.44 (IND), consistent with the
measured harmonic ratios (≈ 0.12 at Re 50 against ≈ 0.43 at Re 65). [Corrected in 386 §0: the counter-cost is NOT ×5. The measured λ₂ ≈ −0.013 at Re 65 is about equal to the Landau −0.014 at Re 50.] This trade is what the lost Oct 7 Re = 50 docs (385–471 in /root/cyl) were about.

## 5. Self-referee
- Lemma 385: correct as an L² sufficient condition (Plancherel on ℝ², with B_w restricted to r ≥ ρ by multiplication with a cut-off;
  the commutator/ring terms of 105 are additional, so the conclusion "fails" is only strengthened).
- g₀, g₁: grid sups (ξ₁ step 5e-4, ξ₂ step 0.1) of a smooth function with an isolated peak; float (no interval), adequate for a negative verdict.
- Inputs a, Λ: v42 (Oseenlet sup, grid), v52b (certified on the R200 orbit), 241 (stand-in). The verdict has margin (0.15 vs 0.174 at the
  most favourable k and ρ) but is not a large-margin result. Certified Λ(100) below 0.15 would reopen k ∈ [65, 71] only, which is
  negligible.
- §4 scaling: IND.
- Verdict: **ACCEPT (negative).**

Note on numbering: "385" here is the Re = 65 repo sequence. The lost Re = 50 docs used 385–471 on another machine. Rename one series
before any merge.
