# 422 — Pushing the street side to R₀ = 100: drop the small-amplitude street lemma, do NK about the computed street. Measured loop gains 0.1–0.3 at A₁ ≈ 1.5

Status 2026-11-18. Proposal + measurement (IND). Supersedes the "R_s ≳ 200" conclusion of 421 **if** the program below closes.

## Why the old lemma folds, and why that is not the true obstruction
The 305/312/343 street lemma linearises the k ≠ 0 exterior about **zero street** on the far-wake (Oseen-Gaussian) mean and treats the street's self-interaction (and its
k = 0 back-reaction O16/O17) as a quadratic perturbation: smallness ⇔ A₁ below the fold A₁* ≈ 0.15–0.29. But the street at r = 100 is a large, **known** field (the orbit / W
solution). An NK argument about x̄ = (mean, street)_W does not need the street small; it needs
(i) the residual of x̄ on x > R₀ small (W accuracy), and
(ii) the linearisation DF(x̄) on x > R₀ invertible with a bound, where DF(x̄) = block-diagonal per-k mean-linearised operators 𝓛_k (k = 0: group A's OU operator; k ≠ 0: ikΩ + ū·∇ − νΔ + ∇ω̄-feedback)
plus off-diagonal couplings by the street ā_j (j ≠ 0). Z₂ multiplies only the NK radius.
(ii) holds by a Neumann series iff the loop gain ‖𝓛_diag⁻¹ 𝓒_street‖ < 1 — a statement about the **true** street at its true amplitude, not about A₁ → 0.

## Measured loop gains (W solver 417, x₀ = 100, inflow from the R180 orbit, A₁(100) ≈ 1.5; float, W's discrete max-norm, K_W = 3)
- street ↔ street (triads among k = 1..3, the fixed-point map a ↦ 𝓛_k⁻¹T_k(a)): contraction ≈ **0.25–0.3** per iteration (19 its to 1e-12 from |a| ~ 3e-2).
- mean ↔ street (alternation, linearised gain of 𝓛₀⁻¹·Reynolds·𝓛_S⁻¹·(ω̄-feedback)): |ΔSrc| ratios 0.18, 0.15, 0.12, 0.11, 0.09, 0.08, 0.07 ⇒ **≈ 0.1–0.18**.
Both well below 1 at R₀ = 100. The fold of the envelope model is an artefact of (a) linearising about zero street and (b) the n_η = 1 profile projection (325 already found
the fold moves with n_η and suspected the closure).

## What must be proved to make this rigorous (replaces the street lemma; R₀ = 100 for all k)
1. **Per-harmonic inverses 𝓛_k⁻¹ (k ≠ 0) on x > 100 in proof norms**, about the computed mean ū. Ingredients exist: 242's decay rates γ_k = κ_k − μ_k (Lemma M′/S/S′), 289's
   non-causal BS core (Fredholm), 379's Perron/Schur majorant technique. New: the mean is ū from W (not the Oseen Gaussian), so the coefficients are data with certified sups.
2. **Coupling norms** ‖𝓒_{k,j}‖ = sup-type bounds of the street ā_j and ∇ā_j (W data, certified on its grid + analytic tail beyond x ≈ 1500 where |ā₁| < 1e-8).
3. **Loop gain < 1 in those norms** (measured ≈ 0.3 in W's norm; the proof-norm value must be computed — this is the first real check).
4. **Y on x > 100**: W residual in proof norms (needs W accuracy ~1e-7; currently 1e-3–1e-6 depending on region — the orbit work of 417–420 continues).
5. Interface with group A at k = 0 unchanged (group A already linearises about its own centre; its loop 0.56–0.62 at R₀ = 100, 405/406) — but the street↔A coupling G (379, ≤ 5.38)
   must be recomputed with the true street (it was budgeted with the model amplitude).

## Next
Item 3 first (cheap, decisive): assemble DF(x̄) on the W grid (k = 0..3, real-stacked), compute ‖𝓛_diag⁻¹𝓒‖ in a weighted sup norm close to the proof's (W-weights / η-Gaussian
weights), and its spectral radius. If < 1 with margin, R₀ = 100 stands for the street with a computer-assisted exterior inverse; if not, 421's R_s ≈ 220.
