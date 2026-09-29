# ASM_U0S3A: the ∂E half of A₂ (asm_u0s3a_, round 1, awaiting referee)
Pure math. Only a few-second crude quadrature sanity check was run (asm_u0s3a_check.py). No MORNING_RUNS entry.

Setting (as in ASM_U0S2 §1, §4): u₂^{∂E}(x) = ∫ k(x−y)·g(y) dy with k = ∇E, E = (2π)⁻¹log|z|; Fix(S): g₁ odd, g₂ even in y₂;
G = sup W²|g| (Euclidean |g|), W² = (1+|y|)(1+s), s = |y|−y₁. ν does not enter (the ∂E kernel is ν-free).

## Lemma 1 (exact pairing) [PROVED]
With S = diag(1,−1), ȳ = Sy: g(ȳ) = −S g(y) and ∇E(Sz) = S∇E(z). Hence for x₂ > 0
  u₂^{∂E}(x) = ∫_{y₂>0} [∇E(x−y) − ∇E(x̄−y)]·g(y) dy,
and, writing ∇E(z) ≅ 1/(2π z̄) in ℂ, |1/a − 1/b| = |a−b|/|a||b| gives EXACTLY
  |∇E(x−y) − ∇E(x̄−y)| = x₂ / (π |x−y| |x̄−y|).
So |u₂(x)| ≤ (G/π) F(x),  F(x) = ∫_{y₂>0} x₂ /(|x−y||x̄−y|) · W(y)⁻² dy.  (u₂ odd ⇒ x₂<0 symmetric, u₂=0 on the axis.)
Tool: half-plane angular identity ∫₀^π dθ/(1+2ρ sin²(θ/2)) = π/√(1+2ρ)  (s = 2ρ sin²(θ/2)).

## Lemma 2 (region bounds), L = |x| [PROVED; uses nothing about ρ ≥ R, so data may live on all of ℝ²]
- I  far, |y| ≥ 2L: kernel ≤ 4x₂/ρ² ≤ 4L/ρ²; angular identity ⇒ F_I ≤ 4πL/√2 ∫_{2L}^∞ ρ^{−5/2} = (2π/3) L^{−1/2}.
- II near origin, |y| ≤ L/2: kernel ≤ 4x₂/L² ≤ 4/L; ∫ W⁻² ≤ π∫₀^{L/2}(1+2ρ)^{−1/2} ≤ π√L ⇒ F_II ≤ 4π L^{−1/2}.
- III annulus L/2 ≤ |y| ≤ 2L (the wake-log region; pairing is what kills the log):
  1+s ≥ 1 + y₂²/(4L) there (y₁≥0: s = y₂²/(ρ+y₁) ≥ y₂²/4L; y₁<0: s ≥ ρ and y₂²/4L ≤ ρ²/4L ≤ ρ/2 since ρ ≤ 2L), and 1/(1+ρ) ≤ 2/L.
  y₁-integral, a=|x₂−y₂|, b=x₂+y₂: ∫_ℝ dt/√((t²+a²)(t²+b²)) ≤ (2/b)(1+asinh(b/a)) ≤ (2/b)(1+ln(1+2b/a)); x₂/b ≤ 1.
  y₂-integral with w = 1/(1+y₂²/4L), ∫₀^∞ w = π√L: for y₂ ≥ 2x₂, ln(1+2b/a) ≤ ln 7; for y₂ < 2x₂, ≤ ln 7 + ln₊(x₂/|x₂−y₂|);
  on (0,x₂/2) that is ≤ ln 2; on [x₂/2,2x₂] use w ≤ w(x₂/2) and ∫ln₊ ≤ 2x₂, with 2x₂/(1+x₂²/16L) ≤ 4√L.
  ⇒ J ≤ [2π(1+ln 14) + 8]√L = 30.865√L,  F_III ≤ (2/L)J = 61.73 L^{−1/2}.
Regions by x: wake (x₂ ≪ √L), lateral (x₂ ~ L) and upstream are all covered by the same bound; the only x-dependence
in III is through x₂, handled uniformly by the ln₊ split (wake: log removed by the factor x₂/b; lateral: by w(x₂/2)).

## Theorem [PROVED]
|u₂^{∂E}(x)| ≤ (1/π)(2π/3 + 4π + 61.73) G L^{−1/2} = 24.32 G |x|^{−1/2}, hence
  sup_{|x|≥R} (1+|x|)^{1/2}|u₂^{∂E}| ≤ 24.32·√(1+1/R)·G:   R=50: ≤ 24.57 G;   R=200: ≤ 24.39 G   (ν = 0.04; ν-independent).
Combined with the proved ν∂Φ half (0.7278·C_I, C_I ≤ 140 accepted):  A₂ ≤ (24.57 + 0.7278 C_I) G ≤ 126.5 G (R=50), 126.3 G (R=200).

## Sanity check [ESTIMATED, crude log-polar quadrature, seconds]
(1+L)^{1/2}F/π at L ∈ {50,200,1000}, six directions: max ≈ 2.1 (wake-diagonal), growing slowly with L like the expected O(1) limit.
The proved 24.32 is ~10x conservative (crude constants in III), but valid.

## Caveats / remaining
1. Assumes the u₂ kernel is the free-space ∇E (N57V/U0S2 representation); any Γ_R boundary-layer correction to the Green function is not covered (same open item as U0S2's Γ_R term).
2. Constant is loose; sharpening III (exact AGM y₁-integral, W⁻² ≤ 1/((1+ρ)(1+s)) without 2/L) could give ~5x.
