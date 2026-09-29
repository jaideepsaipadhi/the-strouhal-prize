# ASM_K0OP — the operator (not only the majorant) is unbounded for data in |y|>=R (asm_k0op_, round 1, awaiting referee)
This is pure math. The only computation was a <1 s evaluation of the closed-form constant. There is no MORNING_RUNS entry.
Norms are exactly as in ASM_K0CAP:
- input Y0 = sup_{|y|>=R} Ŵ(y)²|G(y)|, with G = 0 on |y| < R;
- output sup Ŵ(x)|ω(x)|, where ω = −∇Φ*G = −∫∇Φ(x−y)·G(y)dy.
The weight is Ŵ² = (1+r)(1+min(s,h)) with h = 1 (tanh-smoothed s ≤ min-capped s, so the bounds below also hold for s_h = h·tanh(d/h), since s_h ≤ min(d,h)). a = 12.5, and the kernel is the whole-plane Oseen Φ, as in K0O, K0F and N57B.

## Theorem (option (a): N57B shifted into |y| >= R) [PROVED, modulo N57B's accepted kernel bound]
Fix R ≥ 1 and h. Let L ≥ 1 be large, x = (L,0), and M := max(R+1, √(2L/a)). Put θ₀ = (aρ)^{−1/2} and
  E = {y = x − ρ(cosθ, sinθ): |θ| ≤ θ₀, L+M ≤ ρ ≤ 2L},   G(y) = 1_E(y)·Ŵ(y)⁻²·∇Φ(x−y)/|∇Φ(x−y)|.
Then (i) E ⊂ {|y| ≥ R}, (ii) Y0(G) ≤ 1, and (iii)
  Ŵ(x)|ω(x)| ≥ c_h·ln((1+2L)/(1+2M)),   c_h = c₀√a/(2√2(1+h)), c₀ = (2/π²)e^{−1/2}√(π/2) = 0.1540,
so c₁ = 0.0963 at h = 1. As L → ∞ the right side is ~ ½c_h·ln L, so it is unbounded.

Proof.
(i) y₁ = L − ρcosθ and ρ(1−cosθ) ≤ ρθ₀²/2 = 1/(2a). Hence |y| ≥ −y₁ ≥ ρ − L − 1/(2a) ≥ M − 0.04 ≥ R.
(ii) This holds by construction. G is measurable and bounded, with compact support.
(iii) There is NO sign cancellation: ∇Φ(x−y)·G(y) = Ŵ(y)⁻²|∇Φ(x−y)| ≥ 0 on E, so |ω(x)| = ∫_E |∇Φ(x−y)| Ŵ(y)⁻² dy.
- On E, d(x−y) = ρ(1−cosθ) ≤ 1/(2a). N57B §1 (accepted) gives ∫_{|θ|≤θ₀} ρ|∇Φ| dθ ≥ c₀√a ρ^{−1/2}, via |∇Φ| ≥ |∂₂Φ| = (a²/π)e^{az₁}K₁(aρ)|sinθ| and e^ζK₁(ζ) ≥ √(π/2ζ).
- |y₁| ≤ ρ − L and |y₂| ≤ ρθ₀ = √(ρ/a) ≤ √(2L/a) ≤ ρ − L, so |y| ≤ 2(ρ−L). Because min(s,h) ≤ h, Ŵ(y)⁻² ≥ 1/((1+h)(1+2(ρ−L))). This needs no condition on s_y, since the cap only helps.
- Ŵ(x) = √(1+L) because d(x) = 0.
Therefore
  Ŵ(x)|ω(x)| ≥ √(1+L)·c₀√a(2L)^{−1/2}(1+h)⁻¹ ∫_{L+M}^{2L} dρ/(1+2(ρ−L)) ≥ c₀√a/(√2(1+h))·½ ln((1+2L)/(1+2M)). ∎
Remark (consistency with N57B, corrected by asm-k0op-fix-remark): N57B §1's 0.048·(2/(1+h)) is the coefficient of log L, and it equals c_h/2 = c₀√a/(8√2)·(2/(1+h)) = c₀√a/(4√2(1+h)) (= 0.0481 at h = 1). The asymptotic ½c_h·ln L above matches it exactly, so there is no discrepancy.

Values (evaluated in <1 s, h = 1):
| L | R | lower bound on Ŵ(x)|ω(x)| |
|---|---|---|
| 1e6 | 200 or 50 | 0.75 |
| 1e10 | 200 | 1.20 |
| 1e20 | 200 | 2.31 |
(At L = 1e6, M = √(2L/a) = 400 for both R, so the two values coincide.)
Hence there is no finite C with sup Ŵ|∇Φ*G| ≤ C·Y0(G) on data supported in |y| ≥ R, for R = 200, R = 50, or any R. This closes the gap left in ASM_K0CAP §2 ("I did not re-check that N57B's sector data can be placed in |y| ≥ R"). Ĉ_I = Ĉ_N = ∞ is now an OPERATOR statement, not only a statement about the majorant.

## Regularity of G
If Y requires continuous (or C^α) flux, take G_ε = mollified (1_{E_ε}·Ŵ⁻²·∇Φ/|∇Φ|), with E_ε a compact subset of E minus an ε-neighbourhood of its boundary, times a cutoff 0 ≤ χ ≤ 1. Then |G_ε| ≤ Ŵ⁻²·(1+o(1)), because Ŵ is continuous on the compact support. Also ∇Φ(x−·) ∈ L¹_loc away from y = x, and x ∉ Ē since ρ ≥ L+M. So ω_ε(x) → ω(x) by dominated convergence. The lower bound therefore survives for smooth data, up to a factor 1−o(1). The Hölder seminorm of G_ε blows up as ε → 0. So if Y0 includes a C^α seminorm, the statement stays true only for the sup part; with a C^α seminorm of order 1, use a fixed ε: E has θ-width ~ ρ^{1/2} ≥ 1, and a smooth G with bounded C^1 norm fits, so it is still unbounded. This last point is argued, not written in full. [PLAUSIBLE]

## Option (b) (upstream strip G_n = 1_{x<−n, R≤y≤R+1}/Ŵ²) — not needed, not pursued
This data has a fixed direction, and ∇Φ changes sign across the wake axis. The sector construction above avoids that cancellation entirely, so (b) is redundant.

## Status
- PROVED: all-Ŵ k=0 operator unbounded for data in |y| ≥ R (every R ≥ 1, every h), with explicit rate c_h·ln L.
- Inherited (accepted N57B): the ∂₂Φ lower bound.
- PLAUSIBLE: the C^α-data variant.
- Scope: whole-plane kernel only. A cylinder correction is not treated; it would be a bounded perturbation near the body, and x is far downstream here.
- Consequence (unchanged from K0CAP §4): R-b with Y0 = sup Ŵ²|G| cannot close. Choose R1 (uncapped W² flux row) or R2 (log-weakened output). That decision is OPEN for asm_norm_rb / the referee.
