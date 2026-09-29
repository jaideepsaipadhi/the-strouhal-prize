# MID_K0GRADCIRC: uniform analytic tail for the weighted Oseen Hessian (mid_k0gradcirc_, round 1, awaiting referee)
Notation is as in mid_k0grad_GRADOUT.md §1. We write ζ = a|z|, t = a·d(z) ∈ [0, 2ζ], η = t/ζ, c = 1−η, s² = η(2−η) ≤ 2t/ζ, A = √(π/2), and κ_n = e^ζ K_n(ζ).
The quantity is Q(z) := ‖∇²Φ(z)‖ |z|^{3/2} e^{ad/2}. Since e^{az₁} = e^{−t}e^{ζ}, we have
  Q = (a^{3/2}/π) ζ^{3/2} e^{−t/2} ‖[κ-brackets of GRADOUT §1]‖.

## Result [PROVED by hand; constants evaluated in float]
For every z ≠ 0:
  **Q(z) ≤ B(ζ) := P·[L₀ + √(2/ζ)(2.676 + 0.569/ζ) + 8.07/ζ]**,
where P = a^{3/2}A/π = 17.6309 and L₀ = sup_{t≥0} e^{−t/2}|2t−1| = 4e^{−5/4} = 1.14602, attained at t = 5/2.
B is decreasing in ζ, so sup_{|z|≥r0} Q ≤ B(a r0), with no cap on r. Also
  **lim sup_{|z|→∞} Q = P·L₀ = 20.2054 exactly.**
The lower bound comes from fixing t = 5/2 and letting ζ→∞: then h₂₂ → A(2t−1)e^{−t/2}, and ‖H‖ ≥ |h₂₂|.
Hence sup_{|z|≥r0} Q lies in [20.2054, B(a r0)] for every r0.

| r0 | 0.5 | 1 | 25 | 100 | 200 | 1e3 |
|---|---|---|---|---|---|---|
| B(a r0) | 70.57 | 50.78 | 24.44 | 22.21 | 21.60 | 20.81 |
| old C₂ (GRADOUT) | 126.75 | 110.65 | — | 81.57 | — | — |

This rigorous bound is uniform in r. It supersedes the float grid (r ≤ 1e5) as the justification. It also tightens C₂ by a factor of 1.8 to 3.7. For example, 81.57 becomes 22.21 at R = 100.

## Proof
1. **Bessel enclosures.** These are Hankel expansions with the Watson/DLMF 10.40(ii) remainder: for real ν and ζ > 0, the remainder after ℓ ≥ |ν|−½ terms has the sign of, and is at most, the first omitted term. This gives
   κ₀ = A ζ^{−1/2}(1+ε₀) with ε₀ ∈ [−1/(8ζ), 0], and κ₀ ≤ Aζ^{−1/2}(1 − 1/(8ζ) + 9/(128ζ²)).
   κ₁ = A ζ^{−1/2}(1+ε₁) with ε₁ ∈ [0, 3/(8ζ)], and κ₁ ≥ Aζ^{−1/2}(1 + 3/(8ζ) − 15/(128ζ²)).
   Hence e^ζ(K₁−K₀) = Aζ^{−3/2}(½+ε_δ) with ε_δ ∈ [−3/(16ζ), 0].
2. **Rescaled entries** (h_ij := ζ^{3/2}·bracket/A):
   h₂₂ = (2t−1) + E₂₂, with E₂₂ = 2tε₀ − (t²/ζ)(1+ε₀) + 2s² + ε₁(2s²−1), where 2s² ≤ 4t/ζ.
   So |E₂₂| ≤ (t² + 4.25t + 0.375)/ζ.
   h₁₁ = (t²/ζ)(1+ε₀) − 3η + 2η² − 2ε_δ c + ε₁(2c²−1).
   So |h₁₁| ≤ (t² + 7t + 0.75)/ζ, using 2η² ≤ 4η and |c| ≤ 1.
   h₁₂ = s[−t(1+ε₀) − ½ − ε_δ + 2c(1+ε₁)].
   So |h₁₂| ≤ √(2t/ζ)(t + 2.5 + 0.9375/ζ).
3. **Norm and weight.** For a symmetric 2×2 matrix, ‖H‖ ≤ max(|h₁₁|,|h₂₂|) + |h₁₂|. The weight sups used are
   sup t²e^{−t/2} = 16/e² = 2.165, sup t e^{−t/2} = 2/e = 0.736, sup √t e^{−t/2} = e^{−1/2} = 0.6065, sup t^{3/2}e^{−t/2} = (3/e)^{3/2} = 1.1594.
   They give e^{−t/2}max(|h₁₁|,|h₂₂|) ≤ L₀ + 8.07/ζ and e^{−t/2}|h₁₂| ≤ √(2/ζ)(2.676 + 0.569/ζ). Multiplying by P gives B. ∎

## Monotonicity along rays
Monotonicity is NOT proved and is not needed. The bound above makes the sup-on-circle reduction unnecessary. Float evidence is consistent with a sup attained at r = r0 and decreasing to the limit.

## Checks (float, mid_k0gradcirc_consts.py, <5 s)
Exact Q was evaluated on r ∈ [0.5, 1e8] (300 log points, 8002 angles). The max of Q/B is 0.99990 < 1, with the ratio → 1 as r → ∞, as the limit statement predicts. The float grid sup 20.22 at r0 = 100 (mid_k0gradfix) matches P·L₀ = 20.205 and t = 2.5. These checks are float sanity checks only; the bound is by hand.

## Status
- VERIFIED by proof: the bound B(ζ) for all z, and the exact limsup 20.2054.
- Arithmetic: the decimal constants were rounded upward by hand. The evaluation of B is float and is not interval-certified, but the margins are ≥ 1e-3 relative.
- OPEN: pointwise monotonicity in r (not needed). Consumers of C₂ (mid_k0grad §2–3, mid_k0bud) may substitute B(aR).
- No MORNING_RUNS entry.
