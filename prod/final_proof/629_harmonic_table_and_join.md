# 629 — Certified far-wake resolvent table (best scaling per harmonic), and what the join at x = 2600 needs

## Certified ‖𝓛_k⁻¹‖_{W,L²} (discrete; inertia with endpoint verification; shift checked against the margin)
| k | domain / grid | scaling (g_i, g_o) | certified ≤ | free Oseen 1/ε_k |
|---|---|---|---|---|
| 1 | stretched [100, 2600] | 0.03, 1 | **156.5** | 170 |
| 1 | uniform [100, 1000] | 0.03, 1 | 148.0 | 170 |
| 2 | uniform [100, 600] | 0.01, 10 (626) | **35.9** | 43 |
| 2 | uniform [100, 600] | 0.03, 1 | 37.9 | |
| 3 | uniform [100, 400] | 0.01, 10 (626) | **8.7** | 19 |
| 3 | uniform [100, 400] | 0.03, 1 | 28.5 | |
| 4 | uniform [100, 400] | 0.01, 10 (626) | **6.4** | 11 |
| 4 | uniform [100, 400] | 0.03, 1 | 25.7 | |

- The block bound depends on the ψ scaling. Small g_i with large g_o is tight but has a wide dynamic range, so it is admissible only when the eigenvalue margin is large (k ≥ 2). Balanced scaling is needed at k = 1, where the margin is small.
- **The scaling is a free choice per harmonic, so the best certified value stands for each k.**

## The join at x = 2600 (not yet written; what it has to show)
1. **Global problem.** On [100, ∞) the operator is 𝓛 = 𝓛^{(1)} on [100, X] plus the tail on [X, ∞), with X = 2600.
2. **What does not work.** A partition-of-unity glue G = χ₁𝓛₁⁻¹χ̃₁ + χ₂𝓛₂⁻¹χ̃₂ leaves commutators [𝓛, χᵢ] ~ U/ℓ + ν/ℓ². With ‖𝓛ᵢ⁻¹‖ ~ 150–800, this needs overlap ℓ ≳ 10³, and the tail's crude inverse (Neumann at coupling 0.79: 170/(1 − 0.79) ≈ 810) makes it worse. **This route is too loose.**
3. **The better route uses causality.** Information goes downstream:
   - for transport, the upstream influence decays like e^{−2λ|Δx|} = e^{−25|Δx|};
   - for the elliptic ψ coupling, |∇ψ| from vorticity at distance s is ~ 1/s.

   So the effect of the tail on the [100, X] solution is a perturbation of size ≲ ∫_X^∞ |ω_tail|/(x − x′) dx. The tail vorticity is itself driven only by what flows across X, which is controlled by the certified strip.

   This gives a block-triangular system with a small upper-right block, size ≈ (Biot–Savart from the tail) ≲ ‖ω_tail‖·(1/ℓ_eff). The production term multiplies it by |∇Ω_W(x < X)|, which is supported in the near wake, far from X: distance ≥ X − 1000 = 1600, so the factor is ≲ 1/1600 × 12.3/100^{1/2} ~ 8e-4. **Tiny.**
4. **Draft lemma (to verify).**
   ‖𝓛⁻¹‖ ≤ ‖𝓛₁⁻¹‖ + ‖𝓛₂⁻¹‖·‖E₂₁‖·‖𝓛₁⁻¹‖ + O(δ), where E₂₁ is the downstream hand-off across X and δ is the upstream elliptic leak (~8e-4·‖𝓛₂⁻¹‖ ~ 0.6).

   That last product is not small enough with ‖𝓛₂⁻¹‖ ≈ 810. **So the tail needs a better inverse than the crude Neumann.** Lemma R on pure transport would give 170, and the leak would then be ~0.14, which is fine. That makes the real sub-task **"tail ≈ free transport, rigorously"**: show that the production term beyond X is negligible in operator norm. Numerically ‖T‖ is already 0.09 at X = 1000, so a direct rigorous bound on ‖C‖ restricted to x ≥ X should suffice. Use the size estimate |∇Ω_W| ≲ 12.3x^{−3/2} together with Biot–Savart's L²-weighted bound restricted to the tail. 622 bounded this along the kernel and was pessimistic; a better choice is the operator norm ‖C‖_{W→W} ≤ sup_{x≥X}(W|∇Ω_W|)·‖BS‖, which is sharper because it measures C directly rather than integrating it along the free-transport kernel.

## Checking the "tail ≈ free transport" route (same day): NOT closable by size estimates
1. **Production C on the tail.** Using HLS (Biot–Savart L^{4/3} → L⁴) together with ‖1/W‖_{L⁴} < ∞, ‖C_tail‖ is controlled by ‖W∇Ω_W‖_{L⁴(x≥X)}, which is ~x^{−1} and fine. But ‖𝓛⁻¹‖ ≈ 150 multiplies it, so it is small only for large X.
2. **Wake-transport perturbation (U_b − 1)∂ₓ + V_b∂_y relative to free Oseen.** The free resolvent times ∂ₓ has norm ≈ U/(νkΩ) = 65 at k=1, because of the near-resonant long waves at ξ₁ = kΩ/U. Times the deficit d(x) = 1.97/√x, this is < 0.5 only for x > 6.5e4. Numerically the transport perturbation changes the norm by **< 10%** (152 vs 168, 624), but a size bound cannot see that: the phase cancellation is the whole effect.
3. **Energy method.** Re⟨𝓛ω, ω⟩ = ν‖∇ω‖² controls no L² mass. Long waves make any energy-only argument fail, consistent with ε₁ = ν(Ω/U)² being tiny.

**So the tail beyond the certified strip is a genuine remaining gap.** Size-based perturbation fails at reachable X. The options:
- **(a) Certify further downstream.** Strengthen the stretched grid, or use a streamwise-spectral (Fourier/WKB-in-x) discretization so the long-wave scale is resolved cheaply: at x ≥ 2600 the k=1 field is ≈ e^{iΩx/U} × slowly varying, so factor out the phase and discretize the slowly varying envelope on a grid of spacing ~b.
- **(b) Phase-aware tail lemma.** Factor ω = e^{ikΩx/U}·a(x, y) explicitly. The envelope equation for a has no resonance, since the phase has been removed, and its operator should be perturbative in d with an O(1) constant rather than 65. **This looks like the right analytic move, and it is the same as (a) done analytically.**
