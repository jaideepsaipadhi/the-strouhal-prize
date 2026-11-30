# 630 — Phase-factored (envelope) discretization: grid-robust to 1% at dx = 4, and it reaches x = 10⁴. The k=1 far-field norm rises to ≈ 168 there, approaching the free-Oseen value of 170. The rigorous tail now reduces to one statement: the wake can only decrease the far-field norm relative to free Oseen.

## Method (tneum.py, PH=1)
ω = e^{iκx}a and ψ = e^{iκx}φ, with κ = −kΩ/U. This is an exact unitary change of variables (|e^{iκx}| = 1), so W-weighted L² norms are unchanged. Every ∂ₓ becomes ∂ₓ + iκ, and Δ becomes Δ + 2iκ∂ₓ − κ². The envelope varies on the wake scale b ~ 0.4√x, not on the 16.4 wavelength.

## Validation, k=1, [100, 1000], dy = 0.75 (lnorm.py)
| discretization | dx | ‖𝓛₁⁻¹‖ |
|---|---|---|
| unfactored | 1.5 | 145.4 |
| phase-factored | 1.5 | 155.5 |
| phase-factored | **4.0** | **157.0** |

- The phase-factored form is grid-robust: 1% change for a 2.7× coarser x-grid.
- The unfactored dx = 1.5 result is about 7% low, from dispersion error at 11 points per wavelength. **For the FD → continuum item, use the phase-factored form**, and the discretization error budget shrinks accordingly.

## Far extension (PH, stretched x: dx 4 → 17; y to 150; real dim 6.4e5)
[100, 10⁴]: ‖𝓛₁⁻¹‖ ≈ **167.7**. On [100, 1000] it was ≈ 157.

The norm creeps up toward 170 as the domain grows. The worst mode moves downstream, where the deficit d → 0 and the wake's stabilizing effect (623) fades. So the true full-domain constant is ≈ 170 = 1/ε₁, the free-Oseen value. That value is exactly bounded by Lemma R (≤ 1/[ε(U + νε)] ≈ 170.4 for the free operator).

## What the tail needs (the last analytic piece for k ≥ 1)
**Claim (Wake Domination):** for x ≥ X and k ≥ 1, ‖𝓛_k⁻¹‖ ≤ ‖𝓛_{k,free}⁻¹‖·(1 + o(1)).

Evidence: certified ≤ 156.5 to x = 2600; numerical 167.7 to 10⁴ against free 170; 623's response ratios ≤ 1.14 locally and < 1 downstream.

Why the easy proofs fail (629): size bounds lose the factor U/(νκ) = 65, and energy methods have no L² coercivity.

Candidate proof: in the envelope variables, the wake transport splits into
- a **purely imaginary potential** iκ(U_b − 1), which has |kernel| domination by Feynman–Kac / Kato;
- a small real drift (U_b − 1)∂ₓ + V_b∂_y, of size d ≤ 0.04 for x ≥ 2600, relative to U = 1, with no resonance factor once the phase is removed;
- the residual complex drift −2iνκ∂ₓ (2νκ = 0.031) and the production term (‖T‖ ≈ 0.09).

The only obstruction to a clean domination argument is the complex drift term. The next step is to check whether a Girsanov-type change of measure absorbs it with a factor e^{O(νκ²/U)·…}, or whether it can be treated as an O(0.03) perturbation in the envelope norm.

## Memory note for the certificate
Real dim 6.4e5 exceeds the LDLᵀ limit (~3.9e5). To certify to x ≈ 6000, coarsen y in the outer region (dy up to 5) and use dx = 6. The phase factoring makes this accurate.
