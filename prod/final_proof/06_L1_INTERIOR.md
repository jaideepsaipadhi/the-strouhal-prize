# 06 — Leaf N4-k0i: the interior k = 0 self-interaction monomial L1

Source: sources/ASM_THEOREM §12 and ASM_R1ADOPT §3, row L1. That row was marked "OPEN, BLOCKING".

## The term

In the k = 0 vorticity row, the quadratic part of F contains g = ∇^⊥ψ₀·∇ω₀ = ∇·(ω₀∇^⊥ψ₀). This is the flux form, and it uses ∇·∇^⊥ψ₀ = 0.

The R1 norms involved are:
- Y0: data g = ∇·G, measured by inf sup W²|G| (plus mass);
- e = sup W|ω₀| (plus its C^α_W part);
- a₀ = sup|∇ψ₀| (plus C^α), weight 1.

## Why it was called blocking

With G = ω₀∇^⊥ψ₀, the bound is W²|G| ≤ W·(W|ω₀|)·|∇ψ₀| ≤ W·e·a₀. The leftover factor W is unbounded on the whole plane.

- The weight on e cannot be improved: the Oseen inverse turns W²-flux data into ω decaying only like W⁻¹. This is the accumulation along the wake (ASM §9.2, a PROVED model).
- a₀ cannot be weighted: ASM_K0G and ASM_RBWA show weight 1 is the only deliverable weight.

## Lemma L1-int (PROVED)

On the interior disc D_R = {1 ≤ r ≤ R},

  sup_{D_R} W²|ω₀∇^⊥ψ₀| ≤ κ_R · e · a₀,  with κ_R := sup_{D_R} W = √((1+R)(1+2R)).

**Proof.** W² = (1+r)(1+r−x₁) is increasing in r and maximal at x₁ = −r. Take G = ω₀∇^⊥ψ₀ in the infimum. ∎

The bilinearity gives the Lipschitz statement directly: the same bound holds with (ω₀, ψ₀) replaced by (ω₀ − ω̄₀, ψ₀) and (ω̄₀, ψ₀ − ψ̄₀), so the coefficient is κ_R.

| R | κ_R |
|---|---|
| 50 | 71.77 |
| 100 (spectral disc) | **142.48** |
| 200 | 283.90 |

So L1 is **not blocking**: it is a finite constant. What is lost is the convenient normalisation Lip(DF) ≤ 1 on the Y0 row.

## Consequence for the NK budget (arithmetic; the inputs are INDICATIVE)

- **Lipschitz bound.** On the k = 0 row, Lip_int ≤ (1 + θ_H π) + κ_R. This counts the L2 monomial d·a₁ and L1 in the same row, summed conservatively, with R = 100 and θ_H = 1. That gives **Lip ≤ 146.6**.
- **Z₂.** Z₂ ≤ ‖A‖ · 146.6.
- **Required residual.** With ‖A‖ ≈ 3.2e3 (the k = 0 sup constant C_Φ C_I, ASM_R1ADOPT Z2 row) and Z₀ = 0, the closing condition (1 − Z₀)² > 4 Z₂ ‖A‖ ‖F(x̄)‖ requires **‖F(x̄)‖_Y ≲ 1.7e-10**. That is 6× tighter than the working target of 1e-9. For a spectrally converged x̄ this is still reachable in double precision, since typical residuals are 1e-12 to 1e-13 once resolved. An interval evaluation must confirm it (leaf N2).

## The region this lemma does NOT cover (flag)

- **What is covered.** L1-int covers only the spectral disc r ≤ 100. LIP_K0_RESOLUTION covers the downstream exterior x > R₀ = 200 in the similarity norm.
- **What is not covered.** The k = 0 quadratic term in the rest of the exterior:
  - the annulus 100 < r < 200;
  - the non-wake region r > 100 with x₁ < R₀.
- **What that region needs.** It must be handled inside the exterior formulation, i.e. the computed DtN plus group A. It must be stated there as a nonlinear remainder, with its own bound.
- **~~Grounds for optimism~~: WITHDRAWN (same day, referee).** Putting an extra sector norm e′ = sup_Σ W²|ω₀| in X fails. The Oseen inverse accumulates flux data along the streamline behind x, and that streamline stays inside the sector.
  - Heat-kernel scale: ∫_{|z|<ρ} |∇Φ| ≈ 2√(ρ/(πν)).
  - So the inverse only delivers W²|ω| ≲ √(r/ν)·‖g‖_{Y0}. L1 then costs √(r/ν) instead of W: better, but still unbounded.
  - The orbit's own exponential smallness does not help, because Lipschitz bounds must hold on the whole NK ball.
- **Route that should work (MISSING lemma).** Pose the k = 0 exterior in anisotropic *velocity* weights of Farwig type, where the quadratic term u·∇u gains decay the Oseen inverse returns. Equivalently, extend the group-A similarity/energy norm from x > R₀ to all of r > 100. This is the "Farwig anisotropic Y/X" item already on the group-A list.
- **T2 depends on the same leaf.** ASM_T2REG §3.4(c) (decay of the mean velocity, u → e₁) reduces to this same leaf, so one lemma closes both.


## Referee corrections (2026-09-26)
1. **Factor 2.** With a max-type X, a bilinear term gives Lip ≤ 2κ_R. So Lip ≈ 289, and the residual target is ≈ **8.5e-11**, not 1.7e-10. Use this until the convention is fixed.
2. **Localisation.** Y0 is an infimum over global G, and cutting it off to D_R produces a term ∇χ·G. That term, and the gluing to the exterior momentum-flux norm at R₁ = 100, are unaccounted for.
3. **Components not bounded.** L1-int bounds only the sup part of Y0, not the mass or Hölder components.
