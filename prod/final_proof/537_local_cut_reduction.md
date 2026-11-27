# 537 — Reduction: a local cut (separable symmetric form with radial potential) shrinks the certificate 10–30×, down to the size of the existing integ6c runs

## Where 535/536 wasted dofs
- The global Stokes cut κ_c = 10 applied the near-wall strain condition (σ′ = 1.05) over the whole disc of area 7.2e3. The local requirement is tiny in
  the far field.
- 535's creation bound used sup|∇U| = 6.5, also globally.
- **Both conditions are local.** The decay needs ν′κ² > S_eff(x) + ρ₀. The buffer needs ν′κ′² > c·|∇U(x)|Φ* + S_eff + ρ₀.

## The cut: a function of a separable Schrödinger-type operator
- Let H = −Δ + V(r), with V(r) = 2(max_θ S_eff(r) + ρ₀)/ν. This is a radial potential, so H commutes with ∂_θ and is per-m separable.
- Band: P_N = 1_{H ≤ 0}. Buffer: P_{N′} = 1_{H′ ≤ 0}, with V′ = 2(1.6·max_θ|∇U| + S_eff + ρ₀)/ν.
- **Lemma 1, local version (proved like 535):** on Ran P_T, ⟨Ly, y⟩ ≤ −(ν/2)‖∇y‖² + ∫(S_eff + Hardy)|y|² ≤ −ρ₀‖y‖². The min–max principle on H gives the
  last step directly, with no global Poincaré.
- **Lemma 2, local version (creation):** P_T L P_N = [P_T, L]P_N. The viscous part commutes with H up to [Δ, V] = O(∇V). Advection gives
  [f(H), U·∇], controlled through [H, U·∇] = [V, U·∇] + [−Δ, U·∇]:
  - the free stream U∞·∇ commutes with −Δ, leaving only −U·∇V, which is O(|U||V′|);
  - the variable part gives O(|∇U|) terms.

  So **the creation is O(|∇U| + |U||∇V|/V)**. The cell-Péclet term |U|κ of 528 is absent, because the cut is a function of an operator that commutes
  with the free-stream advection up to the slowly varying V. At r ≈ 20 this is |∇ log V| ~ 1/r ~ 0.05.

## Sizes (semiclassical counts N ≈ (2/4π)∫V dA, from the 530 fields; max over θ, so wake-strength all round)
| | ρ₀ = 0.25 (1-period shooting, e^{−ρ₀T} = 0.017) | ρ₀ = 0.06 (4-period shooting, e^{−4ρ₀T} = 0.02) |
|---|---|---|
| band N | 2.0e4 | 8.9e3 |
| buffer N′ | 3.7e4 | 2.6e4 |
| m_max(r) = κ′(r)·r at r = 1.2 / 5 / 20 / 47 | 20 / 46 / 124 / 230 | 20 / 43 / 108 / 178 |

**The buffer fits in the existing integ6c export:** MM = 256, nb = 177, with 9e4 real dofs ≥ 3.7e4. Near the wall it needs radial κ ≈ 17 at r ≈ 1.2,
which is inside gal's graded zone. **About 3 min per period** (measured), against the 30–60 min of 536.

The angle-resolved field (max over time only) gives N ≈ 3e3–1.2e4. A θ-dependent V would shrink the band another 2–3×, at the cost of separability.

## 1-period vs multi-period shooting
n periods: decay e^{−ρ₀nT}, b_n = ‖(I − M^n)⁻¹‖ with amplitude factor κ_eff/(1 − μ_aⁿ) (better for larger n), and Z₂ grows about ∝ n.
n = 4 halves the band at roughly the same NK margin (2Y₀bZ₂ goes from about 0.05 to about 0.1 with b_4 ≈ 3.5/(1 − 0.41) ≈ 6, Z₂ ×4, Y₀ ×(1–2)).

## Revised resources (this machine)
- Top eigenvalues for b, Γ, Γ*, Φ* and the leak ‖P_{N′∖N}MP_N‖: about 20–40 period runs each at 3 min, so **1–2 h per quantity in floating point**.
- Validation without full interval propagation: a rigorous a-posteriori step residual per step (one interval evaluation of the residual), plus
  - local Lemma 1 for the tail;
  - a bootstrap ‖Φ − Φ_num‖ ≤ ∫‖Φ‖‖res‖ for the band.

  This is about 2× the float cost, not 10×.
- **Total: about 5–10 h of runs. Feasible here, in pieces.**

## Analysis items left on paper
- The constant in Lemma 2 local: a Helffer–Sjöstrand bound ‖[f(H), U·∇]‖ ≲ ‖[H, U·∇]‖·sup|f′|-type constant, with boundary terms at the wall,
  where U = 0 and no-slip helps.
- Rigorous S_eff and ∇U bounds from the validated orbit: interval evaluation of gal's coefficients on a grid plus a Lipschitz tail.
