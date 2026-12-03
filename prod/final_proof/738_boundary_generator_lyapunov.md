# 738 — The boundary artefact isolated per Fourier mode: stable but strongly non-normal Oseen closure; no cheap block-diagonal Lyapunov fix

lyap.py probes the zero-data implicit map R_m(d = 1) = (M + νA′)⁻¹M with the stepper's boundary rows (disc_filt), per m, in filled
coordinates. It sets K_m = R⁻¹ − I, so L_m = −K_m is the viscous + Oseen-boundary generator with no base flow.

| m | max Re λ(L) | ‖R‖_E | min eig sym(K) in E | Lyapunov G_L / E range |
|---|---|---|---|---|
| 0 | −3.9e-4 | 1.00 | +7.8e-4 | [2.3e-5, 1.3e3] |
| 1 | −3.7e-4 | **4.30** | **−83** | [2.3e-5, 3.4e3] |
| 2 | −4.6e-4 | 3.09 | −54 | [2.3e-5, 1.7e3] |
| 3 | −7.0e-4 | 2.56 | −42 | [2.3e-5, 9.9e2] |
| 5 | −1.3e-3 | 2.05 | −30 | [2.3e-5, 4.7e2] |
| 10 | −3.6e-3 | 1.55 | −18 | [2.3e-5, 1.5e2] |
| 20 | −1.1e-2 | 1.23 | −10 | [2.3e-5, 47] |
| 40 | −3.8e-2 | 1.03 | −5.5 | [2.4e-5, 14] |
| 64 | −8.9e-2 | 0.93 | −3.4 | [2.4e-5, 5.7] |

## Reading
- **Stable but non-normal.** Every per-m generator is stable (spectrum in the left half-plane). But it is strongly non-normal in the disc
  energy: the symmetric part is negative down to −83 at m = 1, and the decay shrinks like 1/m with m.
- **Pure boundary effect.** This is the Oseen closure alone; there is no base flow in these maps. So 736's one-step jump is a property of the
  discrete boundary closure, not of the physics. m = 0 has no Oseen term and is dissipative, as it should be.
- **Lyapunov norm.** A per-m Lyapunov norm exists, but against E its equivalence constant is √(3.4e3/2.3e-5) ≈ 1.2e4 at m = 1. The slow
  boundary modes decay at ≈ 4e-4. So a block-diagonal Lyapunov energy is useless as an NK norm: it would multiply Y and b by up to 1e4.
- **The continuum.** For Stokes–Oseen in the disc with the exact exterior, disc plus exterior energy is non-increasing. The negative
  symmetric part therefore means the discrete closure (CVEC elimination plus rank-one Oseen rows) is not the Galerkin projection of an
  energy-stable coupled operator. The principled fix is in the stepper: rewrite the boundary closure as a symmetric DtN-type form whose
  symmetric part is ≥ 0 in disc + exterior energy, then re-validate the orbit. That is a change of discretisation with consequences for
  everything computed so far. It is a decision for later, not something to do silently.
- **Recommendation stands (737).** Run the NK in the step-augmented G_K (K = 2). It is cheap and keeps the stepper, and it absorbs most of
  the transient: 14.4 → 2.49 at K = 1. The per-m data above predict the residual transient: ‖R‖_E ≤ 4.3, which decays with m.

## Addendum: the missing energy is not the exterior potential energy
Test: add β·m|ψ_p|² to the Gram, the exterior potential-flow energy of a boundary value ψ(R) up to normalisation, and scan β.

| β | 0.01 | 0.1 | 1 | 10 | 100 |
|---|---|---|---|---|---|
| one-step gain | 14.45 | 14.76 | 17.60 | 35.0 | 102 |

The gain only gets worse. The worst input has small ψ(R) (0.04), and the step manufactures a large one (5.9). So weighting ψ(R) penalises
the output, not the input. In the continuum, a sheet just inside R whose ψ(R) is small induces only a small exterior field. A one-step jump
to ψ(R) = O(1) is therefore not physical: the energy is created by the discrete closure (CVEC fill plus Oseen rank-one rows), not moved in
from an uncounted exterior.
This strengthens 738's conclusion. The exact fix is a closure redesign, and in the meantime G_K is the norm to use. The kept-space columns
of the dense run are smooth and do not live on this near-null set, so the artefact enters only through the sup-type constants: m̃, Γ, Γ*, Φ*.
Those are exactly the ones G_K handles.
