# 603 — Sizing the space-time problem. Time is cheap (K≈10). The real obstruction is the exterior: the far wake is not a small perturbation of Oseen at any R, because the wake Reynolds number is scale-invariant. Fix: use the linearization about the self-similar wake as the reference operator.

## Spectra of the orbit (from the 165 snapshots of ∂ₜx̄, /tmp/phallSF.npy)
Time harmonics of x̄ (relative to k=1):

| k | 2 | 3 | 4 | 6 | 8 | 12 | 16 | 32 | 64 |
|---|---|---|---|---|---|---|---|---|---|
| amplitude | 1.1e-1 | 3.5e-2 | 7.2e-3 | 7.8e-4 | 1.8e-4 | 7.2e-5 | 4.0e-5 | 1.0e-5 | 3.2e-6 |

- Decay is geometric (about e^{−0.9k}) out to k≈8. Beyond that there is a 1/k plateau at ~2e-4 in ∂ₜx̄. That plateau is not physics: it is the orbit's own closure and time-stepping error (snapshot periodicity error is 5.0e-4).
- So **K ≈ 10–12 time harmonics** suffice at the 1e-4 level. The orbit has to be re-converged as a space-time solution anyway.

Azimuthal spectrum (∂ₜx̄, coefficient l2):

| m | 1 | 4 | 8 | 16 | 32 | 64 | 96 | 128 | 160 |
|---|---|---|---|---|---|---|---|---|---|
| relative | .89 | .67 | .43 | .19 | 4.3e-2 | 5.0e-3 | 6.1e-4 | 8.1e-5 | 1.2e-5 |

The rate is about e^{−0.07m}, so **M ≈ 110–130** is needed for 1e-4. This is driven by the thin wake at large r on the R=48 disc.

The full truncation is 345 (radial) × 120 (m) × 25 (time) × 2 ≈ **2×10⁶ unknowns**. A dense approximate inverse is out of the question, so the vdB–B–L–vV split (finite block plus diagonal tail) only works if the operator is diagonally dominated outside a small block.

## Where diagonal dominance fails: the wake
In radius units ν = 2/Re = 0.04. The Stokes part νΔ dominates advection only at wavenumbers |ξ| ≫ U/ν = 25 per radius. At r = 48 that means m ≳ 1200. So **use Oseen (U∂ₓ − νΔ), not Stokes, as the reference operator** in the outer region. Its resolvent at iωk is explicit, and that is what the per-frequency Oseen DtN already encodes.

Relative to Oseen, the linearization still carries the wake-deficit terms w·∇v + v·∇w, with w = ū − U. The quantity that decides whether these are small is the **wake Reynolds number**

  Re_w = (deficit u_d) × (half-width b) / ν.

In the far wake u_d ∝ x^{−1/2} and b ∝ x^{1/2}, so Re_w is **constant**, fixed by the drag. Momentum balance gives

  u_d·b·√π ≈ C_D·a·U  (a = 1, C_D ≈ 1.4 at Re_D = 50, mean drag),

so Re_w ≈ 1.4/(√π·0.04) ≈ **20**, at every downstream station.

Lemma (scaling obstruction). In any norm invariant under the far-wake similarity scaling, the relative size ‖O⁻¹(w·∇ + ·∇w)‖ restricted to r > R does not go to 0 as R → ∞. It stays of order Re_w ≈ 20. Moving the disc boundary out therefore never makes Z₁ < 1 against an Oseen reference. ∎ (This is a scaling argument; it does not depend on the details of the norm.)

This is the same mechanism as the essential spectrum at μ=1 in 590/592. The exterior is a self-similar shear flow with O(20) wake Reynolds number, not a perturbation of uniform flow.

## Fix: the self-similar wake as reference
Use as reference the linearization L_ss about the **self-similar Oseen far wake** w_ss(x, y) = −(C/√x)·exp(−U y²/(4νx)) (plus its time-periodic shed part, which decays like an Oseen dipole). Then:
- the residual w − w_ss decays like x^{−1} (the next term in the far-wake expansion), so the perturbation relative to L_ss does go to 0 as R → ∞, and Z₁ < 1 becomes achievable at a finite R;
- in similarity variables η = y/√(νx/U), τ = log x, L_ss is a parabolic operator with Hermite-function structure in η and explicit spectrum. A rigorous resolvent bound for it is a 1D problem. This is the analogue of the Galdi/Farwig anisotropic wake estimates, but constructive.

Two checks come before any build:
1. Is the parallel self-similar wake at Re_w ≈ 20 stable, i.e. L_ss invertible on the imaginary axis at the frequencies kω? Gaussian-wake local stability puts Re_w ≈ 20 in a regime where convective instability is possible. If L_ss has unstable directions at ω, they are physical (the downstream wake amplifies), and the exterior certificate has to handle them as a finite block in similarity variables.
2. Estimate the x^{−1} correction amplitude from the orbit's mean wake at r ≈ 30–48, to find the R at which ‖w − w_ss‖ is small enough.

Both checks are 1D and analytic or semi-analytic. No Ψ runs are needed.
