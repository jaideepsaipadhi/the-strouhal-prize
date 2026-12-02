# 694 — Cutting the cost of the dense consistent period map, mathematically: ~15–30× before any coding speedup

Baseline (693): dense Ψ of couple_abc on 2.2e4 complex disc unknowns; 2.2e4 applications × 450 s.

## R1. Spatio-temporal symmetry: Ψ = Φ², with Φ a half-period map (exact)
The Kármán orbit satisfies R u(t) = u(t + T/2), with R the reflection y ↦ −y (acting on vorticity with a sign). Its
linearization therefore satisfies U(t + T/2, s + T/2) = R U(t, s) R. Define the half-period map Φ := R·U(T/2, 0). Then
Φ² = R U(T/2,0) R U(T/2,0) = U(T, T/2) U(T/2, 0) = Ψ.
Hence I − Ψ = (I − Φ)(I + Φ) and
  ‖(I − Ψ)⁻¹‖ ≤ ‖(I − Φ)⁻¹‖·‖(I + Φ)⁻¹‖.
The factor ‖(I + Φ)⁻¹‖ is harmless unless Φ has an eigenvalue near −1, which would mean Ψ has one near +1 from a
symmetry-breaking direction. That is checkable on the same dense Φ: σ_min(I + Φ). Its eigenvalues are the square
roots of Ψ's.
**Cost: one half-period integration per column instead of a full period. ×2.** Also sharper: the phase mode is an
eigenvector of Φ with eigenvalue +1 (∂ₜu is R-equivariant), which bordering removes exactly as before.

## R2. Real structure: ×2
Physical perturbations are real. In the complex (m, −m) representation, columns for −m are conjugates of columns for
+m. Compute Φ only on real-coded columns (m ≥ 0, real and imaginary parts): half the complex columns, with real
arithmetic in the propagation. **×2** (×4 in arithmetic).

## R3. Adaptive spatial truncation with a rigorous energy tail (530): ×3–4
530: locally, modes above κ_c(x) = √(S_eff(x)/(ν′ε)) decay over a period at rate ≥ 2(ν′κ² − S_eff), with advection
skew and S_eff the useful strain (the compressive eigenvalue minus the Hardy allowance). So the tail of Ψ above the
local cutoff is bounded by an elementary energy estimate: no computation, deterministic.
With m_N(r) ≈ 4r and radial resolution matched to κ_c(r), the computed space is ≈ 1.2e4 REAL dofs at ε = 0.05
(530's count), against the current 2.2e4 complex = 4.4e4 real. **×3.7.**
The dense part is then Φ restricted to that adaptive space, plus a rigorous tail perturbation of size ~ε.

## R4. One linear solve per step, no Picard (implementation, but mathematically justified)
couple_abc iterates 7 Picard sweeps over the period because the disc–strip coupling is treated explicitly per sweep.
For the LINEAR map the coupled step is a single linear system per time step: the IMEX of 690, factored once.
Expected ≥ 7× from removing the sweeps, before any C-level speedup.

## Total
R1·R2·R3 ≈ 15× fewer column-periods. With R4 (≥7×) and batching the columns as multiple right-hand sides
(≥5–10×), the 60–270 CPU-hour estimate becomes **~1–4 hours on this machine.**
The rigorous pieces added are all cheap and mathematical: the symmetry identity (exact), the energy tail bound
(530's estimate made explicit), and the eigenvalue check of I + Φ.
Next: write R4 into the existing couple_abc coupling (linear, one solve per step), restricted to the half-period with
the reflection R applied at the end. Validate on the known Floquet data: Φ must have eigenvalue +1 (phase), and the
slow pair of Ψ must appear as the squares of Φ's eigenvalues.
