# 412 — Design: polar near field + wake-coordinate exterior for the Re = 50 orbit x̄

Status: 2026-11-18. Design only (no code). Motivated by 408 (the residual is far-wake angular under-resolution), 409/410 (truncation is global and not a DtN issue), and 411 (the
exterior must be a full numerical solve, street included).

## 1. Decomposition
- **P (polar near field):** r ≤ r_P with **r_P ≈ 25–30**, using the existing gal discretisation (spectral elements in r, Fourier in θ and t). At r ≤ 30 the wake is still wide
  (angular sd ≥ 0.05), so M ≈ 96–128 suffices (408: r ≤ 5 is already at 1e-5 with M = 48).
- **W (wake region):** x ≥ x₀ ≈ 20, |η| ≤ η_max (η = y/√(νx), η_max ≈ 12–14), out to x = X_m ≈ 3–4·10³, where the slowest street harmonic (k = 1, Oseen decay rate
  ν(Ω)²κ-type ≈ 0.006 per unit) has decayed to ≈ 1e-8 relative. Beyond X_m only the k = 0 deficit survives, and that is exactly the group-A Hermite/OU asymptotics the proof uses.
- **O (outer, irrotational):** the rest of the exterior. Base vorticity there is exponentially small (Lemma V/393.3), so the velocity is harmonic: per time harmonic, ∇φ + the Oseen
  correction, i.e. exterior multipoles (r^{−|m|}e^{imθ}) plus the Oseenlet at k = 0. No grid.
- **R₀ (the proof's far-wake cut) is independent of r_P.** It can stay at 100 or the 85–90 floor, and it now lies inside W, where x̄ is accurate. So "orbit domain ≤ R₀" is met
  with margin: the polar domain is ≈ 30.

## 2. Discretisation in W
- Unknowns: vorticity ω(s, η, t) and stream function ψ, with s = ln(x/x₀) ∈ [0, S] (S = ln(X_m/x₀) ≈ 5).
- t: Fourier, K ≈ 10 (408: the time tail is 1.5e-7 at K = 10).
- η: Hermite functions (or mapped Chebyshev on [−η_max, η_max]), N_η ≈ 40–60. The street vortices are η-width ≈ 1/√(νx) ≥ 0.5 at x ≥ 20, resolvable.
- s: Chebyshev, N_s ≈ 40–60. **Requires the street phase factored per harmonic** (v100): ω_k = a_k(s, η)·e^{−ikΦ(x)}, with Φ′(x) = κ(x) the local street wavenumber
  (≈ Ω/U_c, U_c ≈ 0.9). Without it, k·κ·x ≈ 400 rad of oscillation at x = 10³ kills Chebyshev. Φ is fixed in advance from x̄'s convection speed (a design parameter; any
  smooth Φ is exact, a good one keeps a_k smooth).
- Equations (k-harmonic, Fix(S)-reduced): ikΩω + U·∇ω + u·∇Ω − νΔω = −(nonlinear convolution), written in (s, η) with the exact metric (no boundary-layer approximation:
  ν∂_xx and pressure effects are kept via the vorticity–stream form). Size per Newton: K·N_η·N_s ≈ 10·50·50 = 2.5e4 complex unknowns, small against P.
- ψ in W: Δψ = −ω with ψ = BS(ω_P ∪ ω_W) + harmonic (from O). Implement as an inner Poisson solve in (s, η) with lateral data from the harmonic exterior. The Biot–Savart from the
  far field is smooth, so a modest quadrature or multipole expansion in r suffices.

## 3. Coupling
- **Overlap Schwarz between P and W** on x₀ ≤ x ≤ r_P (wake sector of the disk edge): P receives (ψ, ω) at r = r_P (wake sector from W, elsewhere from O's multipoles); W receives
  its inflow profile at x = x₀ and lateral data from P/O. Upstream influence is weak (advection dominated), so alternating Schwarz should contract fast. A monolithic Newton
  with the block Jacobian follows once it is validated.
- **Downstream at X_m:** match to the group-A asymptotic profile (Hermite/OU, amplitude from the drag D), so the k = 0 deficit is continued exactly as the proof's lemma describes.
- **x̄ for the proof:** x̄ := χ_P·x̄_P + χ_W·x̄_W + χ_O·x̄_O (partition of unity). The residual includes the blend commutators (105's Y₀^blend). These are small iff the representations
  agree in the overlaps, which a converged Schwarz guarantees to solver tolerance.

## 4. Why this fixes the three problems
1. **Truncation (409/410):** there is no artificial outer boundary near the wake. The exterior is solved, not modelled.
2. **Angular resolution (408):** the polar grid stops at r ≈ 30. Downstream resolution is η-uniform: N_η does not grow with x.
3. **EXT-XBAR:** x̄ is defined on the whole exterior with a computable residual: W and P strong residuals, O exact (harmonic), blend commutators, plus the group-A tail beyond X_m (the
   proof's lemma).

## 5. Stages and validation
- **S1:** steady k = 0 in W standalone (inflow from the R180 orbit at x₀ = 100; then x₀ = 20 from the R140 orbit). Validate against the orbit for x ≤ R − 40 and against the Oseen/group-A
  asymptotics at large x. ~1 session.
- **S2:** k ≠ 0 with phase factoring and the Reynolds-stress coupling (411 §3). Validate the street decay rates against Oseen theory and the orbit. ~1–2 sessions.
- **S3:** Schwarz coupling P (gal, r_P ≈ 30) ↔ W ↔ O. Validate Ω, St, C_D against the domain sequence 140/180 (409), which should be bracketed or exceeded in accuracy. ~2 sessions.
- **S4:** residual estimator (strongres3 for P, a weak residual for W, blend terms) and the hooks for certification (Ozaki/arb defect). ~1 session.
- **Target:** ‖PF(x̄)‖ ≈ 1e-8–1e-7 at P: M ≈ 128, p ≈ 12–14; W: N_η, N_s ≈ 60. To be confirmed by S3/S4 convergence studies.

## 6. Risks
- The **choice of Φ (phase)**: a poor Φ leaves a_k oscillatory. Mitigation: iterate Φ from the computed phase.
- **η-truncation:** the street's lateral potential field leaks outside |η| ≤ η_max (algebraic in y). That is handled by O's harmonic part and the BS splitting; make sure W's lateral condition
  is exactly the harmonic matching.
- **Proof-side bookkeeping:** the proof's norms are posed in (r, θ) weights (W-weights) and η-weights (group A). The W representation must deliver residuals in those norms
  (weight conversions are explicit).
