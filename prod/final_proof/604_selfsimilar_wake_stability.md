# 604 — Self-similar wake reference: locally unstable at Re_w≈20, but only out to x ≈ 72/k² radii for harmonic k, with finite convective gain (~2–3). The k=0 block carries the neutral drag/virtual-origin family.

## Orr–Sommerfeld for the Gaussian deficit (os_gauss_wake.py)
Setup: parallel profile U = −e^{−y²}, with lengths in units of b and velocities in units of u_d. Chebyshev N=120, stretched to |y| ≤ 8, clamped boundaries. Temporal problem.

| Re_w | max ω_i | at α | c_r | unstable α band |
|---|---|---|---|---|
| 5 | −0.006 | 0.40 | — | none |
| 10 | 0.046 | 0.55 | −0.20 | 0.20–0.90 |
| **20** | **0.097** | 0.70 | −0.29 | **0.10–1.30** |
| 40 | 0.136 | 0.80 | −0.34 | 0.05–1.55 |

Critical Re_w is about 5–10, so the far wake at Re_w ≈ 20 (603) is **locally unstable**. Because u_d/U → 0 downstream, the instability is convective, not absolute (no backflow; Doppler shift by U ≫ u_d).

## Which frequencies, and where
For time harmonic kω (ω = 2π/16.4 = 0.383), the local scaled wavenumber is α(x) = kω·b(x)/U, with b = 2√(νx/U) and ν = 0.04. The disturbance is unstable while α ≤ 1.3, i.e.

  b ≤ 1.3U/(kω)  ⟺  x ≤ x_k ≈ **72/k² radii**  (k=1: 72; k=2: 18; k=3: 8).

Beyond x_k every fixed frequency is stable, and it is damped faster and faster downstream. Spatial growth is ω_i·(u_d/b)/U = ω_i·0.79/b² = ω_i·4.9/x. Integrating from x ≈ 10 to x_1 = 72 gives at most e^{0.97·ln 7.2·(1/0.97)·0.48} ≈ 2.6 at peak ω_i; with ω_i varying along the band it is about 2. So **at each k the exterior reference L_ss(kω) is invertible, with a finite convective-gain constant of about 2–3**. Only k=1 and k=2 see any gain at all.

## k=0 (mean flow)
As α → 0, ω_i → 0. The steady similarity family has neutral directions: the amplitude C (drag, i.e. momentum deficit) and the virtual origin x₀ (translation). These are the exterior counterparts of the two neutral directions of 592 (phase, net circulation/momentum). In the coupled problem the body fixes them, so they must be carried as **explicit parameters** of the exterior ansatz w = w_ss(C, x₀) + correction, in a weighted space where the correction decays like x^{−1}. This is the standard Galdi/Farwig structure, here made constructive.

## Consequence for the certificate geometry
1. Inside x ≲ 72 radii the wake amplifies k=1. The vortex street is also not yet a small perturbation of the steady similarity wake there. That region has to be in the **finite block**, not the reference. With today's R = 48 disc it is not.
2. Options:
   - (a) extend the computational wake (strip/conveyor) to x ≈ 80 and use L_ss only beyond it;
   - (b) keep R = 48 and add the WKB convective-gain factor for x ∈ [48, 72] analytically. That factor is a 1D integral, ≤ e^{0.48·ln(72/48)} ≈ 1.2, which is tiny.
   - (b) is cheap and rigorous-able: the gain between 48 and 72 is only about 20%. The remaining problem is non-parallel corrections to the WKB estimate.
3. So the exterior bound is a product of three factors: an explicit similarity resolvent (Hermite/OS problem, 1D, uniform in x > 72), a WKB gain ≤ 1.2 on 48 < x < 72, and the two neutral parameters (C, x₀) fixed by matching.

## Next
- Check that the residual of the orbit's mean wake against w_ss(C, x₀) at x = 30–48 actually decays like 1/x. This needs the mean field of x̄. The exported base trajectory has it; the phase-mode file does not, because ∂ₜ kills the mean.
- Turn the OS result into a rigorous 1D statement: no eigenvalue crossings for Re_w ∈ [18, 22] and α ∈ [1.3, ∞) at all k ≥ 1, with interval arithmetic on a Chebyshev discretisation plus a tail bound. This is standard for Orr–Sommerfeld.
