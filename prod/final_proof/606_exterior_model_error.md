# 606 — CORRECTED (same day). Retraction: gal's R=48 orbit is **not** coupled to a purely linear exterior. Doc 419 supplies the exterior nonlinear sources as the boundary defect g = (gA, gB) (GAL_BC_G; the R48M176 meta shows GAL_BC_G=/tmp/g48_sec.npz). With g, the r≤R problem is exact, and the certified quantity is |g_computed − g_true|: a few hundred numbers for k ≤ 4 (419), bounded by Theorem A. The far-wake analysis below still matters, but in a different place. It governs (i) how accurately W/σ → g must be computed, and (ii) the **linearization** of g with respect to the interior, i.e. the Z₁/b coupling of 590–604, where Re_w ≈ 16 is scale-invariant and the k=1 convective gain reaches x≈72. It does not mean Y_true ≈ 20%. The original text is kept below for the record; its claim "Y_true ≫ Y_gal" is withdrawn.

---

# 606 — What gal's Y = 1.9e-6 certifies, and the exterior gap. The R=48 closure is linear Oseen about uniform flow (plus an Oseen wake source). The neglected exterior nonlinearity decays only like u_d/U ∝ x^{−1/2}, so it has to be handled analytically, through a far-wake expansion, and cannot be shrunk by moving R.

## gal's r=R closure (gal_bc.py)
- Row A: Laplace DtN for ψ, with the uniform-flow term and the drag-weighted Oseen wake source at k=0.
- Row B: the Oseen ω exterior, om = e^{λx}W with (Δ − μ²)W = 0, per harmonic k. This is either the symbol form or the exact Jacobi–Anger DtN (exact to 1e-12).

So F(x̄) = 1.9e-6 is the residual of NS in r<R **coupled to a linear Oseen exterior**. It is not a residual of NS in the whole plane. The certificate needs the true-NS exterior.

## Size of the neglected exterior term
In r>R the true equations differ from Oseen by N = (w·∇)w (and its vorticity form), where w = u − U. Two regimes:
- **Mean far wake.** The Oseen balance U∂ₓw ≈ ν∂_yy w is leading order, and the relative size of N is u_d/U ∝ x^{−1/2}. At R = 48 the measured value (605) is u_d ≈ 0.20, so **the closure error is ~20% of the wake vorticity flux at the boundary**. That is consistent with Y_true ≫ Y_gal. Getting the relative error to 1e-4 would need R ~ 48·(0.2/1e-4)² ~ 2×10⁸. Moving R out is hopeless.
- **Linearized operator** (603/604). The relevant ratio there is Re_w ≈ 16, constant. It is handled by the finite convective gain at each k, and is a separate issue from the Y error.

## The known way out: an asymptotic far-wake expansion with a rigorous remainder
The 2D steady far wake has a classical expansion (Goldstein; Berger; Hamielec's corrections) in powers of x^{−1/2}:
- order 1: w₁ = Oseen/Gaussian deficit, with amplitude ∝ drag (C) and the virtual origin x₀ (605: x₀ ≈ −20);
- order 2: a self-similar correction ∝ x^{−1} log x, with explicit Hermite-function profiles, forced by w₁·∇w₁;
- plus potential (dipole/source) parts in the outer flow, exact for Laplace.

For the time-periodic orbit, the k≠0 street decays beyond x ≈ 72/k² (604). Its contribution to the mean through the Reynolds stress is an additional explicit source, which explains the drift in the momentum-deficit proxy in 605.

Certificate structure for r>R:
1. Exterior ansatz: w = w₁(C, x₀) + w₂(C, x₀) + v, with v in a weighted (anisotropic wake) space.
2. v solves Oseen + (linearization about w₁ + w₂) + N(v) = −(residual of the expansion), and that residual is O(x^{−3/2}), computable in closed form.
3. In similarity variables the linear part is the L_ss of 604: a 1D Hermite/Orr–Sommerfeld family in η, uniform in log x. Invertibility at kω holds with the finite gain of 604. At k=0 the neutral family (C, x₀) is absorbed into the ansatz parameters.
4. Match to the interior at r = R through rows A/B, now with the ansatz trace instead of the uniform-flow trace.

This replaces "linear Oseen exterior" with "Oseen + explicit second-order wake + certified remainder". It is the only formulation I can see in which the true-NS residual Y can reach the ~1e-5 level at a computable R.

## Ranking of what's left (the hard parts, honestly)
1. **The weighted-space exterior estimate** (steps 2–3) is real analysis. For steady flow, the Galdi/Farwig-type anisotropic Oseen estimates are known qualitatively, with no explicit constants in the literature that I can point to. Making the constants explicit is the main mathematical work.
2. Time-periodic k≠0 wake modes in the exterior: the street and its WKB gain (604). This is semi-explicit.
3. The interior space-time certificate on gal's F: finite block plus tail, with Y ≈ 2e-6 already. This is the vdB–B–L–vV machinery and is laborious but standard.

## Next
Write down the order-2 far-wake correction for the measured C and x₀ explicitly. Then check it against the orbit's mean wake at r = 30–46: does including w₂ reduce the 10–15% mismatch of 605 to O(x^{−3/2})? This is a 1D check with no new runs, and it tests whether the expansion route is quantitatively viable.
