# Group A (exterior / k=0), reduced by hand (Sept 26)

## A1: bordering is a single scalar
Unknowns: (v_int, Q), where Q is the exterior momentum flux. The equation is Q − D − Φ_nl(R) = 0.

The bordered operator is [[L_int, b],[ℓ, 1]]. Given an L_int inverse, it is invertible iff the Schur scalar
  s = 1 − ℓ(L_int⁻¹ b) ≠ 0,
with
  ‖bordered⁻¹‖ ≤ (1 + ‖ℓ‖‖L_int⁻¹‖)(1 + ‖L_int⁻¹‖‖b‖)/|s|.

So A1 costs one extra solve, L_int⁻¹ b, inside the existing certificate, plus an interval enclosure of s. No new analysis.

## A3: δ_P reduces to an exact identity plus a Gaussian integral
Momentum conservation for the time-averaged flow gives, EXACTLY and for every R:
  Q(R) = D + Φ_nl(R),  Φ_nl(R) = ∮_{r=R} ⟨ṽ⊗ṽ⟩·n ds  (Reynolds-stress flux).

Writing ū₀ = e₁ + w, the quadratic part of the flux is ∮ w⊗w. With the Oseenlet deficit w₁ = (D/√(4πνx)) e^{−y²/(4νx)}:
  ∫ w₁² dy = D² / (2√(2πνR)).
Hence
  δ_P(R) ≤ D²/(2√(2πνR)) + Φ_nl(R) + (w_rem cross terms).

Values (D = 1.52, ν = 0.0431): 0.44 (R = 25), 0.31 (50), 0.22 (100), 0.16 (200). The R^{−1/2} rate is now a formula with an explicit constant.
- Φ_nl(R) ≤ A₁(R)²·√(νR)·const decays exponentially, with length 1/(2νΩ²) ≈ 91.
- **Remaining:** interval-evaluate the formula, plus a bound on w_rem = ū₀ − e₁ − D·E_drag (Lemma B's C_rem).

## A2: WHY every norm redesign fails — the problem is critical, not badly normed
In the wake, W² ≍ r. The quadratic flux data u⊗u with |u| ≲ W⁻¹ is ≍ W⁻² ≍ r⁻¹. Convolving with the Oseen kernel's gradient (|∇E| ≍ W⁻¹ r^{−1/2} in the wake) sums like ∫ ds/s over the wake length. That is a **logarithmic divergence at exactly the natural decay rate**. It is the 2-D steady-Oseen criticality (the same log that makes 2-D exterior problems hard: Guillod–Wittwer, Babenko). Consequences:
- No choice of Farwig weights W^α on the pair (Y, X) makes the full k=0 exterior operator bounded with a contraction constant < 1 at the natural rate. The obstruction is structural, and this explains why η_coup ≥ 1 kept reappearing.
- Energy methods fail for the same reason (confirmed by the middle team).

**The escape (the standard one, as in Guillod–Wittwer): subtract the critical profile exactly.**
Write ū₀ = e₁ + D·E_drag + D²·E₂ + w♭, where:
- E_drag is the Oseenlet;
- E₂ is the explicit second-order wake correction: the Oseen solution forced by ∇·(E_drag⊗E_drag), which is itself computable in closed form along the parabolic wake coordinates.

Then:
- the remainder's data decays like W⁻² r^{−1/2}, i.e. **subcritical by a half power**;
- the Oseen convolution now converges;
- the perturbation constant beyond R₀ is ≲ C·(D/√(νR₀))·log R₀.

The factor D/√(νR₀) is 1.46 (R₀ = 25), 1.04 (50), 0.73 (100), 0.52 (200). Contraction < 1 therefore needs R₀ ≳ 100–200, depending on C. **This is exactly why R₀ = 25 failed.** It also says the interior certificate must extend to R₀ ≈ 200 (which we already have at R = 200 on the FD side).

## Net
- A1: closed modulo one extra solve (the scalar s).
- A3: closed to an explicit formula plus the C_rem bound.
- A2: reduced to ONE lemma: the subcritical Oseen convolution bound for the profile-subtracted remainder, with the explicit constant C. It must be proved and evaluated in the flux-form (Y, X) pair already adopted by the assembly team. This is a known-type estimate (weighted kernel integrals in parabolic coordinates), not open-ended norm design. Risk: C may be large, forcing R₀ > 200.

## A2 lemma attack (Sept 26): what the model integrals say — one success, one correction

Model: |∇E| ≲ C_E W⁻² for |z| ≥ 1 and ≲ 1/|z| for |z| < 1. In the wake, W⁻² ≈ 1/x and C_E ≈ 0.12/ν ≈ 2.8 from the Gaussian-wake kernel. Quantity: W(x)·∫|∇E(x−y)||F(y)|dy along the wake axis. Seconds of quadrature; indicative only.

1. **Remainder data |F| ≲ W⁻²(1+r)^{−1/2} (after profile subtraction): SUBCRITICAL, confirmed.**
   W·I·√x/log x = 4.10, 4.04, 4.09, 4.02, 4.05 at x = 10…1000. So W·I ≤ 4.1·C_E·log x/√x: the claimed R^{−1/2}·log R gain holds, with model constant ≈ 4.1.
2. **Critical data |F| ≲ W⁻²: log growth confirmed** (W·I = 7.5 → 10.3 over x = 10 → 1000).
3. **CORRECTION to the section above.** The *linear* exterior operator contains the Oseenlet-advection terms D(E_drag·∇v + v·∇E_drag). These are critical (W⁻¹ × W⁻¹), and their norm does **NOT** shrink with R₀. With data restricted to r > R₀, W·I ≈ 8.3, 8.1, 8.4 at R₀ = 25, 100, 200 (scale-invariant).
   - Coefficient: D·(deficit amplitude 1/√(4πν) ≈ 2.07 in W⁻¹ units)·C_E ≈ 2.07·2.8, times ~8, gives **~45 ≫ 1**.
   - So the claim "contraction ~ C·D/√(νR₀) for R₀ ≳ 100–200" is WRONG for the linear part. The R₀^{−1/2} gain applies only to the nonlinear remainder. This is the true reason η_coup ≥ 1: no cut radius fixes it.

**The fix: put the far wake into the principal operator.** In similarity variables v = x^{−1/2} f(η), η = y/√(νx), the linearization of the steady equations about the Gaussian deficit is the classical linearized far-wake (Goldstein–Berger) operator. It is a 1-D operator in η for each scale, of Hermite type (Ornstein–Uhlenbeck plus a rank-few perturbation from the deficit), and its spectrum and resolvent are explicit (Hermite functions).

**Remaining lemma (restated, now correctly):**
- (i) An explicit bound on the inverse of the far-wake operator in the similarity-variable weighted norm: Hermite spectral gap minus the deficit-coupling perturbation, where D/√(4πν) enters as an explicit coefficient.
- (ii) Off-wake potential region: subcritical and perturbative (standard).
- (iii) Glue at r = R₀ to the interior certificate, whose bordering is A1's scalar.

Honest risk: the deficit coefficient (~2.07 in these units) is not small. Item (i) must be done exactly in the Hermite basis, not perturbatively about Oseen. It is a finite spectral problem per mode, classical in form, but it is new work.

## Correction to the correction (same session): item 3 was an artifact of the ISOTROPIC kernel bound
Item 3 used |∇E| ≲ W⁻² for all derivatives and all flux components. The structure is anisotropic:
- ∂_x E ≲ W⁻²(1+r)^{−1/2}, i.e. streamwise derivatives gain half a power in the wake;
- the dominant linear flux component u₀u′ (xx) pairs with ∂_x E;
- the transverse velocity in the wake is ~ r⁻¹ (by continuity), not W⁻¹, so the xy components u₀v′ ~ W⁻¹r⁻¹ are subcritical.

With component-anisotropic norms (transverse velocity weighted by r, exactly Galdi's X^{2,q} structure, where u₂ sits in a better space), EVERY linear Oseenlet-advection term is subcritical.

Model quadrature (xx component, kernel W⁻²(1+|z|)^{−1/2}, data W⁻² supported on r > R₀; max over x of W·I):
- 2.23 at R₀ = 25;
- 1.50 at R₀ = 100;
- 0.85 at R₀ = 200.

This decays like R₀^{−1/2}, confirming the gain.

The explicit coefficient is deficit amplitude 2.07 × ∂_x-kernel constant 1/(4√(πν)) ≈ 0.68, so ≈ 1.4. That gives a crude perturbation factor of ≈ 3.1 / 2.1 / 1.2 at R₀ = 25 / 100 / 200. **Still > 1 at R₀ = 200 with crude sup-kernel bounds**; the R₀^{−1/2} scaling puts factor < 0.6 at R₀ ≈ 800–1000.

**Two ways to finish A2:**
- (a) Sharpen: exact Hermite inversion of the linearized far-wake operator removes the deficit coupling from the perturbation entirely. Any residual factor is then only the off-wake and higher-order terms.
- (b) Brute: an interior certificate out to R₀ ~ 10³ with parabolic-wake grid scaling. This is costly and needs a fresh approved run.

**Recommendation: (a).** It is classical ODE/spectral mathematics in the similarity variable η = y/√(νx), and the coefficient 2.07 enters exactly rather than as a bound.
