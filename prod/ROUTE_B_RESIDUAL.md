# The continuum residual: measured, and what dissolves it (Sept 25)

## Measurement (20 s, old Re=50 orbit, 64×32, R=100, K=3)
Local truncation error of the 2nd-order stencils, from 4th/3rd differences of x̄:

| harmonic | τ_r (ω row) | τ_θ (ω row) |
|---|---|---|
| 0 | 0.28 | 1.3 |
| 1 | 2.4e-2 | 5.2e-3 |
| 2 | 5.1e-3 | 1.8e-3 |
| 3 | 1.1e-3 | 2.5e-4 |

Harmonic truncation: |ω₃|/|ω₂| ≈ 0.15, so the omitted k=4 forcing is ~5e-4.

**Verdict:** the target is ‖F(x̄)‖ ≲ 1e-4/Lip. The FD orbit misses it by about 10⁴, and the miss sits at the wall in the mean flow. An O(h²) scheme would need ~100× refinement per direction. **FD x̄ cannot be the proof object.** Grid refinement is dead, and one deferred correction (h⁴) still misses.

## Dissolution: FD becomes the preconditioner, not the proof object
1. **x̄ is spectral.** Use Chebyshev in ξ = ln r (mapped to [−1, 1]) × Fourier in φ × Fourier in t. The flow is analytic, so the coefficients decay geometrically. The continuum residual of a finite spectral x̄ is then a *finite* computation (products of polynomials are exact) plus explicit coefficient tails. There is no h^p error term at all.
2. **Newton in the spectral basis, preconditioned by the existing FD Jacobian.** The Orszag result says an FD Laplacian on Chebyshev–Gauss–Lobatto nodes preconditions spectral collocation with a condition number bounded independently of N (≤ π²/4). So `realstep` GMRES converges in O(1) iterations. The new code is only F_spec(x). J, the preconditioner, the continuation and the certificates are reused.
3. **Harmonics.** Geometric ratio ρ ≈ 0.15. Need ρ^{K+1}·‖ω₁‖ ≲ 1e-5, so **K = 7**. Cost is linear in K.
4. **Same move repairs the certificates.** The middle-band and core resolvent bounds become bounds for the spectral operator. The FD/spectral difference is again a computable perturbation. Honest: the existing FD resolvent numbers are therefore *indicative*, not final.

## Expected residual
With N_ξ ≈ 64 Chebyshev modes and a coefficient decay rate taken from the wall layer (width ~ √ν ≈ 0.2 in ξ), the tails reach ≲ 1e-10. That leaves six decades of margin under the NK threshold.

## Net change to the critical path
- New: the spectral residual F_spec, and a Newton polish of x̄ from the FD orbit (a few iterations).
- Unchanged: the symmetry reduction, Lemma A/C, A₁ by evaluation, and the tail k ≥ 36.

## Round 2: the spectral plan, checked against the orbit
**Measured.** Angular Fourier spectrum of x̄ in φ (64×32): max over rings of |ω̂_m|.
- k=1: 1.7e-2 (m=0), 1.4e-2 (m=4), 1.1e-2 (m=8), 8e-3 (m=12), 3.3e-3 (m=16, Nyquist).
- k=3: 1.2e-4 to 3e-4, also flat.

The spectrum is FLAT to Nyquist. The FD orbit is under-resolved in angle, which is where τ_θ = 1.3 comes from. (A Chebyshev LS fit from 64 uniform radial nodes is Runge-ill-conditioned, so it gives no decay information. The radial rate stays an estimate.)

**Why a plain Fourier-in-φ basis fails.** The wake half-angle is √(ν/r) ≈ 0.02 at r = 100. The fixed map θ = φ − a sin φ only compresses it by 1/(1−a) = 4, to about 0.08 in φ. The analyticity strip is about that width, so |ĉ_m| ~ e^{−0.08m}, and 1e-10 needs m ≈ 290. That is ~600 angular modes: too costly.

**Fix: an r-dependent tan-map.** Use θ = 2 arctan(ε(r) tan(φ/2)) with ε(r) = c√(ν/r), with θ = 0 as the wake axis. This is Boyd's result (Chebyshev & Fourier Spectral Methods, Ch. 16–17): a feature of width δ becomes width O(1) when ε ~ δ, and the Fourier decay rate becomes independent of δ. The consequence is Nφ = O(log 1/tol) ≈ 48–64 at every radius. It exactly compensates the parabolic (W-weight) wake geometry.
- Cost: the metric terms θ_φ(r, φ) and θ_r(r, φ) enter the Laplacian and advection. These are explicit smooth functions, so the residual is still an exact product computation.
- The Λ DtN at r = R is unchanged, because _lam_exact already resamples any map.

**Harmonics.** Measured |ω_k| = 28.5, 1.25, 0.152, 0.0188 (ratio 0.12). The omitted forcing at K+1 is ~ ω₁ω_K: K = 7 gives ~5e-6, K = 8 gives ~6e-7. **Take K = 8.** With Fix(S), only half of the (k, m) parity pairs are unknowns.

**Size.** Nr ≈ 64 Chebyshev (ξ), Nφ ≈ 64 in Fix(S), K = 8 gives about 64·32·2·17 ≈ 7e4 real unknowns. The FD preconditioner is the same sparse ladjac J on the tan-mapped grid (Chebyshev–Gauss–Lobatto in ξ). The Orszag bound on the FD-preconditioned spectral Laplacian (condition number ≤ π²/4) covers the viscous part. The advective part is a compact perturbation, so GMRES counts should stay O(10).

**The build, stated plainly.**
- F_spec (DCT in ξ, FFT in φ and t, dealiased products).
- The tan-map metric in omann.assemble for the preconditioner.
- A Newton polish from the FD orbit, interpolated.
- Tail bounds: ‖tail‖ ≤ |ĉ_N| ρ^{−1}/(1−ρ^{−1}), with ρ fitted from the last decade and made rigorous by a Bernstein-ellipse sup bound on the interpolant.

## Round 3: the four build items, reduced by mathematics (no runs)

### The tan-map is WRONG. Keep the sine map and let a depend on r.
With z = e^{iφ}, the tan-map is a Möbius disc automorphism: e^{iθ} = (z+q)/(1+qz), with q = (1−ε)/(1+ε). It squeezes the whole upstream half into a φ-arc of width ~ε. Fields that are O(1)-smooth upstream then need ~1/ε ≈ 30× more modes, so the saving is lost.

The fix is the existing map θ = φ − a sin φ with a(ξ) = 1 − δ(ξ), δ(ξ) ≈ 0.25 e^{−ξ/2} (0.25 at the wall, 0.025 at r = 100).
- Near the wake axis, θ ≈ δφ + φ³/6. A wake of angular width δ_w therefore has width ≈ (6δ_w)^{1/3} ≈ 0.5 in φ (δ_w = 0.02).
- Upstream, θ_φ ≤ 2: nothing is squeezed.
- The Gaussian-type wake profile is entire in θ, and φ ↦ θ is entire, so the coefficients decay super-geometrically once m exceeds a few times 1/0.5.
- **Nφ ≈ 64–96 on the full circle, i.e. 32–48 unknowns per parity in Fix(S).**
- δ(ξ) is a *definition*, so take it as a low-degree polynomial in ξ. The map is then exactly polynomial, with no approximation error.

### Item 1 (spectral residual) → exact finite convolution; no transforms, no aliasing
Write Θ_φ = 1 − a cos φ and Θ_ξ = −a′ sin φ. Then
- ∂_θ = Θ_φ⁻¹ ∂_φ,
- ∂_ξ|_θ = ∂_ξ + (a′ sin φ / Θ_φ) ∂_φ,
- r²Δ = ∂_ξ|_θ² + ∂_θ².

Multiply the ψ and ω equations by Θ_φ³. This is a positive trig polynomial, min δ³ > 0, so it has the same zero set. Every coefficient becomes a polynomial in (ξ, cos φ, sin φ) of φ-degree ≤ 3, and e^{±2ξ} is handled by working with r²× the equations. The free stream U∞ sin θ, r cos θ also becomes polynomial after the Θ_φ multiplication (sin θ = sin(φ − a sin φ) is entire; use its Chebyshev–Bessel (Jacobi–Anger) expansion, truncated with an explicit remainder ≤ a^{n}/n!).

**Consequence.** For finite spectral x̄, F̃(x̄) = Θ_φ³ F(x̄) is a *finite* Chebyshev × Fourier × Fourier polynomial. It is computed exactly by coefficient-array convolution (degrees add), and its Y-norm is bounded rigorously by Σ|coeff| × weight sup. **There is no tail term in the residual at all.** The only non-polynomial pieces are:
- the Oseen DtN rows at r = R: finitely many m, Bessel values in interval arithmetic;
- the Jacobi–Anger remainder: explicit.

### Item 4 (tail bounds) → mostly gone, and what survives is a closed-form Z-bound
The residual is finite (above), so no coefficient tails are needed for Y. What NK still needs is invertibility of DF̃ on the infinite-dimensional complement: modes m > Nφ, j > Nr, k > K.
- **k > K (with K = 8) and k ≥ 36:** Lemma 1, as before. For 9 ≤ k ≤ 35, the middle band.
- **m > Nφ or j > Nr:** diffusion dominance. On these modes, ν|symbol|² ≥ ν m² min Θ_φ⁻² ≥ ν m²/4, which exceeds advection ‖U‖ m·max Θ_φ⁻¹ ≤ ‖U‖ m/δ_min as soon as m > 4‖U‖/(ν δ_min). With ‖U‖ = 1.18, ν = 0.043, δ_min = 0.025, that is m > 4400. **Honest: that is not small.** The crude bound is useless in the wake cells.
  - Repair: split U = e₁ + w. Then the e₁-part of the tail operator is the *exact Oseen symbol* in (ξ, θ), invertible with the D17 closed form. Only w (|w| ≲ W⁻¹ ≲ 0.3) is perturbative, which needs m > 4·0.3·|m-scale|/(ν δ) evaluated where w lives (near the body, where δ ≈ 0.25). That gives **m ≳ 110**, or ≈ 55 per parity: just above Nφ.
  - The fix is to take Nφ = 128 in the Z-bound's "finite part" but only ~96 in x̄. The operator block is cheap (sparse); only the certificates grow.

### Item 2 (preconditioner) → one term
omann already has the sine map with constant a. Making a = a(ξ) adds exactly one term, (a′ sin φ/Θ_φ)∂_φ inside ∂_ξ|_θ, plus Chebyshev–Gauss–Lobatto ξ-nodes. Orszag's bound needs nothing new.

### Item 3 (Newton polish) → do NOT polish the FD orbit; continue spectrally from the Hopf point
- The Newton basin radius is ~1/(‖DF⁻¹‖·Lip) ≈ 1/(50·10) = 2e-3.
- The FD orbit's global error is ≳ 1e-2 (angular under-resolution, τ_θ = 1.3), so a direct polish may leave the basin.
- The ε-continuation seed at ε = 0.02 has error O(ε²·τ), which is ~1e-4, well inside the basin. So rerun the *existing* continuation driver with the spectral F̃ from the Hopf eigenvector. **No new polish code:** interpolation is used only for the Hopf mode (linear, exact enough).

## Net
- Items 1 and 4 collapse to exact polynomial arithmetic plus one closed-form Z-bound. Its crude version fails (m > 4400); it is repaired by the Oseen-symbol split to m ≳ 110.
- Item 2 is one term.
- Item 3 is no new code: reuse the continuation.
- Remaining code: the convolution residual, the a(ξ) term, the D17-based tail block.

## Round 4: dissolving A1–A3 (no runs)

### A1: the residual. Keep Θ_φ³ only as an evaluation device; the NK norms stay the original ones.
- Risk removed: never pre-multiply the NK map. F̃ = Θ_φ³F is used only to *compute* F.
- The Y-norm is pointwise (sup W⁴|g|), so ‖F‖_Y = sup W⁴|F̃|/Θ_φ³. That is a sup of an explicit ratio of polynomials (Θ_φ = 1 − a(ξ)cos φ ≥ δ(ξ) > 0), bounded rigorously by interval branch-and-bound on (ξ, φ) cells, using derivative bounds from the coefficient arrays.
- The certificates therefore bound the *unscaled* DF⁻¹. The flagged "rescaled-norm" risk is gone.
- Exact alternative: 1/(1 − a cos φ) = (1−a²)^{−1/2}(1 + 2Σρ^m cos mφ), with ρ = (1−√(1−a²))/a ≈ 1 − √(2δ). So F's Fourier coefficients are a finite array convolved with an explicit geometric series, with a closed-form tail.
- Free stream: e^{−ia sin φ} = Σ J_n(a)e^{−inφ} and |J_n(a)| ≤ (a/2)^n/n!, so n = 25 gives < 1e-30. Include it as data with an interval remainder. (It cannot be avoided: the only circle homeomorphisms with rational e^{iθ} are Möbius, which were rejected in round 3.)
- Advection is the coordinate-free Jacobian ∂(ψ,ω)/∂(ξ,θ) = ∂(ψ,ω)/∂(ξ,φ)/Θ_φ. That is one Θ_φ factor, not three.

### A2: the preconditioner needs NO a′ terms
Write c = a′ sin φ/Θ_φ. The a′ terms are 2c∂_ξ∂_φ + c²∂_φ² + (c_ξ + c c_φ)∂_φ. Relative to the principal form ∂_ξ² + Θ_φ⁻²∂_φ²:
- |2c ∂_ξ∂_φ| ≤ 2(cΘ_φ)|∂_ξ||Θ_φ⁻¹∂_φ| with cΘ_φ = |a′ sin φ| ≤ δ/2 ≤ 0.125.
- c²Θ_φ² ≤ 0.016.
- The first-order remainder is compact.

So the preconditioner *without* the a′ terms is spectrally equivalent, with the form perturbation ≤ 0.14. Orszag plus a 0.14 relative perturbation leaves GMRES counts O(10).

The only change needed is a per-ring a[i] (the scalar self.a becomes an array) and a non-uniform 3-point ξ-stencil on the CGL nodes, a few lines. Alternatively, keep the uniform FD grid and precondition by interpolate → FD solve → interpolate. That costs a mild log N in the equivalence constant and needs zero changes to omann.

### A3: continuation by resolution sequencing; no full-resolution continuation
- Run the ε-continuation at LOW spectral resolution (Nφ ≈ 48, K = 5, Nr ≈ 40, Fix(S)). That is about 1/4 the unknowns of the target.
- Spectral prolongation is exact zero-padding. The prolonged orbit's error equals the neglected coefficients. With super-geometric angular decay and ratio 0.12 per harmonic (|ω₆| ~ 3e-6), the error is ≲ 1e-3 < basin 2e-3.
- So a single Newton solve at full resolution at Re = 50 suffices. The step count of the low-resolution continuation is as before (the secant predictor error ~ Δε²; earlier C2 steps converged in 2–4 iterations).
- **Honest condition:** the ≲ 1e-3 prolongation error is an estimate. If the first full-resolution Newton step grows, add one intermediate level (Nφ = 64, K = 7).

## Round 5: further reductions (no runs)

### Residual: no interval subdivision. Wiener-algebra norms replace branch-and-bound.
- sup|f| ≤ ‖f‖_W := Σ|f̂| over Chebyshev × Fourier coefficients. That is one coefficient sum, no cells.
- Compute F itself, not F̃: F = F̃ · Θ_φ⁻³ with Θ_φ⁻¹ = (1−a²)^{−1/2}(1 + 2Σρ^m cos mφ). This is an exact finite convolution plus a geometric tail, closed form per ξ-coefficient. Expand a(ξ)-dependence in Chebyshev, entire, with explicit remainder.
- The weight is not an obstacle. W⁴ = (1+r)²(1+r−r cos θ)², and cos θ, cos²θ are Jacobi–Anger series in φ (entire, |J_n(a)| ≤ (a/2)^n/n!). So W⁴F is again coefficient-computable, and ‖F‖_Y ≤ sup_ξ ‖W⁴F(ξ,·)‖_W ≤ Σ over all coefficients.
- Loss vs the true sup: factor ≲ 2–3 for smooth F. That is within the budget.
- Cost: summing arrays. No interval branch-and-bound code.

### Preconditioner: zero changes to omann, with the stability condition stated
Use P = I_loc · J_FD⁻¹ · E, where:
- E evaluates the spectral field on the uniform FD grid (stable);
- I_loc is *local* cubic interpolation back to the CGL nodes, with Lebesgue constant ≤ 1.25. Never use global interpolation from uniform nodes, which has an exponential Lebesgue constant (Runge).

Near the wall, CGL spacing ~ L/N² is finer than the uniform grid, so a few wall-layer modes are invisible to P. The GMRES count grows by roughly that number (≈ N_c − resolvable). Mitigation: take the FD radial grid at 2× Nr. This is the same code, only an argument.

### Continuation: the factor-2 margin is gone. Kantorovich is checked a priori, and the real correction is ~50× below the basin.
Correction: the harmonic sizes are ω₃ = 1.9e-2, ω₄ ≈ 2.3e-3, ω₅ ≈ 2.7e-4, ω₆ ≈ 3.2e-5 (last round's "3e-6" was a slip).

What matters for Newton is not ‖x_pad − x*‖ but the first correction η₀ = ‖DF⁻¹F(x_pad)‖:
- If the low-resolution solve is Galerkin, with exact dealiased products (which our convolution residual gives), then P_low F(x_pad) = 0 exactly. The residual lives only in the dropped modes.
- **Dropped spatial modes (m > 24 per parity):** DF⁻¹ there is diffusion-dominated, with damping ≥ ν(m/Θ_φ)² ≥ 0.043·24²/4 ≈ 6 relative to the raw residual, and larger where Θ_φ is small. So these contribute ≲ tail/6.
- **Dropped harmonics (k = 6…8):** the Newton correction reproduces the missing harmonics themselves, η₀ ≈ |ω₆| ≈ 3e-5, plus their feedback on k ≤ 5 at relative size 0.12.
- **Hence η₀ ≲ 5e-5.** Kantorovich h = Lip·‖DF⁻¹‖·η₀ ≈ 10·50·5e-5 = 0.025 ≪ 1/2.
- The a-priori check costs one linear solve at full resolution before committing. If h < 1/2, convergence is guaranteed, not estimated.

**Net:** one low-resolution continuation plus one full-resolution Newton solve, with guaranteed convergence checked before the solve. No intermediate level is needed.

## Round 6: the three risks — two dissolved, one exposes a real flaw (Sept 25)

### Risk 1: high-mode threshold, from ~110 down to ~20–30
The crude bound compared diffusion with *advection*. But U·∇ is skew-adjoint in L² (div U = 0), so it contributes nothing to Re⟨−Lv, v⟩. The only non-skew term is (v·∇)Ω_U, and v = K∗ζ gains one derivative (Biot–Savart), so |(v·∇)Ω| ≲ |∇Ω| ‖ζ‖/|k_phys|. Coercivity on high modes therefore needs only

  ν|k_phys|³ > |∇Ω_U| (local).

Mapped wavenumber: |k_phys| = m/(r Θ_φ).
- Near the body, r ~ 1, |∇Ω| ~ ω/δ_BL ≈ 45, so |k| > (45/0.043)^{1/3} ≈ 10. Upstream (Θ_φ ≤ 2) this is m ≳ 20. In the wake (Θ_φ ≈ 0.25), m ≳ 3.
- In the far wake, r = 100, |∇Ω| ~ ν^{−1/2} r^{−3/2} ~ 5e-3, and Θ_φ ≈ δ = 0.025, so m ≳ 2.5·0.5 ≈ 1.
- Off the wake, ∇Ω is exponentially small.

So **M_* ≈ 20–30 < Nφ/2**. The complement is coercive with room to spare, and 128 modes are not needed.

Honest caveat: this is an L²/H¹ coercivity statement. The tail block must be carried in an L²-type norm, and the sup-norm finite block is coupled to it through Bernstein (sup ≤ √N·L² on the finite span). That is an explicit N-dependent factor, not a new unknown.

### Risk 3: the overshoot of the coefficient-sum bound, dissolved outright
The NK budget is 2B²·Lip·‖F‖ < 1. With B = 100 and Lip = 10, this needs ‖F‖ < 5e-6. The expected spectral residual is ~1e-10, so even a 1000× overshoot, or a 1000× miss in the 1e-10 estimate, passes. The margin is about 4 decades, independent of the unmeasured figure.

### Risk 2: size of ‖DF⁻¹‖ — the budget is fine, but the C3 PLAN IS BROKEN
- **Budget.** With ‖F‖ ~ 1e-10, NK tolerates B up to ~2e4, i.e. 200× the FD numbers. So the size of B is not the risk.
- **The real problem.** The block-diagonal Neumann argument (CRUSH2 §2) needs θ = ‖𝔇⁻¹𝔒‖ < 1. The coupling of harmonic k to k±1 goes through v̄₁, which is O(1) at Re = 50 (|ω̄₁| = 1.25, ε = 1.1). I earlier used the ratio v̄₂/v̄₁ ≈ 0.12, which was wrong. With ‖L_k⁻¹‖ ≈ 40–100, **θ ≈ 40–100 ≫ 1.** Single-harmonic certificates about the mean flow do NOT close at Re = 50.
- **Consequence.** Item 8 (34 single-harmonic certificates) must be replaced by ONE coupled certificate on harmonics 0 ≤ k < k₀. There is a Schur complement onto the tail k ≥ k₀, where the time-dependent Lemma 1 (G_s taken as a sup over t, including v̄'s oscillation) gives an explicit resolvent.
  - Size at k₀ = 36 in Fix(S): ~1.5e5 complex unknowns, block-banded (bandwidth K = 8).
  - A sparse LU approximate inverse is fine. The cost is the rigorous defect bound ‖I − A·DF‖, which is minutes to hours, not seconds.
- **Levers to shrink it (math):**
  - (a) Sharpen Y₀. k₀ = Y₀/Ω, and Y₀ = 12.8 is a crude energy constant. The time-averaged stretching (not the sup) halves it if the Lemma 1 argument is run in the time-integrated form.
  - (b) Weight harmonics by λ^{|k|} in the tail norm, so that the upward coupling through v̄₁ enters the tail as 1.25λ against kΩ, which dominates for large k.
  - (c) Floquet alternative: invertibility ⇔ no Floquet multiplier = 1 besides the phase direction. The orbit is numerically stable, but certifying the monodromy rigorously is its own job.

## Round 7: section C by mathematics; section B status (Sept 25)

### Item 7, pushing k₀ down: BOTH proposed levers fail. What actually works is a different mechanism.
Lemma 1's mechanism: pair the equation with ∂_t v. The ν-term integrates to zero over a period (−ν/2 d/dt‖∇v‖²). This gives k₀Ω‖v‖ ≤ ‖f‖ + ‖U‖_∞‖∇v‖ + C‖v‖, closed by the energy bound ν‖∇v‖² ≤ G‖v‖² + ‖f‖‖v‖. Hence Y₀ ≈ ‖U‖_∞√(G_s/ν) + … = 1.18·8.1 + … ≈ 12.8.
- **Time-averaging (lever a) fails.** U(t) multiplies ∇v(t) pointwise in t. Cauchy–Schwarz in t returns sup_t, not the mean. There is no halving.
- **λ^{|k|} weights (lever b) fail.** The argument lives in L²(time), and a harmonic weight is not an L²-in-t isometry. It changes nothing in the ∂_t-pairing.
- **Oseen-relative splitting fails.** e₁·∇ commutes with Δ, so the Oseen operator is normal, and its resolvent at ikΩ is 1/(νk²Ω²) = 183/k². That is WORSE than 1/(kΩ) for k < 65.

**What does work: split the multiplier, not the time.** The large factor is ‖U‖_∞ ≈ 1.18, and it is dominated by e₁ (|w| ≲ 0.3). Pair with ∂_t v + ∂_x v, i.e. the material derivative D_t = ∂_t + e₁·∇, instead of ∂_t:
- ⟨νΔv, D_t v⟩ still vanishes over a period, because ⟨Δv, ∂_x v⟩ = 0 by skew-adjointness and translation.
- The e₁-advection term is absorbed into D_t exactly.
- ‖D_t v‖ ≥ ? needs a lower bound. On a time-harmonic mode k it is the symbol ikΩ + iξ₁, which VANISHES on the plane ξ₁ = −kΩ. So D_t has no uniform lower bound, and this also fails as stated.

**Honest verdict.** k₀ = 36 is not reducible by a cheap energy trick. The coupling through e₁ (not through v̄₁) is what sets it, and the mean-flow wake physics is genuinely there. The real lever is the COST of the k < 36 certificate, not k₀ itself. Next.

### Item 8, the coupled certificate: the cost drops from "minutes–hours" to one sparse LU plus linear-cost bounds
Take A = (L̃Ũ)⁻¹, the computed block-banded sparse LU of DF_{k<36} in Fix(S).
- **Defect.** ‖I − A·DF‖ ≤ ‖A‖·‖DF − L̃Ũ‖, and |DF − L̃Ũ| ≤ γ_n |L̃||Ũ| (Higham backward error, rigorous). The right side is computed as |L̃|(|Ũ|e) with O(nnz) work. There are no N² column sums.
- **‖A‖_∞.** For triangular T, |T⁻¹| ≤ ⟨T⟩⁻¹ (comparison matrix: ⟨T⟩ has |diag| and −|offdiag|, and a triangular ⟨T⟩ is always an M-matrix). So ‖A‖_∞ ≤ ‖⟨Ũ⟩⁻¹⟨L̃⟩⁻¹e‖_∞: two nonnegative triangular solves with directed rounding.
- **Weighted norms.** Apply the diagonal weights D_Y, D_X by similarity, D_X A D_Y⁻¹, before taking |·|. That is still O(nnz).
- **Honest risk.** ⟨T⟩⁻¹ can overestimate |T⁻¹| exponentially when the factors are far from diagonally dominant. Fallback: the existing d5fast column-block certificate on the Schur-reduced system. Since this is block-banded in k, a block-tridiagonal (bandwidth 8) recursion gives cost linear in k₀ with dense blocks of size ≈ 2048 in Fix(S): 36·8 dense 2048² LU-solves ≈ 36·8·(2048³/3) ≈ 8e11 flops ≈ minutes.

### Item 9 (time-harmonic tail) and item 10 (spatial high modes): one Schur complement, written out
X = X_fin ⊕ X_tail, with ‖v‖ = max(‖Pv‖_{sup-weighted}, κ‖Qv‖_{H¹}), and DF = [[𝒜, ℬ],[𝒞, 𝒟]] (P = finite: k < 36 and m ≤ M; Q = rest).
- ‖𝒟⁻¹‖_{H⁻¹→H¹} ≤ 1/μ, where μ = coercivity margin = min(k₀Ω − Y₀, ν|k|² − |∇Ω|/|k| on m > M) > 0 (Lemma 1 + round 6).
- ℬ and 𝒞 are nonzero only in a band of width N_x̄ (the orbit's bandwidth) around the cut, since products of a mode with x̄ shift it by at most N_x̄:
  - ‖ℬ‖ ≤ ‖∇x̄‖_∞ · Bernstein(√N_fin);
  - ‖𝒞‖ ≤ (x̄ coefficients beyond M − N_x̄) — tiny, because x̄ decays super-geometrically.
- **Closure:** ‖𝒜⁻¹‖·‖ℬ‖·‖𝒟⁻¹‖·‖𝒞‖ < 1. Since ‖𝒞‖ is tail-small, this holds with room. Choose κ to balance the ℬ and 𝒞 scalings. **Written out; no new unknown.**

### Section B status
- **A₁(25), indicative on the old FD orbit:** sup|v̄₁| at r = 24.9 is 0.185, so A₁² = 0.034 and ‖L₀⁻¹‖ ≲ 52 + 70·0.034 ≈ 54. (With the real-amplitude convention 2|v̂₁|, it is 0.37 → ≈ 62.) The rigorous value awaits the spectral orbit.
- **Residual ‖F(x̄)‖_Y:** cannot be evaluated until the spectral orbit exists (A3). No shortcut.
- **Lipschitz:** requires X to control ∇ω. The current X (ψ/r, W²|ω|) does not, and the advection term u·∇ζ needs a derivative. **Fix:** add sup W²|∇ω| to X (the certificates then gain one row of weights), or run NK in the fixed-point form x ↦ x − A·F(x), where A = DF⁻¹ supplies the smoothing. Then Lip(F) ≤ 2·C_BS·C_∇, where C_BS is the weighted Biot–Savart velocity bound (|v| ≲ W⁻¹‖ω‖, Lemma 2′) and C_∇ is the gradient weight. Both are explicit once X is fixed.
