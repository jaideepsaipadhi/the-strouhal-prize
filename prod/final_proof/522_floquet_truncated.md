# 522 — First attempt at b: Floquet multipliers of the truncated linearisation are spuriously unstable

## Setup
- **Arnoldi on M,** the one-period map of the homogeneous linearisation, with integ6c as the matvec (scripts/a412/arnoldi.py).
- **Problem:** R48_1 orbit, gal radial basis on [1, 48], m0free outer condition, |m| ≤ 96, NTG 512, SDC K = 6. About 140 s per period.
- **Start vector:** random, ∝ e^{−m/4}. Krylov dimension 14.

## Result
Ritz values settle by k ≈ 10–14:

| k | \|μ₁\| … \|μ₆\| |
|---|---|
| 10 | 1.460, 1.357, 1.086, 0.997, 0.901, 0.822 |
| 14 | **1.476, 1.377, 1.177, 1.100, 0.957, 0.956** |

μ₁ = 1.411 + 0.434i.

## Reading
- **The true orbit is stable.** Its multipliers are 1 (the phase/neutral mode) and the second pair at 0.63 (floq.py and 489, which agree to 1e-3). The four multipliers with |μ| > 1 here are
  **spurious**: they belong to the truncated problem, not to the flow.
- **The likely cause is the outer condition on the inflow arc.** m0free imposes ψ = 0 for m ≥ 1 and the natural ω-condition for every m, at every angle, including upstream, where
  fluid *enters* through r = RO. An inflow boundary needs the vorticity prescribed (ω = 0 incoming). A natural/flux condition there can feed growth.
  - This matches the observation that 'allfree' was outright ill-posed at RO = 14 (519).
  - It matches 489's sponge run (RO = 40), which had a milder spurious leading pair of |1.03|.
  - Per-mode Fourier conditions cannot distinguish inflow from outflow angles, so the fix has to be angular.
- **Consequence.** The integ5/6 domain setup, which was fine for the forced response over one period (520–521, where growth is mild, ~1.4 per period), is **not** adequate for M's spectrum or for b.
  - The Y₀ proxies of 520/521 are one-period responses. Spurious growth of at most ~1.4× could have inflated them by about that factor at most.
  - b requires (I − M)⁻¹, and with |μ| > 1 the truncated (I − M)⁻¹ is meaningless as an estimate of the true one.

## Fix options
1. **An absorbing outer annulus (sponge)** σ(r, θ) acting on ω, active only where U·n < 0 (inflow) or everywhere, applied in physical space inside the pseudo-spectral N. 489 had a sponge with a small residual artefact.
   Validate by recovering the second multiplier 0.63 and the neutral 1, at RO 48 and 60 for comparison.
2. **The certificate's own architecture** (457 A1): global dynamics, with the far zone carried by the mid-zone weighted vorticity and Z3. This is the real answer for b, and the original plan of 474/488.

Option 1 is cheap: a few lines in the C stepper's N plus one Arnoldi run, about 35 min. It is next.

## Sponge test: the outer condition is not the cause
I put the sponge (SPONGE = 2, quadratic on r ∈ [40, 48], all angles, acting on ω) in integ6c's N and ran the same Arnoldi.

| k | \|μ₁\| … \|μ₅\| |
|---|---|
| 6 | 1.77, 1.66, 1.05, 1.02, 0.65 |
| 7 | **1.81, 1.73, 1.09, 1.00, 1.00** |

The run was stopped at k = 7.

**The sponge makes the spurious multipliers larger.** So absorbing the inflow/outflow arc does not remove them, and the inflow-arc hypothesis is **killed**. Some candidates remain:
- **(i) The time integrator.** SDC with K = 6 sweeps at H = 0.04 over 410 steps. Its stability was checked only through 150-step defect runs, never through period-map spectra.
- **(ii) The m0free m = 0 natural condition.** It may admit a growing mean mode, but that would be one multiplier, not two complex pairs.
- **(iii) A sign or term error in the linearisation N** (U·∇ω + u·∇Ω̄). The forced-response and defect tests would not catch this, because they check self-consistency, not the operator.

**Decisive check for (iii) and (i), next.** Compare one period-map application of integ6c, on a smooth start vector, against floq.py's / integ1's independent stepper on the same orbit, domain and data. 489's
integ1 reproduced floq.py's 0.629. If they disagree, the operator is wrong. If they agree, it is the domain and BC. Until this is settled, **b cannot be estimated from these steppers, and the Y₀ proxies of 520/521
carry an extra uncertainty factor of up to ~1.5–1.8 from possible spurious growth over one period.**

## Correction: complex Arnoldi was invalid, but real Arnoldi confirms the spurious growth
- **Why complex Arnoldi was wrong.** In rfft coefficients the period map is only **R-linear**: irfft drops the imaginary part of m = 0, and the background couples c_m with conj(c_m).
  So complex Arnoldi (the runs above) is invalid. The real Arnoldi (arnoldi_r.py, (Re, Im) stacked, Im(m = 0) ≡ 0) converges to:
  - k = 16: |μ| = **1.401, 1.401**, 1.154, 1.154, 0.958, 0.958, 0.886, 0.886;
  - μ₁ = 1.359 + 0.342i, phase 0.039 cycles per period.
- **Time step: ruled out.** One period on the top Ritz vector gives |Mx|/|x| = 1.4150 at H = 0.04 (410 steps) and **1.4150 at H = 0.02** (820 steps), identical to 4 digits.
- **Where the mode lives:** |u|² shares by radius are 0.43 at r = 8–20, 0.40 at 20–40, 0.10 at 3–8, and only 0.014 at 44–48. 86% is in the wake sector at r < 36. It is low-m
  (m = 1–5 carry 55%) and smooth. **It is an interior wake mode, not a boundary layer.**

## Mechanism (most likely): the outer condition makes the wake *confined*
m0free sets ψ_m(RO) = 0 for m ≥ 1, which means **u_r = imψ/r = 0 at RO**. For the perturbation the outer circle is impermeable: a closed box with an open-flow base state passing through it.
Confined wakes have different, and less stable, global modes than free wakes. The true condition is the exterior potential match: ψ continuous with ψ_r(RO) = −|m|ψ/RO, and the exterior kinetic energy
m|ψ(RO)|² in the mass form.

My 519 'lap' attempt added both, but it omitted the viscous boundary term. Integrating ⟨νΔω, φ⟩ by parts twice with the natural ω_r = 0 and φ_r = −mφ/RO leaves **+ν m ω(RO) φ(RO)**, a
rank-one, non-symmetric term per m. That is why 'lap' blew up.

## Next
Implement 'ext' correctly:
- **Basis:** a per-m basis change at the RO vertex, V₀ → V₀ + α_m V₁ with α_m from the ψ_r condition, with V₁ eliminated. That keeps the banded SPD structure for Mass and the symmetric part of A.
- **Boundary term:** the rank-one term ν m ω(RO)φ(RO) is treated explicitly in Fexp, or by Sherman–Morrison in the implicit solve.
- **Checks:** the spurious pair should disappear, leaving the neutral 1 and 0.63.

The per-m basis change also has to reach the quadrature evaluation. That means a per-m correction column in bmul, since only one dof changes.

## 'ext' outer condition implemented, and it blows up; the cause is identified
**Implementation** (BCR = ext, dense integ5c path). For m ≥ 1:
- constraint ψ_r(RO) = −mψ(RO)/RO, via a per-m null-space transform;
- Mass += m v₀v₀ᵀ, the exterior kinetic energy, which follows exactly from integrating ⟨−Δψ_t, φ⟩ by parts with that constraint;
- A += m v₀ (ΔB|_RO)ᵀ, the viscous boundary term from integrating ⟨νΔω, φ⟩ by parts twice with ω_r = 0.

m = 0 is left free, as in m0free.

**Result.** One period of real Arnoldi gives |μ| = 2.3e5, so the problem is unstable.

**Diagnosis.** The viscous part is fine. The generalized eigenvalues of (−νA_eff, M_eff) all have negative real part, for m = 1, 2, 5, 20, 60. The growth is **advective**. With φ(RO) ≠ 0 the
advection term ⟨U·∇ω, φ⟩ has boundary energy flux ½∮(U·n)ω². On the **inflow arc**, U·n < 0, that flux feeds energy in, because nothing prescribes ω there. m0free hid this, since its test functions vanish
at RO for m ≥ 1. The same mechanism explains why 'allfree' was ill-posed (519).

**Fix.** Add a weak inflow condition: an upwind boundary penalty −∮ min(U·n, 0) ω φ dθ at r = RO, which imposes ω = 0 on the inflow arc. It is angular, so it is computed in physical θ:
- evaluate ω(RO, θ, t) and U_r(RO, θ, t);
- FFT the product min(U_r, 0)·ω;
- add the result to the right-hand side at the v₀ (RO-vertex) dof for each m.

The term is local in time and cheap, about one extra FFT per Fexp. Expected outcome: a stable, non-confining outer boundary, so the spurious |μ| = 1.40 pair goes and 1 and 0.63 remain.

## Inflow penalty test (BCR = ext + upwind penalty at RO, explicit in Fexp; random unit start, T/10 = 41 steps)

| PEN | ‖y(T/10)‖ |
|---|---|
| 0 | 9.7e2 |
| 1 | 2.5e1 |
| 5 | 1.8e2 |
| 20 | overflow (explicit stiffness) |

The penalty helps, 40× at PEN = 1, but nothing stabilises. In the ψ-Galerkin form the energy is kinetic, ⟨ω, ψ⟩, so the inflow flux ∮U·n ωψ is not sign-controlled by an ω-penalty.
And explicit treatment of a strong penalty is stiff.

## Conclusion of 522: stop patching outer conditions in the ψ-Galerkin polar model
Every local ψ-condition I tried at RO fails one way or another:

| condition | failure |
|---|---|
| Dirichlet velocity | cut layer at the wake exit (518) |
| m0free | confinement, spurious \|μ\| = 1.40 |
| allfree | ill-posed |
| ext ± penalty | inflow-flux instability |

The structural reason: in the stream-function form, the outer condition must do two jobs at once. It must let the perturbation's *velocity* through, which is elliptic and non-local, and it must prescribe
*vorticity* on inflow, which is hyperbolic and angular. Per-mode conditions cannot do the second.

**The formulation that separates the two jobs is the one 488 specified:** a vorticity unknown ω, with the velocity from the exact elliptic solve, i.e. Poisson for ψ with the exact exterior Laplace DtN ψ_r = −|m|ψ/R
per mode. That is legitimate there because the elliptic problem has no inflow issue. The ω-equation, which is second-order advection–diffusion, gets a physical-space sponge or inflow ω = 0 near R,
and a sponge works there. Interior pieces carry over: the C stepper's FFT products, banded solves, SDC and forcing all reuse. The change is the unknown (ω instead of ψ) and a per-mode Poisson
solve inside Fexp.

That is the next build.

## Velocity sponge: the spurious instability is gone
- **Setup.** Rayleigh friction −σ(r)u on the perturbation *velocity*, with σ = (r − 36)²/12² on [36, 48]. In the ψ-Galerkin form it is the symmetric, kinetic-energy-dissipative term ∫σ(ψ′φ′ + m²ψφ/r²)r dr,
  folded into A, so it is implicit and banded. m0free at RO = 48, R48_1 orbit, |m| ≤ 96, real Arnoldi, k = 16.
- **Ritz values** (converged to about 1e-4 by k = 12–16):

  **μ = 1.0892, 0.8647, 0.360 ± 0.431i (|μ| = 0.562), 0.078 ± 0.505i (0.511), 0.424…**

- **Reading.**
  - **The confined-wake pair (1.40) is gone.** The sponge absorbs the perturbation velocity before it reaches the impermeable m0free circle. This confirms 522's confinement diagnosis.
  - **The spectrum now resembles the true one** (floq.py and 489: neutral 1, second pair 0.629), but the neutral mode sits at **1.089**, not 1. The phase mode ∂_t x̄ solves the linearisation only if x̄ solves *this* model's
    equations. x̄ is gal's orbit at R = 48 with the W closure, and the model differs from that in the sponge layer and the outer condition. So the 9% shift measures the model mismatch on the slowest mode,
    and the second complex pair, 0.562 vs 0.629, is off by about 11% as well.
  - **The real multiplier 0.865 is new.** It is not among floq's leading multipliers, so it may be a sponge/boundary-related slow mode.
- **Rough b, with caveats.** Bordering removes the neutral direction. The rest gives ‖(I − M)⁻¹‖ ≳ 1/(1 − 0.865) ≈ 7.4 from the real mode, and the transient factor Φ* plus the Duhamel factor T come on top,
  so b ~ 7.4 × Φ*(~3–30) ~ 20–200. That is not yet an estimate to rely on: the 0.865 mode may be an artefact, and the model is about 10% off on the physical modes.

## Status / next
The ψ-Galerkin polar model with a velocity sponge is the first stable truncation. It is not quantitatively faithful at the 1% level: the neutral mode is 1.089, the second pair is 11% off.
**Next.**
1. Check σ and r₀ sensitivity (σ 0.5/2, r₀ 30/40) and RO = 60 against R60_4. If the spectrum moves toward (1, 0.629) as the sponge moves out and weakens, the model converges, and b can be read off at the converged
   setting via ‖(I − M)⁻¹‖ on the bordered complement, computed by GMRES with this stepper.
2. Otherwise go to the ω-formulation (above).

## Sponge moved out: RO = 60 (R60_4 orbit, g60_mid closure, sponge σ = 1 on [48, 60]), real Arnoldi k = 13

| | RO = 48, sponge on [36, 48] | **RO = 60, sponge on [48, 60]** | true (floq.py / 489) |
|---|---|---|---|
| top multiplier | 1.0892 (real) | **0.9883 ± 0.1369i, \|μ\| = 0.998** | 1 (neutral) |
| next | 0.8647 (real) | **0.5766 ± 0.3136i, \|μ\| = 0.656** | — |
| | \|0.562\| pair | **0.2938 ± 0.5549i, \|μ\| = 0.628** | **0.629** pair |

**Reading.**
- **The model converges as the sponge moves out.**
  - The neutral mode is within 2e-3 of 1 in modulus. It shows as a slightly split complex pair, not yet fully converged at k = 13.
  - The suspicious real 0.865 mode is gone, confirming it was a sponge artefact.
  - **The physical second pair, |μ| = 0.628, matches floq.py's 0.629 to 0.2%.**
- **A new pair at |μ| = 0.656** sits just above it. Either it is a genuine Floquet pair that floq.py, which had a different truncation, did not report, or it is a residual sponge mode. It matters for b, since 1/(1 − 0.656) ≈ 2.9.
- **This is the first truncated linearisation that reproduces the physical spectrum: (≈1, 0.63).** It is usable for b, with the neutral direction removed by bordering.

## Next: b from this model
Run GMRES on the bordered (I − M) at the RO = 60 setting, with the phase condition against the neutral eigenvector, giving ‖(I − M)⁻¹‖ on the complement. Then apply the Duhamel and transient factors.
From the spectrum alone, the non-neutral part gives ‖(I − M)⁻¹‖ ≥ 1/(1 − 0.656) ≈ 2.9 before non-normality. Then b ≈ Φ*·2.9·(1 + …), probably **b ≲ 30–60**. With Y₀ ≈ 2.6e-4 (R = 48) or 5.9e-4 (R = 60) and L = 4,
that puts 2Y₀bL at roughly 0.06–0.28: **close to, and possibly inside, the closable regime.** This needs the actual GMRES number.

## b from the Krylov data (no new runs)
Singular values of (I − H̄) on the Krylov space (k = 13 or 16). These are a Ritz approximation of (I − M), so the smallest values are overestimates and the inverse norms are lower bounds.

| setting | σ₁ (neutral) | σ₂ | σ₃ | ‖(I − M)⁻¹‖ on the complement |
|---|---|---|---|---|
| RO = 60, sponge on [48, 60] | 0.0040 | **0.223** | 0.570 | **≳ 4.5** |
| RO = 48, sponge on [36, 48] | 0.0074 | 0.154 | 0.477 | ≳ 6.5 |

- σ₂ = 0.223 at RO = 60 may belong to the conjugate partner of the slightly split near-neutral pair (0.988 ± 0.137i, not converged). If that partner is an artefact, the true σ₂ is closer to 1 − 0.656 ≈ 0.34, giving ‖(I − M)⁻¹‖ ≈ 3.
- **Assembling b** with the 456 §1 Duhamel bound: sup_t|v| ≤ Φ*(‖(I − M)⁻¹‖Φ* + 1)·T·sup_t|f|, with T = 16.4 and Φ* ≈ 1.5–2 for the in-period transient. This gives **b ≈ 1.5·(3·1.5 + 1)·16.4 ≈ 135 to 2·(4.5·2 + 1)·16.4 ≈ 330.**
  The factor T is the crude part. The measured forced responses saturate within about 5 time units (520), which suggests an effective T_eff ≈ 5 and **b_eff ≈ 40–100**.
- **NK check (L = 4).** 2Y₀bL with Y₀ = 2.6e-4 (R = 48):
  - b = 330: **0.69** (fails 2.8×);
  - b = 135: 0.28 (fails narrowly);
  - b_eff = 40–100: **0.08–0.21** (passes).

  **The closure now hinges on replacing the crude T in the Duhamel bound by the true integrated decay** ∫₀^∞ ‖Φ(t, s)‖ ds on the bordered complement, which is measurable with the stepper. It no longer hinges on Y₀.
