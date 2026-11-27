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
