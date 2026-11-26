# 516 — Integrator: θ product tail settled (489's open item 2)

**Context.** 513–515 make the validated integrator the binding item: it gives Y₀ = ‖A F(x̄)‖ and b together. 489 left two stage-2 issues:
- the time-node error, fixed by SDC in 491/integ3, which reaches a floor of about 1e-8;
- the θ product tail, at 5e-4 relative, measured on an unsettled random start.

**Test.** integ2 on the certificate zone: r ∈ [1, 15], Dirichlet at 15, no sponge, NR 48, KO 10, Ls5 orbit, 300 steps (3 time units), product on a 3/2-padded grid:

| NT | tail beyond kept modes, relative |
|---|---|
| 128 | 1.2e-3 |
| 256 | 1.2e-6 |
| 320 | 1.2e-7 |
| 384 | **2.7e-8** |

**Reading.** The tail is not an intrinsic product spill. At NT = 128 the background U(t, θ) itself is aliased: the orbit's near-zone angular content runs to m ≈ 96
(zone Z8:96), but the grid keeps m ≤ 64. At NT ≥ 2·96 + margin it decays geometrically, about ×10 per 64 modes. **NT = 384 matches the SDC time floor (about 1e-8)**,
so the θ part can be carried as an explicit defect term rather than padded into the representation. Cost scales about linearly in NT: 0.4 s/step at 128 becomes about
1.2 s/step at 384, which is about 8 min per period per column in float.

**Next for the integrator:** run integ3 (SDC, H 0.04, M 5, K 6) at NT 384 on a *settled* state and confirm that the combined defect is ≤ 1e-7. Then stage 3, rigorous defect
norms through the 465 envelopes. Then the first certified quantity of interest: **Y₀(near) = ‖A F(x̄)‖ on r < 15**, the forced linear response to the orbit residual.
