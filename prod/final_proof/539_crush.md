# 539 — Crushing the rigorous computation: near-body band of about 1e3, far field by transport, flushing and multipoles

## What actually forces a computation
A rigorous b, Φ*, Γ and leak need sup bounds over the band. Krylov runs give estimates, not sups. The rigorous options are the full band matrix
M_N (one period run per column) or a contraction proof for its complement. So **cost ≈ (band dimension) × (cost of a column)**.
At the 537/538 sizes (1e4–2e4 columns at about 18 min per period at MM ≈ 200) that is weeks. **Both factors have to shrink.**

## Correction to 537
The 3 min per period quoted in 537 was the MM = 96 export. At MM = 256 (the y048M export) it is **≈ 18 min per period** (187 s for 70 of 410 steps).
537's "feasible here" estimate was too optimistic by about 6×.

## Reduction 1 — the band only needs to live near the body
Count the band of the local symmetric form restricted to r ≤ R (angle-resolved fields, ρ₀ = 0.25):

| R | band | buffer | (separable, angle-max band) |
|---|---|---|---|
| 5 | 239 | 522 | 436 |
| 8 | 528 | 949 | 966 |
| **10** | **769** | **1269** | 1388 |
| 15 | 1604 | 2280 | 2748 |

Over r ≤ 48 the count was 1.2e4–2e4. **About 90% of it is the uniform ρ₀ term over the far-field area**, not strain. The far field needs no band if
its decay comes from somewhere other than ρ₀. There are three mechanisms:

- **(a) Upstream and lateral far field: Oseen.** The deficit there is < 1e-3 (521/529), so the operator is (∂_t + U∞∂_x − νΔ) plus a perturbation
  of size ≤ 1e-3. That operator is explicit (Fourier/Oseen kernel), and its bounds are analytic. No columns.
- **(b) Downstream far field: flushing.** Material there leaves r = 48 within (48 − x)/U. In the domain energy identity the outflow flux
  ½∫(U·n)|v|² ≥ 0 removes it. Growth on the way out is bounded by the Lagrangian strain integral exp(∫S_eff dt). Pointwise this is about
  e^{4.5} ≈ 90, which is crude. The measured transient amplification is about 2 (Krylov, 523).
- **(c) Far → near feedback is finite rank.** Far vorticity acts on the near region only through Biot–Savart. The velocity is analytic in the
  near disc r ≤ R, with multipole expansion error ≤ (R/d)^p. With R = 10 and the far field at d ≥ 15, p ≈ 20 gives 3e-4.
  **So the coupling is rank ≈ 2·20 per time slice**, and its strength ~ (moment kernel) × (far amplification).

## Reduction 2 — the cost per column
- **Near-region runs only.** Columns start in r ≤ 10. Once content passes r ≈ 15 it acts only through (c), which is bounded separately, so the run
  can use an absorbing outer layer at r ≈ 15–20: MM ≈ 60, nb ≈ 80. That is about 10× cheaper than the full domain, ≈ 2 min per period.
- **Batched GEMM stepper.** The per-vector work in integ6c is dominated by four bmul (nq × nb × NM) matrix–vector passes and the projections.
  Batching B columns turns these into matrix–matrix products, about 10–20× throughput per vector. The base-flow terms and FFT plans are shared.
- **Time-step economy.** H = 0.04 with SDC (M = 5, K = 6–10) is far finer than the linear problem needs. CFL at m/r ≤ 6 in the near region allows
  H ≈ 0.1 with K = M = 5, about 3–4× cheaper.

**Columns × cost:** about 1.3e3 (buffer) × 2 min/(15 batch × 3.5 step) ≈ **1e3 × 2.3 s ≈ 50 min for M_N on the buffer, in floating point.**
Validation is +1× (a-posteriori residuals, 537). **Total ≈ 2 h**, against weeks (or 5–10 h × 6 after the 537 correction).

## What reduction 1 still owes (analysis, not compute)
1. The Oseen part (a): the explicit kernel bound and the deficit ≤ 1e-3 perturbation. Standard.
2. The flushing bound (b): either the crude e^{4.5}, if the margin can absorb it, or a sharper Lagrangian bound along the periodic wake (a 1D ray
   computation, cheap).
3. The multipole feedback (c): moments of far vorticity evolved by (b). Its strength ~ e^{4.5}·(kernel ~ 1/(2πd)·√Area) ≈ 90·5e-3·… This is the
   number that decides whether the crude flushing bound is enough. If not, (2) has to be sharpened.
4. The interface at r ≈ 15–20 between the near band and the far mechanisms is not a spectral cut. It is a spatial transition across which
   advection carries content (near → far always, far → near only upstream, via (a) explicitly). The cell-Péclet problem of 528 does not return,
   because nothing is truncated across streamlines there: the near run has an absorbing layer, and the far parts are handled analytically.

## Net
The rigorous computation goes from 1e4–2e4 columns at about 18 min to about 1.3e3 columns at about 2 s each. **About 4 orders of magnitude, to
roughly 2 h on this machine.** The price is three analytic far-field lemmas (a)–(c). The flushing amplification constant in (b)–(c) is the one
real risk.
