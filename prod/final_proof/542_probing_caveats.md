# 542 — Caveats of 541 resolved: far Biot–Savart contamination is subtracted exactly to first order; the near-wall colouring is 1D. Final cost ≈ 5–15 min batched.

## Caveat 1: the far Biot–Savart (BS) part inside probe runs
Probes sum many columns of one colour. Through the BS source −u·∇Ω, each column also acts far outside its footprint. For a unit bump (L¹ ≈ h = 0.4)
over Δt = 0.25 at distance d, the effect is Δt·|∇Ω|·0.4/(2πd) ≈ 1.6e-3·|∇Ω|/d. That is not negligible against the 1e-4 footprint tolerance, and
cannot be made so by spacing.
- **Truncate-and-add (killed).** Probe with a truncated kernel and add the far part by Lie–Trotter splitting. The splitting error is
  ~δt·‖[L_loc, B_far]‖, with B_far ~ 20 near the body, so it is too big.
- **Random-sign repetition (killed as deterministic).** Contamination averages down only as 1/√q, which is probabilistic.
- **Exact first-order subtraction (adopted).** The far coupling factorizes: B_far(t)ζ = Σ_k a_k(x, t)·μ_k(ζ). Here μ_k are the multipole moments
  of ζ (exact linear functionals), and a_k = (multipole velocity field)·∇Ω(t), known from the orbit's harmonics.
  - For a probe vector ζ_P = Σ_{i∈colour} e_i, its moments μ_k(ζ_P) are exact numbers. The first-order far response
    ∫_{t_j}^{t_{j+1}} Σ_k a_k(s)μ_k(ζ_P)ds is computable without any run.
  - Subtract it from the probe output inside each column's footprint before separating the columns.
  - **The remainder is second order:** ≤ ½δt²·‖L‖_loc·‖B_far‖_{ζ_P} plus moment drift, rigorously bounded. With δt = 0.25,
    |U|κ ≈ 3 and the far-BS bound above, it is ≈ 0.03·3·1.6e-3/d ≈ 1.5e-4/d. **Below the 1e-4 footprint tolerance for d ≥ 2.**
  - The near-field part of BS, within the footprint, stays in the probe as genuine local dynamics.

## Caveat 2: the near-wall layer
Band functions in the boundary layer are thin (h_r ≈ 0.05, h_θ ≈ r/m ≈ 0.06). A 2D colouring estimate gives n_c ≈ (1 + 2ρ_f/h)² ≈ 600, which is wrong.
- The layer is **quasi-1D**: thickness δ_BL ≈ 0.15, length 2π.
- Columns: (2π/h_θ)·(δ_BL/h_r) ≈ 100·3 ≈ 300.
- Footprint along the wall: ρ_f ≈ 6√(νΔt) + h ≈ 0.65 at Δt = 0.25, i.e. ≈ 11 elements in θ. All radial layers overlap.
- **Colours ≈ (2·11 + 1)·3 ≈ 70**, linear in the footprint because the layer is 1D. At Δt = 0.1: ρ_f ≈ 0.44 → about 45.
- Near the wall U ≈ 0, so transport adds nothing to the footprint there.
- **Colour count overall: n_c = max over regions ≈ 50–70.** Colours are shared, so each run carries one colour class of every region simultaneously.

## Caveat 3 (new): the wall-vorticity condition is non-local along the wall
In velocity form near the body there is no wall-vorticity condition; pressure gives the non-locality instead. The Leray projection over Δt acts like BS
on ∇·(stuff). **The same first-order subtraction applies**, using the pressure Green's function moments on the near disc. It is precomputed once.

## Final cost
- Period-equivalents ≈ n_c/2 ≈ 25–35 for the half-period map (541; independent of the segment count).
- Per period-equivalent: 135 s (H = 0.1, SDC 3/3).
- **Batched:** all n_c probes advance together. The work is the four bmul passes plus projections, which become GEMM at about 10–20×.
- **Total ≈ 30 × 135 s/15 ≈ 4.5 min float, ≈ 10 min validated.** The dense algebra at 1.5e3 is minutes. Y₀ is one forced run.

The cost chain over this session:
**cluster-scale (535) → tens of hours (536) → 5–10 h (537, corrected to about 30 h) → 6 h (540) → 1–2 h (541) → ≈ 10 min (542).**

## What is left to build
1. A batched probe stepper: integ6c with B right-hand sides, GEMM bmul, a shared base-flow cache, and moment and footprint bookkeeping.
2. Precomputed multipole/pressure moment operators on the band basis.
3. The colouring of the band (greedy on the footprint graph).
4. An interval residual check per step.
5. The dense verified linear algebra (Rump-type SVD and inverse enclosures, 1.5e3).

Everything else is closed form or already measured.
