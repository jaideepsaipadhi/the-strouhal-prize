# 685 — Building the near-body propagator: what the existing tools give and the real cost

- couple_abc (disc + strip, the b model) is a NONLINEAR Picard solver. Its period map is applied through a subprocess per
  vector, ~450 s each (arn_psi). A dense propagator would be ~6e3 applications × 450 s ≈ 31 days. Not usable as is.
  A linear, batched (many right-hand sides) rewrite of the disc–strip coupling is needed.
- A single polar discretization reaching the near wake (R = 60, uniform |m| ≤ 96, n ≈ 60 radial) gives N ≈ 1.2e4 per
  state. CN with 1.2e4 right-hand sides per step, LU nnz ~1e8 → ~4e12 flops/step × 128 ≈ 5e14: weeks here.
- Disc r ≤ 12 (polar, 3.6e3) + phase-factored envelope strip [12, 100] × [−6, 6] at dx = 2, dy = 0.5 (44 × 25 ≈ 1.1e3):
  N ≈ 4.7e3, ~1.5× the 679 run (≈ 3 h), IF the polar–Cartesian coupling is written as a linear operator:
  strip inflow from the disc trace at r = 12, Biot–Savart/ψ return onto the disc boundary, overlap interpolation.
  Engineering estimate: a few days of careful work plus validation (it must reproduce the orbit's phase mode at μ = 1
  to the closure tolerance, which 679 failed with the free-Oseen closure).
Verdict: the computation is affordable (hours); the build is the cost. The validated-ODE error bound for the linear CN
propagator comes after, and is standard.
