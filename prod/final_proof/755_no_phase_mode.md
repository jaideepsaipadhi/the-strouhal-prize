# 755 — In the restricted space the extended map has no μ = 1 mode: 744's "phase block" was the frozen rows

Scripts `scripts/a412/phchk.py`, `phpow.py` (logs `/tmp/phpow.log`, `/tmp/phpow2.log`).

1. Direct test. Take the two 744 phase vectors, zero the 510 frozen strip rows (754) and the Im(m=0) entries, and
   apply E once. Best combination in their span: ‖Ev − v‖/‖v‖ = 0.104 (the other is 0.82), Rayleigh quotient
   0.985. That is not an eigenvector.
2. Power iteration with everything deflated except the phase vectors (deflation basis 11, restricted space):
   - from a random start, 25 periods: the ratio stays at 0.70–0.87 with no drift toward 1;
   - from the restricted "phase" vector itself, which is the start that would favour a μ=1 mode: the ratio is
     0.61 at the first period, then 0.6–0.93 over 14 periods, landing on the 0.72–0.79 band of 754.
   A genuine μ = 1 eigenvector in that start would hold the ratio at ≈ 1 from the first step. It does not.

Conclusion. The only μ = 1 directions of the extended map were the frozen lateral rows. With them removed, the
spectrum is 1.676 (pair), 0.967 (pair), 0.957, 0.884 (pair), … , and nothing on the unit circle. So I − E is
invertible on the admissible space and the orbit is isolated **at fixed period T**.

What this means (honest). The underlying Navier–Stokes flow is autonomous, so its linearization about a periodic
orbit must have μ = 1 with eigenvector ẋ(t). The coupled discrete model lacks it, so the model as linearized is
not time-shift equivariant. Candidate sources are the parts tied to an absolute clock rather than to the state:
the exterior memory kernels CHIST/CFAR, the emission-time tables EMT/UL and the m = 0 edge-solver records, all
built once on the reference orbit at fixed sample times. Two readings:
  (a) These are legitimately frozen (the exterior is represented by data from the reference orbit). Then the NK
      problem is posed at fixed T, there is no phase condition, and the proof certifies a periodic orbit of the
      model with T fixed. The Strouhal number then comes from T as input, not output, which does not prove what
      the prize asks.
  (b) They should move with the state. Then the linearization is missing terms (derivatives of those records
      with respect to the orbit), and both Z₁ and the spectrum above change.
This must be settled before costing further. The deflation work (radius 0.609) stands either way as a property
of E as implemented.

Next: identify which time-indexed pieces of the extended map are evaluated on the reference orbit at fixed
sample times, and check against the nonlinear model (cplstep) whether they depend on the state. Then decide
between (a) and (b).
