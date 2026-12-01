# 686 — Near-body propagator build, step 1: the time-periodic base on the near-wake strip from the orbit

sb1.py samples the R48M176 orbit (all 21 harmonics, base included) onto the strip [12, 48] × [−6, 6]
(dx = 1, dy = 0.5) as Cartesian (u, v, ω) per harmonic → /tmp/strip_gal_base.npz.
Checks:
- mean u on the wake axis: 0.346 (x = 12), 0.674 (24), 0.797 (47). That matches W48_1's 0.80 at x = 48, so the two
  bases join consistently at the gal/W handover;
- street harmonics max |û_k|: k = 1: 0.081, k = 2: 0.021, k = 3: 0.004. Geometric, and NOT small at k = 1
  (2|û₁| ≈ 0.16): the strip operator must be time-periodic, as expected from 676.
Plan for the remaining steps (each a separate, testable piece):
2. strip operator, time domain: ω_t + u_b(t)·∇ω + u′·∇Ω_b(t) − νΔω = 0 on [12, 100] × [−6, 6], base from gal
   (x ≤ 48) and W (x > 48), dx = 1 (16 points per shedding wavelength), dy = 0.5;
3. coupling: strip inflow ω at x = 12 from the disc trace; disc row A (ψ at r = 12) gets the strip's Biot–Savart ψ
   (the missing exterior source S of 654); row B keeps the free-Oseen outgoing vorticity condition;
4. validation: the coupled linear propagator must have a Floquet multiplier at 1 (phase mode) to the closure tolerance;
5. dense propagator (~4.7e3), σ_min(I − Ψ), then the validated CN error bound.
