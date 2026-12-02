# 691 — The 1.14 multiplier is a linearization inconsistency, not the outer closure

1. **Wake-sector row B (rowB.py, cpl_imex5.py).** At r = 20, for |y| ≲ 5 on the downstream side, the free-Oseen
   row B was replaced by matching the disc ζ to the strip ω (bilinear interpolation, smooth sector weight); Oseen was
   kept elsewhere. Result (8 blocks, residual 1.5e-6): μ = **1.145**, 0.876, 0.537 ± 0.526i, 0.152 ± 0.489i, i.e.
   unchanged. The outer closure is not the cause.

2. **Phase-vector consistency test (phasechk.py).** The orbit's ∂ₜ state P (harmonics ikΩ·[c_k; ω_k; ψ_k] from the
   r ≤ 20 refit and the strip base) must satisfy the periodic linear equation exactly:
   ikΩ·M·P_k + Σ_q B_q P_{k−q} = 0. Measured relative residuals:
   | k | disc rows | strip rows |
   |---|---|---|
   | 1 | 0.65 / 2.39 = **27%** | 0.049 / 0.208 = **24%** |
   | 2 | 0.45 / 3.75 = 12% | 0.057 / 0.265 = 21% |
   The assembled operator misses the orbit's own phase direction by ~25%. That is entirely consistent with a phase
   multiplier 14% off 1. The defect is in the linearization itself.

## Likely sources (to test in order)
(a) **Domain-dependence of gal's rows.** gal's residual contains non-local pressure-tail terms (_ptail_lin,
    _accum_pressure_tail: integrals out to the domain end). Refitting the R = 48 orbit onto an R = 20 core changes
    those, so the r ≤ 20 interior rows are no longer the R = 48 orbit's equations. Test: the nonlinear gal residual of
    the refit state on the R = 20 core (should be ~1e-6 if consistent).
(b) **Strip operator.** Central differences at dx = 1 for a ~1-wide shear layer, the base sampled at dx = 1, and the
    crude box Biot–Savart. The 24% strip residual says it does not represent the orbit's dynamics to better than
    ~20%. Test: the same residual at dx = 0.5, dy = 0.25.
(c) The refit truncation |m| ≤ 80 at r = 20 (the 4r rule), and the strip ψ read-out.
Every interface fix so far has been chasing (a)/(b): an operator that is not the true linearization cannot reproduce
μ = 1 whatever the coupling. This test is the right gate before any further coupling work.

## Test (a) done: the R = 20 core's equations are NOT the R = 48 orbit's equations
gal_core.Core(make_basis(7, 8), K = 10, M = 80) under GAL_R = 20, residual of the refit orbit state (trace rows j = 19, 20
excluded): **relative interior residual 1.85**; by harmonic |R| = 4.17 (k = 0), 0.090 (k = 1), 0.057 (k = 2).
The R = 48 orbit has residual 1.9e-6 in its own core. So restricting the orbit to r ≤ 20 does not give a solution of
gal's r ≤ 20 equations, even in the interior rows. The dominant defect is at k = 0, the mean, consistent with gal's
pressure reconstruction by a radial integral from the outer boundary (_accum_pressure_tail): its interior rows
depend on the domain end, so the r ≤ 20 linearization is not the restriction of the r ≤ 48 one.
**This explains every inner-disc result since 675** (missing or shifted phase mode, closure sensitivity): all of them
used linearizations of a different problem.
Consequences:
- An inner-disc block must be built as a restriction of the R = 48 core's Jacobian (rows with r ≤ R_c of the true
  orbit's linearization, with the pressure-tail coupling to r > R_c kept as an explicit coupling term), not as a
  fresh small-R gal core.
- Or the missing tail contribution, ∫ from R_c to 48, must be added back: as a known source for the residual, and as
  an exterior coupling for the linearization.
The strip's 24% phase residual (b) is a separate defect and still needs the resolution test.

## Correction to the comparison above (same day)
"The R = 48 orbit has residual 1.9e-6" was not like-for-like. That number is from the converged run's meta, under
its own closure file. Re-evaluated now (r48m.py) on the R = 48 core with the setup I can actually reproduce:
- Core.residual(c, Ω): |R| = 0.232 (|c| = 4.08, relative 5.7%), concentrated in interior radial rows j ≈ 49–61;
- top-level gal_core.residual(x, size): 0.125;
- the meta's own environment cannot be reproduced: its GAL_BC_G file (/tmp/g48_sec.npz) now holds M = 48 data and
  fails to broadcast against M = 176. That file has been overwritten since the orbit was converged.
So the reproducible R = 48 baseline is ~6% relative, not 1e-6, and the R = 20 refit's 185% is ~30× worse than that
baseline rather than ~1e6×. The qualitative conclusion (small-R cores are not restrictions of the orbit's equations)
stands. But **I can no longer reproduce the orbit's certified residual in this session**, which matters well beyond
this item: Y₀ = 4e-5 was computed under the original closure file. Truncating to |m| ≤ 128 leaves the residual
unchanged at 0.23; |m| ≤ 80 raises it to 1.14.
Action needed: recover or regenerate the exact closure file (g48_sec for M = 176) the orbit was converged with,
before any further consistency tests, and before the Y₀ reduction.
