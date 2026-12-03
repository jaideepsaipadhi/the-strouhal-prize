# 723 — W's strip residual in V′, the cut-100 budget, and a refinement test that did not converge

## V′ of W's residual (wvprime.py: residual fields from RESID/DUMPRES, street phase e^{ikΦ₁} kept, uniform h = 0.2 grid, Δh = r by sine
transform on a box padded by 40 on every side; ‖h‖ is the V′ estimate, time-RMS over harmonics)
| x range | mean | k=1 | k=2 | total V′ |
|---|---|---|---|---|
| 48–83 | 4.4e-6 | 2.3e-6 | 4e-8 | 5.5e-6 |
| 83–156 | 1.5e-5 | 2.6e-6 | 5e-7 | 1.5e-5 |
| 156–200 | 2.4e-5 | 1.0e-5 | 3.4e-6 | 2.8e-5 |
| **48–100** | 8.5e-6 | 2.0e-6 | 1e-7 | **9.0e-6** |
| **48–200** | 3.3e-5 | 1.1e-5 | 3.4e-6 | **3.7e-5** |

## Budget (Y₀ ≤ bY route, Y < 6.6e-5)
- cut at 200 (660's choice): 1.5e-5 (disc) + 2.6e-5 (gluing) + 3.7e-5 (strip) = **7.8e-5, over ×1.2.**
- cut at 100 (662 certified ‖L‖_W = 0.037 there): 1.5e-5 + 2.6e-5 + 0.9e-5 = **5.0e-5 < 6.6e-5.** The strip part passes.
  But then x ≥ 100 is exterior, with residual R_f in the W-weighted norm: **‖R_f‖_W ≈ 1.2e-3** (x ≥ 100) or 1.1e-3 (x ≥ 200), dominated by the
  mean (k = 0). 660 assumed R_f "tiny". With ‖B₁⁻¹‖ ≈ 215–415 (k = 1), a far error of r ~ 0.3 would break 661's contraction (61r²). The mean's
  own inverse is a different, smaller number, and 660 does not state it. **Not settled: the exterior residual is ~30× larger than 660's
  working assumption and must either be reduced or shown harmless in the k = 0 block.**

## Refinement test (is the residual W's discretization error?)
W at ND = 30 (from 20) needed KW = 2 and XK = 559 to fit in memory (street LUs 0.62 GB each). RESID at ND = 38:
| x band | R2/x² ND 20 (KW 6) | R2/x² ND 30 (KW 2) | a₁ ND 20 | a₁ ND 30 |
|---|---|---|---|---|
| 83–114 | 2.4e-5 | 1.0e-5 | 2.4e-6 | 1.7e-5 |
| 156–215 | 3.5e-5 | 5.5e-5 | 6.3e-6 | 2.3e-4 |
| 295–559 | 3.7e-5 | 1.1e-4 | 5.8e-6 | 1.1e-3 |
**The residual did not drop with s-resolution.** The KW = 2 truncation changed the model, which explains the larger a₁ (missing triads),
but R2 is not smaller either. So s-resolution is probably not the cause. Candidates: η-resolution (NE = 40 fixed; RESID cannot refine NE
because the inflow data are NE-sized, a fixable restriction); the residual's growth with x tracking the Reynolds-stress source Src; or an
evaluation artefact in the demodulated street representation at off-node s. **Open; next: make RESID refine NE (interpolate the inflow/lateral
data), and test a KW = 6 run at ND = 20 with NE = 56.**
