# 362 — angular resolution of the far wake (def350, R300, M=128)

## Measurement (synthetic, calibrated)
Wake deficit f(θ)=exp(-θ²/2s²), s=√(2ν/r), ν=2/65 (s=0.0157 at r=250, 0.0143 at r=300).
Band-edge residual = ‖P_{M<|m|≤2M}(f_M·∂θf_M/r)‖/‖f_M ∂θ f_M/r‖ (f_M = truncation to |m|≤M,
FFT N=8192). Spectral log-slope at m=128: 128 s² = 0.026–0.031/mode — matches the observed
"~0.025/mode", so the Gaussian model has the right width.

| r | s | M=128 | 192 | 256 | 320 | 384 |
|---|---|---|---|---|---|---|
| 50 | .035 | 1.2e-2 | 2.6e-5 | 4e-9 | – | – |
| 150 | .020 | 2.5e-1 | 4.0e-2 | 2.4e-3 | 6.1e-5 | 6.5e-7 |
| 250 | .0157 | 4.1e-1 | 1.6e-1 | 3.2e-2 | 3.7e-3 | 2.5e-4 |
| 300 | .0143 | 4.6e-1 | 2.1e-1 | 6.0e-2 | 1.0e-2 | 1.1e-3 |

Calibration: true defect 2e-2 at r=250 (M=128) → 1e-5 needs a reduction of 5e-4 relative
to the M=128 value: **M ≈ 385–400 at r=250, ≈ 430 at r=300**; ≈ 192 suffices for r ≤ 50–80
(1e-4·2e-3 ≈ 2e-7). Super-Gaussian decay: rule of thumb M_req(r) ≈ 400·√(r/250).

## Options
**(C) brute M.** Oseen PC memory is linear in nm=2M+1 at fixed bm (LU, assembly); Woodbury rank is
2M+2 for M<350 (∝M², bad at M=256) and 87 (exact DtN) for M≥350. gal_pc model, 23,14,M,8:
total 17.9/41.0/48.1 GB at M=128/256/384 (×2.3, ×2.7). Scaled to the n=840841 case (lu 26.4 GB, total≈35 GB):
M=256 ≈ 79 GB (≈63 if the exact-DtN rank-87 Woodbury is forced), M=384–400 ≈ 93–97 GB f64,
≈ 62 GB with f32 LU; per-worker 6.7→~20 GB. **Does not fit 66 GB with >1 worker; M=400 f32 is
at the edge with 1 worker.** Time per residual/apply ∝ M log M ≈ 3.3× (M=400), LU refresh ≈ 3×.

**(A) mapped angle θ=2atan(ε tan(φ/2)).** ε≈1/3 gives the M=384 resolution at θ=0 with M=128
(cost ×1), but: ∂θ=(1/g')∂φ has Fourier coefficients ~((1-ε)/(1+ε))^|m| = 2^-|m| → linear operator
couples ~35 modes (1e-10): per-m Oseen blocks lost, bm=1 PC becomes an approximation (GMRES count
up, unmeasured); exact DtN (diagonal in θ-modes) becomes a dense 257² conjugation per k (cheap
in memory, but every certified DtN/closure bound must be re-derived through the map); ε is
r-independent, so θ=π and the near-body separated region (|θ|~2 rad) are coarsened (up to 1/ε = 3× at θ=π) at every r, including the near body.
Large rework of gal_bc/dd_bounds/defect_dd. Not recommended.

**(B) radial domain decomposition, M_in in r≤r_d, M_out in r_d≤r≤300.** Keeps Fourier in each
piece ⇒ per-m Oseen PC, exact per-m DtN at r=300 and the certification structure all survive;
interface rows are m-diagonal (C¹ match for |m|≤M_in; for M_in<|m|≤M_out the outer modes are
free/natural at r_d, their size at r_d is the inner truncation tail, already in the defect budget).
Choose M_in=192, r_d≈60–80, M_out=400. Cost ≈ (M_in/128)·f_in + (M_out/128)·f_out where f = share
of radial dofs; with f_out≈0.3 (log-graded radial mesh, check nj split): ≈1.05+0.94 ≈ **2.0× M=128 memory
(≈55–70 GB f64, ≈40–45 GB f32)**. Development: new basis-assembly for piecewise-M (index maps in
gal_fourier/gal_pc _pack_maps), interface rows, products per subdomain (3/2 padding per M).
Refinement: 3 rings (192 / 300 / 430) further trims cost toward ~1.7×.

**(D) wake-aligned Cartesian/parabolic patch.** Resolves the wake cheaply (wake is smooth in x,
Gaussian in y with width √(νx): ~30 Chebyshev pts/width) but it is an overset architecture —
non-matching interpolation, no per-m DtN compatibility, new certification of overlap transfer.
This is the rectangle/overset route already judged unnecessary in the DtN work. Not recommended.

## Recommendation
**(B)** with M_in=192 (r≤~70), M_out=400 (r≤300), f32 Oseen LU: ≈2× current memory, fits 66 GB,
preserves per-m PC / exact DtN / certification. Interim quick test: **(C) at M=256, f32, forced
rank-87 Woodbury** (~45 GB) brings r≤150 to <1e-5-ish and r=250 to ~1.5e-3 (×0.08) — useful to
confirm the band-edge model before building B. Check nj split by radius first (f_out drives B's cost).
