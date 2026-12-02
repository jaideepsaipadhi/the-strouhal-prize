# 714 — Closure mismatch for the current orbit measured: F_A ≤ 3.4e-5. The gluing residual it implies is near the Y budget; iterating it down is blocked here by memory

## The coupling round for R48M176 (couple3.sh, W48_1's recipe)
The current orbit's closure (g48_M176) was g48_sec padded, i.e. taken from W on the **older M = 128 orbit**. So the mismatch had never been
measured for this orbit. One coupling round: W from the current orbit's trace (prep), W (12 outer passes, |dSrc| 1.6e-7), post → g(W),
saved as /tmp/g48_M176_W1.npz.
Recipe note: the first attempt diverged (NaN at outer 0) with couple.py's defaults. W48_1's env is required: HMODE c, HD 1, KW 6, ND/NDL 20,
NE 40, NPIC 8, RELAX 0.4, RHS 42,45,48, SIGN 10, STREET_NK, LU32, X0W/X0P 36, XN 44, XEW 36,42,48,56,64,…,2000.

| | max |g(W) − g| | max |g| | by k |
|---|---|---|---|
| gA (row A data) | **3.4e-5** | 0.167 | k=0: 3.4e-5, ±1: 3.0e-5, ±2: 1.5e-5, ±3: 1.7e-5, ±4: 1.0e-5, ±5: 4.8e-6 … ±10: 1.7e-8 |
| gB (row B data) | **2.6e-5** (k = 0), ≤ 3e-6 (k ≠ 0) | 4.9e-4 | |
Consistent with 527's F_A ≈ 4e-5. The k = 0 entry of gB is a 5% relative mismatch of a small quantity.

## What it implies for Y (713, item 1)
Trace mismatch δψ_m ~ δg_m/(|m| + …): up to ~3e-5 for the lowest m at k = 0, ±1. Smooth gluing over an annulus of width d: the commutator
[Ū·∇Δ, χ] paired in V′ moves two derivatives onto φ, leaving ~ U·‖δψ‖_{H¹(annulus)}/d. With ‖δψ‖_{L²(annulus)} ≈ 3e-5·√(2π·48·d):
d = 4 gives **~1e-4–3e-4**. That is **at or above the budget Y ≲ 1e-4** (712). This is an order-of-magnitude estimate. The actual gluing
residual must be computed, but it says the mismatch matters.

## Driving the mismatch down: re-solve gal with g(W), then W again (Picard on g; 508 used secant/Anderson)
gal_newton with GAL_BC_G = g(W) is **OOM-killed** here: the 'oseen' PC (bm = 1) build peaks at ~6.4 GB against the cgroup limit
(dmesg: memcg OOM at anon-rss 6.3 GB). It fails both with f64 and with f32 (GAL_PC_DTYPE), and also with gmres restart 50 and MALLOC_ARENA_MAX 2.
The original R48M176 solve fitted (rss 3.6 GB steady). Its build peak evidently did not, or ran with more headroom.
Options: (a) PC bm = 0 (0.7 GB modelled; slow convergence per gal_pc notes); (b) a one-step linear update
δx = −J⁻¹(∂F/∂g)δg needs the same PC; (c) a larger-memory machine.

## Status of Y
disc 1.5e-5 (712) + gluing ~1e-4 (estimate, F_A-driven) + W discretization (unknown). **The exterior side is now the binding part of Y**, not
the disc. Next: (1) compute the gluing residual exactly (it needs ψ_ext on the overlap annulus from couple.py's exterior representation
psi = Uy + BS(ω) + H, plus W in the wake strip); (2) try bm = 0 to iterate g.
