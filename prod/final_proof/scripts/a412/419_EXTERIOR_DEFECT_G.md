# 419 — S3 step 1: the whole domain-truncation error is a small boundary defect g; supplying g at r = 100 recovers the large-domain orbit

Status 2026-11-18. RUN. Code: `gal/gal_bc.py` new opt-in hook `GAL_BC_G=<npz>` (outer rows A(T) = g_A, B(T) = g_B instead of 0; default off, nothing else changes;
the Jacobian/PC are untouched because g is a constant). `a412/mk_g.py` evaluates g := (A, B)(T_true) — the uniform-Oseen closure rows at r₀ = 100 applied to the traces
of a larger-domain orbit at r = 100.

## Idea
The uniform-Oseen closure rows A, B are exact for an exterior that solves the linear Oseen problem. The true exterior differs only by its nonlinear sources (wake + street
vorticity beyond r₀). So the true traces satisfy A(T) = g_A, B(T) = g_B with g the closure applied to the exterior-source response. With g, the r ≤ 100 problem is exact
(no truncation): **domain = R₀ holds once g is known.**

## Size of g (from the R180 orbit at r = 100)
max_m |g_A| per k = 0.118, 0.105, 3.2e-3, 1.4e-4, 3e-6, 0 (k ≥ 5); |g_B| ≤ 5.4e-4. **Only k ≤ 4 carry anything**; g is a few hundred complex numbers.

## Test (R = 100, 12,10,48,10, Newton from the plain R = 100 orbit)
| outer rows | Ω | C_D | source orbit's own Ω |
|---|---|---|---|
| uniform-Oseen (g = 0), 409 | 0.372023 | 1.39686 | — |
| g from R180 orbit | **0.390991** | 1.44399 | 0.391627 (R180) |
| g from R140 orbit | **0.390049** | 1.43569 | 0.388973 (R140) |
- The 4.5 % truncation error drops to ≤ 2.8e-3, and the two corrected R = 100 orbits agree with each other to 2.4e-3 (the source orbits differ by 6.8e-3).
- Remaining mismatch: g is frozen at the source orbit's Ω (rows depend on kΩ), and the source orbits carry their own errors (414). A self-consistent g (recomputed from
  the R = 100 solution's own exterior) removes the first.

## Consequence for S3
S3 reduces to **computing g from W** — no Schwarz overlap with gal is needed:
- g = closure rows applied to the Oseen response of the exterior nonlinear source σ = −(u·∇ω − linear Oseen part) on r > 100. σ is supported in the wake (W region) and is
  what W computes. Representation: g_{k,m} = ∫∫_{r>100} 𝒦_{k,m}(x, y) σ_k(x, y) dx dy, with 𝒦 = the closure rows of the time-harmonic (frequency kΩ) Oseen response to a point
  vortex source — built from the repo's Oseenlet kernels (kern314 / cert_oseenlet), only for |k| ≤ 4.
- Coupled loop: gal(r ≤ 100, g) → trace at x = 100 (W inflow) → W (mean + street, 417) → σ → g → … Expect fast contraction (g's dependence on the interior is weak: 409/410).
- Proof side: Theorem A bounds exactly these exterior sources, so the certified quantity is |g_computed − g_true| — a few hundred numbers, not a field.
Next: build 𝒦 (k ≤ 4) and the σ quadrature on W's grid; check g(W from R180 inflow) against the 419 table's g from the R180 orbit.
