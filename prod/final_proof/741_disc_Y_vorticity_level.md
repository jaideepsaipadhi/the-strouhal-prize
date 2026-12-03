# 741 — Disc Y at the vorticity-H⁻¹ level (the level that goes with the vorticity-L² state norm of 740): 4.1e-5, total Y ≈ 7.6e-5

yest48h.py is yest48 with every dual one power weaker: test stream functions in H¹ instead of H², i.e. test velocity in L².
- radial in-band: (h/πp)·‖r_w‖ instead of C(p)(h/2)²‖r_w‖. The constant (h/πp) is the spectral one, not an exact element constant;
- angular tails: weight (r/m) instead of (r/m)²;
- interface: ν(h/πp)^{1/2} instead of ν(h/πp)^{3/2};
- low-m Green dual: ‖∇h‖ = (|h_r|² + m²/r²|h|²)^{1/2} instead of ‖h‖.
Run: round-4 orbit, gAA4, NG = 16, NTH = 1024, KTW, CIEXACT.

| piece | V′ level (719) | **vorticity H⁻¹ level** |
|---|---|---|
| radial (in-band) | 3.12e-6 | **2.63e-5** (+ interfaces: 2.75e-5) |
| m-tail | 3.00e-6 | **1.20e-5** |
| k-tail, |m| ≥ 3 | 8.88e-6 | 2.49e-6 |
| k-tail, |m| ≤ 2 (Green dual) | 1.6e-7 | 8.3e-8 |
| **disc total** | 1.52e-5 | **4.1e-5** |

The radial part dominates. Its largest contributors are the wake elements 24 ≤ r ≤ 39 (η_K 3–6e-6 each), where ‖r_w‖ ~ 3–6e-5: radial
resolution of the shed vortices at p = 10. The m-tail grows 4× because the angular gain is now (r/m) instead of (r/m)². The k-tail shrinks,
because r/m < 1 for its dominant modes.

## Total Y in the vorticity-L² norm
disc 4.1e-5 + gluing ≈ 1.8e-5 + strip 48–150 1.16e-5 + far ≲ 0.5e-5 ≈ **7.6e-5**.
Against 6.6e-5, the budget computed in the old norm, this is 15% over. But that budget (b ≈ 9.4, Z₂ = 47, Z₁ = 0.26) belongs to velocity
L² and has to be recomputed in vorticity L². So this is not yet a verdict.

## Levers if the new budget does not absorb it
- Radial: p 10 → 12 on 20 ≤ r ≤ 40 should cut the wake elements' ‖r_w‖ by the usual spectral factor. That means a new orbit solve on the
  refined basis (gal_newton, 4.6 GB peak), which is feasible here.
- Use the exact first-derivative interpolation constant in place of (h/πp). That is ≈ 0.5–0.7× for p = 10 (to be computed as in 509f).
- Interface jumps: already small (≤ 1.7e-6 each).

## Correction: the radial constant was optimistic
For H¹ test functions the right element constant is the Legendre projection bound ‖φ − Π_pφ‖_{L²(K)} ≤ (h/2)/√((p+1)(p+2))·‖φ′‖.
At p = 10 that is h/23.0, versus the h/31.4 used above. Matching C¹ across nodes, as the Galerkin space requires, costs a little more
(patch constant). Corrected radial: ≈ 2.63e-5·1.37 ≈ **3.6e-5**. Disc ≈ **5.1e-5**, total Y ≈ **8.6e-5** (1.3× the old-norm budget).
The "exact constant" lever is therefore gone. The real lever is radial resolution in the wake band 20 ≤ r ≤ 40: p = 12 should cut ‖r_w‖
there by roughly an order of magnitude if the orbit is resolved, and that needs a new orbit solve.
