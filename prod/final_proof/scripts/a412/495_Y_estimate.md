# 495 — float residual estimate for Lg6: Y ≈ 1.6e-3, set by the uniform elements beyond r = 12

## Correction to 494 §1
In the momentum form the elementwise interface terms do vanish, since [∂_n ū] = 0. But the estimator needs Π_h to preserve the divergence-free condition, so it is written in the stream-function pairing v = ∇^⊥φ, ‖v‖_{H¹} = ‖φ‖_{H²}. There the interface term ν[∂_rω](φ − Π_hφ) does appear. It is weighted by (h/πp)^{3/2}, not raw, so it is computable and small where the mesh is fine. The estimator implemented (yest.py) is

  η_K = (h_K/πp)² ‖r_ω‖_{L²(K × period)},  η_Γ = ν (h/πp)^{3/2} ‖[∂_rω]‖_{L²(Γ × period)},  Y ≈ (Σ η²)^{1/2}.

Here r_ω = ∂_tω + u·∇ω − νΔω, evaluated strongly inside elements: 8 Gauss radii per element, 384 θ points (checked against 1024, identical), 44 time points, ∂_r²ω by an in-element finite difference.

## Result (Lg6, r < 46)

| element | ‖r_ω‖ | dominant term size | η_K |
|---|---|---|---|
| [1, 1.54] | 1.4e-3 | 1.8 (wall layer) | 4e-7 |
| [1.54, 2.35] | 5.8e-4 | 0.5 | 4e-7 |
| [2.35, 5.34] | 7e-5 | 0.1–0.2 | 1–2e-7 |
| [5.34, 8.01] | 8.3e-4 | 0.17 | 6.0e-6 |
| [8.01, 12] | 7.1e-3 | 0.25 | 1.15e-4 |
| **[12, 18.77]** | **2.8e-2** | 0.36 (8%) | **1.3e-3** |
| [18.77, 25.5] | 1.5e-2 | 0.35 | 6.8e-4 |
| [25.5, 32.3] | 1.1e-2 | 0.31 | 5.2e-4 |
| [32.3, 39.1] | 7.4e-3 | 0.28 | 3.4e-4 |
| [39.1, 45.9] | 3.1e-3 | 0.24 | 1.5e-4 |

- Node terms η_Γ: ≤ 1.3e-6 for r ≤ 5.34; 2.3e-5 at 8.01; **2.2e-4 at 12**; 0.5–1.4e-4 at 18.8–39.
- **Y (r < 46, radial part) ≈ 1.6e-3.** The target is about 1e-5 (494 §3).

## Reading
- Inside r < 8 the orbit is good: Y contribution ≲ 6e-6.
- From 8 to 46 the strong residual is 3–8% of the advective balance ∂_tω ≈ −u·∇ω. This is the vortex street, with structures of size ~1, carried by degree-10 elements of width 4–6.8. It is not a jump artefact: the interior residual dominates the node terms.
- p-refinement of 2–3 elements (494 §5) does not reach 1e-5. Every element out to r ≈ 46 needs it, which is about 9 elements. The p-gain is also uncertain here because the elements are near the resolution limit, not in the spectral regime.

## Options, honestly ranked
1. **Make the lift carry the street.** The wake beyond r ≈ 12 is mostly the lift ψ_L, built from W, which is resolved in wake coordinates. gal only has to resolve the correction. If the strong residual of base + lift alone is already small in 12–46, then a lift improvement (a better W near x ≈ 12–40, or the W-update round of the loop) shrinks what gal must carry. Check first: evaluate r_ω of base + lift alone. It is a cheap variant of yest.py.
2. **Move the near/far split.** If the certificate's ū beyond r ≈ 12 is the W/mid-zone representation (467) rather than gal, then Y there must be measured for that representation. In that case the gal error beyond 12 only enters through the interface, where it is 2.2e-4 and must still come down.
3. **Bigger machine** for gal alone: h-refine to about 1 on [8, 46], roughly 600k unknowns.
4. More θ/t modes are not the issue: 384 against 1024 θ points gives no change.
