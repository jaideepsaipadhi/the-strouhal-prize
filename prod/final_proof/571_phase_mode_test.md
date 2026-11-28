# 571 — Phase-mode test of the RO=60 period map: the old closure fails it near the body (47% defect on r<10); circ passes to 4%

Exact test: for the linearization about the orbit, v = ∂_t x̄(0) satisfies Φ_T v = v.
- v is built from the R60_4 orbit coefficients (phasemode.py; this orbit is identified by match.py and Ω, and it reproduces the arnv60 export bit-for-bit).
- v is projected onto the arnv60 perturbation basis with a velocity least-squares fit. The residual is 9e-15, so v lies in the space.
- One period is run with integ6c (old: free m=0 circulation, ψ(RO)=0 for m≥1) and with integ9c in circ mode (Kelvin for m=0, ψ(RO)=0 for m≥1). Run with ptest.py.

| region | old ‖Φv−v‖/‖v‖ | circ |
|---|---|---|
| r<10 | **0.47** | **0.039** |
| r<20 | 0.26 | 0.021 |
| r<30 | 0.18 | 0.016 |
| r<40 | 0.16 | 0.018 |
| r<50 | 0.14 | 0.033 |
| whole disc, G-norm | 0.28 | 0.25 |

The whole-disc defect is 97% concentrated at 40<r<60, i.e. at the outer cut, spread over m≈1–30.

## Consequences
1. **The old period map (all Arnoldi, μ_a, b, Z₁, Γ numbers of 528–552) is invalid near the body.** It misses its own exact eigenvector by 47% on r<10. The free-circulation m=0 drift (566) wrecks the near-body response over a full period. Its 0.998 complex pair is not the phase mode.
2. With circ, the near-body period map is right to 2–4%. What error remains sits at the cut: wake vorticity crossing RO against the wall condition for m≥1 and Γ=0 for m=0. The spurious μ=1.11 of 570 is very likely this cut layer, a boundary mode localized at 40<r<60.
3. So the physics inside is fine. Everything now hinges on the outer cut over a full period. The remedy is still the coupled exterior (Γ(RO) = −Γ_out, the induced field, m≥1 vorticity carried out), i.e. the disc+strip period map.
4. A cheaper check is possible: deflate or diagnose the μ=1.11 Arnoldi vector by its radial support. If it lives at the cut, then the circ spectrum restricted to interior-dominated modes is usable as an estimate (not a proof).
