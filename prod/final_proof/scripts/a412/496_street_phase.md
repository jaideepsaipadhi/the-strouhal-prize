# 496 — why Y is large in 8 < r < 46, analytically: the street phase, not the envelope

## Residual by time harmonic (element [12, 18.77], yest.py KSPEC)
Each entry is ‖residual_k‖ / ‖ω_k‖ on the circle:

| r | k = 0 | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|
| 12.5 | 0.8% | 3.3% | 8% | 25% | 56% | 110% |
| 14.2 | 1.1% | 2.0% | 6% | 25% | 60% | 87% |
| 16.5 | 1.7% | 1.5% | 3% | 11% | 74% | 79% |
| 18.3 | 0.8% | 0.7% | 3% | 14% | 71% | 75% |

Harmonics k ≥ 4 are essentially unresolved. Their absolute residual (1–4e-3) is as large as that of k = 0–2, because ν, the area and the coupling do not shrink with k.

## Explanation
Harmonic k of the street behaves like A_k(x, y) e^{ik(Ωt − κx)}, with κ ≈ Ω/U_c ≈ 0.44 (wavelength ≈ 14 for k = 1, ≈ 14/k in general). The envelope A_k varies slowly, on the scale of street growth and decay (~10). A degree-p polynomial on an element of width h approximates e^{ikκr} to about (e·kκh / (2(p+1)))^{p+1}. For p = 10:

| h | k = 1 | 2 | 3 | 4 |
|---|---|---|---|---|
| 4.0 (element [8, 12]) | 5e-8 | 9e-5 | 8e-3 | 0.2 |
| 6.77 (uniform, r > 12) | 1e-5 | 3e-2 | ~1 | ~1 |

This matches the measured pattern. The orbit is not under-resolved in its *envelope*; it is under-resolved in the *phase* e^{ikκx}, and only for k ≥ 2–3.

## Consequence: factor the phase out instead of refining
If harmonic k on an element is represented as e^{ikκ(r − a_e)} × polynomial, the polynomial only carries A_k. A_k is resolved at the current h, p. gal already has this: the v90 `X` enrichment (ENRICH_SPEC.md, "street sign" Re κ < 0), with bubbles W_{k,e,n} = e^{iκ_k(r − a_e)} B_n(ξ) per k. Its precedent (323) took the street k = 1 error from 1.5e-3 to 1e-12. Lg6 does not use it.

Expected gain: the k ≥ 2 rows drop to envelope accuracy, so Y falls from about 1.6e-3 to the k = 0, 1 level, roughly (0.8–3%) × ‖ω‖ × (h/πp)². That is about 2–3e-4 from the same elements. Removing what remains needs a little p on [8, 19] for k = 0, 1 (494 §5).

## Obstacles (practical, not mathematical)
1. **Memory.** n_enr = Σ(p_e − 5) = 5 per enriched element, × (2M+1)(2K+1) per radial slot. Enriching the 6 elements on [8, 46] adds about 20% to n. The run at 293k was OOM-killed on this 7.6 GB box.
2. **ZONE_SPEC v1 forbids X together with Z.** The Z~40:48 zone, which caps |m| ≤ 48 inside r < 39 to save memory, would have to go. That raises n further. The zone cut is also a residual source in its own right: in r < 39 the |m| = 49–128 residual band is as large as the |m| ≤ 48 band, and it lies outside gal's test space.
3. κ_k should be fitted from the orbit, as the local phase gradient of harmonic k along the centreline, rather than taken as k·κ₁. A mismatch only costs envelope resolution, so the fit need not be accurate.

## Bottom line
The analytic diagnosis turns "refine everything out to r = 46 (about 600k unknowns)" into "factor the street phase, with the tool already in gal". But the run still needs more memory than this box has, about 12–16 GB, because zone and enrichment cannot be combined. Lifting the Z/X incompatibility is a code item (ZONE_SPEC v1 §, "not supported"), not a mathematical one.
