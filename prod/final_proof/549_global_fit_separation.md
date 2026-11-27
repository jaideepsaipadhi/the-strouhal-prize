# 549 — Probing separation works away from the body after a learned global fit: 0.5–1.2% for r ≳ 15, 3–6% at r ≈ 3. Plan: hybrid, near-body columns run individually.

## The global part of a single column's one-step response is low-rank per m (wall4.py)
- Training set: 16 far ω-bumps (r ∈ 2.5–44), single runs over Δt = 0.1 (integ7c, H = 0.1, M4K4). For each, the vorticity outside its footprint (+0.3)
  is the "global part".
- Per m, singular values over the 16 responses:

| m | σ₁ | σ₂ | σ₃ | σ₄ | σ₅ |
|---|---|---|---|---|---|
| 0 | 2.0 | 7.7e-3 | 2.6e-3 | 1.3e-3 | 5.0e-4 |
| 1 | 0.20 | 0.090 | 0.010 | 6.2e-3 | 1.2e-3 |
| 2 | 0.053 | 0.038 | 6.8e-3 | 4.4e-3 | 1.0e-3 |
| 5 | 9.5e-3 | 4.8e-3 | 1.3e-3 | 8.1e-4 | 5.1e-4 |
| 10 | 2.6e-3 | 1.2e-3 | 6.7e-4 | 3.6e-4 | 3.1e-4 |
| ≥ 20 | ≤ 7e-4 (floor) | | | | |

**Rank ≤ 4 per m, significant only for m ≤ 12:** 100 real basis fields in all. This is the dynamic wall layer plus the m ≤ 2 outer-boundary distortion of 548.

## Separation with the global fit
For each colour probe, fit the 100 global fields by least squares on the data outside the union of the colour's footprints, subtract, then mask each
member's footprint. Members were held out of training.

| colour | column | r | single content outside its footprint (after fit) | **separation error** |
|---|---|---|---|---|
| 0 | 171 | 3.6 | 1.2e-2 | 3.2e-2 |
| 0 | 855 | 17.6 | 7.0e-3 | **8.9e-3** |
| 0 | 1442 | 43.9 | 9.9e-3 | **5.5e-3** |
| 7 | 132 | 3.0 | 1.1e-2 | 6.4e-2 |
| 7 | 833 | 16.9 | 6.4e-3 | **1.2e-2** |
| 7 | 1423 | 43.0 | 8.0e-3 | **9.6e-3** |

That is a drop from 87–92% (548) to about 1% away from the body. Near the body (r ≈ 3) it is 3–6%: footprints are wide in θ there, and the global
fields were learned from far bumps.

## Plan: hybrid
- **Near-body columns individually.** r ≤ 4 holds 191 columns (r ≤ 3: 132; r ≤ 5: 261). Half-period runs: 191 × 0.5 ≈ 95 period-equivalents
  ≈ **75 min** at 47 s.
- **The rest probed:** about 61 colours, ≈ 31 period-equivalents ≈ **24 min**.
- **Total ≈ 1.7 h float.**
- The 1% separation error enters Z₁ as an explicit term: ‖A_N‖·ε_sep ≈ 17·0.01 ≈ 0.17. That is too large against the 0.12–0.35 Z₁ budget (534).
  Either tighten it to ≲ 2e-3 or use a contraction-based bound that does not multiply by ‖A_N‖.

## Next: tightening ε_sep
1. The floor (single content outside its footprint ≈ 6–10e-3 after fit) is the same order as the separation error. Most of it is genuine leakage
   beyond footprint + 0.3. Enlarge the footprint (6√(νΔt) is already used; add the 2√(νΔt) margin), at the cost of more colours.
2. Train the global basis on a mix of far and mid bumps, and allow 6 per m for m ≤ 3.
3. Use shorter segments (Δt = 0.05). Leakage scales with Δt, and the colour count stays about the same (footprint floor h).
