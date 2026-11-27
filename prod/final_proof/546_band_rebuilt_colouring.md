# 546 — Band rebuilt with envelope spacing (545) and greedy-coloured: 1529 functions, 61–76 colours

## Band (band2.py, ENV=/tmp/wenv.npy, ρ₀ = 0.25, cov = 0.9)
- The bump spacing uses κ = √(2w_env/ν), with w_env the cell maximum (545). The form q keeps the point value.
- 64 radial knots: wall spacing 0.26, then 0.26, 0.26, 0.30, 0.43, 0.51, …; far wake about 0.9.
- **Dimension: 1529.** The 545 estimate was ≈ 1310. The excess is from the separable radial grid: the radial spacing uses the max over θ.

## Colouring
- Conflict graph: two bumps conflict if their enlarged footprints overlap. The footprint radius is max(radial half-width, 3σ·r) + ρ_f, with
  ρ_f = 6√(νΔt) + |U|Δt (|U| ≤ 1), which gives a heat tail ≤ e^{−9} (541).
- Greedy colouring, highest degree first:

| Δt | ρ_f | colours | max degree |
|---|---|---|---|
| 0.10 | 0.48 | **61** | 141 |
| 0.25 | 0.85 | 76 | 215 |

So period-equivalents ≈ n_c/2 ≈ 31–38 for the half-period map (541). At 47 s per period (543, H = 0.2, M4K4) that is **≈ 25–30 min in
floating point and ≈ 1 h validated**, consistent with 543.

## Next: the probe stepper, integ7c
1. Input: the band coefficient vectors, grouped by colour, as one probe vector per colour.
2. A segment of length Δt = 0.1 with the M4K4 step (H = 0.1 or 0.05 inside the segment). Output the probe states.
3. Moment bookkeeping: the multipole moments of each probe at the segment start, for the first-order far-BS subtraction (542). The kernel
   moments are precomputed from the band basis.
4. Separation: for each column i, restrict the probe output to i's footprint (spatial mask in physical space) and project back onto band ⊕ buffer.
5. Driver: for the segments j = 1…(T/2)/Δt, assemble Φ_j column blocks into a dense 1529 × (1529 + buffer) matrix.

The same-colour columns' first-order far-BS responses are subtracted before step 4.
