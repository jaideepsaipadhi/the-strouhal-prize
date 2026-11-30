# 656 — Strip truncation: the coupled model's exterior captures only ~40% of the k=1 far-field amplification

cert.py estimates (power iteration, no certificate), k=1, PH+WB, box from x = 60, dx=2, dy=0.75, sponge in the last 60:
| box end X1 | ‖𝓛₁⁻¹‖ (W-L²) | per period (/16.4) |
|---|---|---|
| 200 (= couple_abc's X1) | 66.8 | 4.1 |
| 400 | 112.2 | 6.8 |
| 1000 | 159.9 (certified 160.5) | 9.8 |
| continuum (646) | ≲ 215 | ≲ 13 |

The k=1 long-wave amplification builds over x ~ 1/ε₁ = 170 and beyond. A strip ending at 200 with a sponge/conveyor
sees ~40% of it. So **b measured on couple_abc (block-Krylov ≈ 9 at k=15) does not contain the full exterior**:
the far-field part alone is ≈ 10 (discrete) to ≈ 13 (continuum-rigorous) per period, which is at or above the
measured b.

Expected true b ≈ max(disc ≈ 9–11, exterior ≈ 10–13) + coupling ≈ 13–17. 621's table: margin 6.4× at b=15,
3.1× at b=20, 1.3× at 25. **Closes, but this is the binding number and must be measured jointly.**

## Next (in order of cost)
1. Run couple_abc with X1 = 1000 (strip 4×–5× longer, h = 0.25 → consider h = 0.5 beyond x = 200) and redo the
   block-Krylov b. Direct measurement of the joint b, conveyor off.
2. Or, cheaper: keep X1 = 200 and attach the far-field operator beyond 200 as a frequency-domain outflow map per
   harmonic (inflow at x = 200 → returned Biot–Savart velocity on the strip), certified from 638's machinery.
   This is the interface item, now at x = 200, where |∇Ω_W| is ~10× smaller than at 40–60.
