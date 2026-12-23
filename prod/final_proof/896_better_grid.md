# 896 — New grid: residual 1.75e-5 → 1.6e-6; the response estimate of 895 is confirmed within about 15 %

Floating point, frozen closure (no Γ). "Residual" = Stokes-dual L² norm on a finer gal space (p 11, M 272), trace rows excluded.

| grid | cells inside r<8 | outer cell width | M | angular basis (m₀,n,s), r<24 / r>24 | residual |
|---|---|---|---|---|---|
| g1 (894) | 6 | 2, then 3 from r=24 | 176 | full gal, then (16,40,1.2) updates | 1.75e-5 |
| g2 | 8 | 2 | 208 | (16,40,1.2) / (24,44,1.6) | 1.32e-5 * |
| g3 | 10 | 2 | 240 | (16,40,1.2) / (24,64,1.6) | 1.33e-5 *, 2.27e-5 clean |
| **g4** | 10 | 2 | 240 | **(16,56,1.2) / (16,72,1.2)** | **1.64e-6** |

\* contaminated, see §2. g4: Ω = 0.383157789, ‖P F‖_{H²} = 8e-8 (Newton stopped after one step; well below the residual above). Stored: data/session_894/orbit_g4_K16.npz, environment scripts/a894/env_g4.sh.

## 1. What fixed what
- Wall cells 6 → 10: 1.0e-5 → 5.8e-7.
- Width 2 beyond r = 24: mid modes there 2e-6 → about 1e-7.
- Angular basis: the number of wake functions at the narrow scale s = 1.2 decides. Widening to s = 1.6 was a mistake: representation loss 5e-4 against about 5e-6 for (16,72,1.2) at r = 25–31 (`wtest2.py`, tested against the full-angular g1 orbit).

## 2. Process bug found and fixed
Newton updates lie in the reduced angular space. The part of the starting guess outside that space was carried along unchanged. Symptom: the residual in modes 176–191 was 1.1e-5 on three different grids, the old cutoff of g1. `newton.py` now projects the starting guess first. **Consequence for 894:** its K = 26 orbit also contains such a frozen part, inherited from the full-angular solve. This mattered little there, but its small ‖P F‖ measured only the reduced equations.

## 3. Check of the 895 estimate
Distance g1 → g4 in H²: **5.8e-4**. The one-cycle estimate in 895 was 6.7e-4. Amplification 5.8e-4 / 1.75e-5 ≈ 33. (Comparisons against contaminated grids, 3.1e-4, were too small.)

## 4. Budget
Y_grid(g4) ≈ 33 × 1.64e-6 ≈ **5e-5**, by scaling and not measured. Allowed: 7.6e-5/C_B. So the grid part fits only if C_B ≲ 1.4, with nothing left over for the join. The largest remaining pieces are the wall cell (5.8e-7) and the last cell r = 46–48 (≈ 1.4e-6). The last cell is likely tied to the closure data g, which is zero beyond |m| = 128.

## 5. Speed
Each probe column only needs the radii where its basis function lives: 25× faster, identical output in the six columns tested (`probe2.py`). Probe, factor and one Newton step take about 45 minutes on 2 CPUs (`pipe.sh`).

## Not redone on g4
Z₀ and ‖𝒜‖ (894 values are for g1).

## Next
C_B with a norm that includes ∂_t; then the coupling round with δg_A, δg_B recorded separately and g supplied to |m| = 240; then Γ.
