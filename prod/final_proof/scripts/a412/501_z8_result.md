# 501 — Z~8:48 orbit: |R| = 2.9e-6; Y (r < 30) ≈ 4.7e-5, now set by the zone tail

## Solve
Size 6,10,128,10,G8:2:24:3:48:4,Z~8:48: n = 676k, f32 out-of-core block-LU PC, RSS ≈ 6.25 GB.
- |R| went 0.465 → 4.1e-2 → 2.7e-4 → **2.9e-6** (it 3).
- Ω = 0.38313317.

Two fixes on the way:
- **Eisenstat–Walker floor** (`GAL_ETA_FLOOR=1e-2`, gal_newton.py). Without it, the forcing term dropped to 4e-5 and GMRES ran more than 30 min per step.
- **GMRES restart 150** (`--gmres-restart`). Restart 40 stagnated at 2.6e-2.

## Estimate on r < 30 (501_yest_Lz10_ck3.txt; NTH 1024, NTT 64, NG 6)

| part | value |
|---|---|
| in-band radial (Galerkin orthogonality, (h/πp)² weight) | **6.6e-6**; largest node term 3.6e-7 |
| angular tail, \|m\| > M_e (now only r < 8 with M_e = 48) | **4.0e-5** |
| time tail, \|k\| > 10 | 5.6e-6 |
| total, r < 30 | ≈ 4.7e-5 |

The Lz9 run gave about 2e-5 more from r > 30.

## Reading
- The in-band (resolution) error is solved. 6.6e-6 on r < 30 is 250× below Lg6.
- What remains is **the zone cut itself**, |m| > 48 inside r < 8. Next is either M_in = 64–96 with r_d = 8, or no zone at all. Both are memory questions for the block-LU PC, and the zone layout (n_m by m) already makes the cost explicit.
- The time tail of 5.6e-6 says K = 10 is fine. It is weighted 1, which is not rigorous (500 §4).
