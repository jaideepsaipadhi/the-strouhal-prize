# 435 — Coupled loop at higher W resolution (K_W 5, ND 20, NE 40): Ω unchanged to 1e-5; the g residual floor is the gal–W overlap mismatch

Status 2026-11-19. RUN (rounds 17–20, aloop.sh with KW=5 ND=20 NDL=20 NE=40; gal still 12,10,48,10). couple.py now builds sources from the previous W on its own grid
(resolution changes between rounds allowed).

| round | W resolution | Ω | St | C_D | tapered ‖f‖ |
|---|---|---|---|---|---|
| 16 | K3, 16/32 | 0.382691 | 0.121814 | 1.41112 | 5.2e-4 |
| 17 | K5, 20/40 | 0.382687 | 0.121813 | 1.41110 | 4.9e-4 |
| 18 | K5, 20/40 | 0.382681 | 0.121811 | 1.41104 | 1.2e-3 |
| 19 | K5, 20/40 | 0.382698 | 0.121816 | 1.41110 | 1.2e-3 |
| 20 | K5, 20/40 (Anderson γ 4.5) | 0.382629 | 0.121794 | 1.41084 | 1.2e-3 |
- **Ω is insensitive to the W resolution at the 1e-5 level** (rounds 16 → 19). Round 20's −7e-5 is an Anderson overshoot (γ = 4.5) on a stalled residual.
- **The stalled residual (≈ 1.2e-3) sits in g_B at k = 0, |m| ≈ 14–16** and does not respond to gal: it is the mismatch between W's own vorticity in the overlap
  x ∈ [60, 100] (W evolves from the x = 60 inflow by its own discretisation) and gal's, read through the vorticity row at r = 100. It is a discretisation floor of the
  coupled representation, not a loop defect. Also fixed: gA at m = 0 (not a gal row) is now excluded from the Anderson residual.
- Tried: rows from the vorticity trace (ψ_rr, ψ_rrr via ω, ω_r instead of a third derivative of ψ) — changes g_B by ~4e-3 globally (a different, likely more accurate,
  evaluation); not yet looped.
## Next
1. Measure the overlap mismatch directly (gal vs W vorticity on x ∈ [60, 100]) at two gal resolutions; raise gal (E 16, M 64) and W together until it drops below 1e-5.
2. Then loop to convergence with the ω-trace rows and freeze the orbit for the residual estimator.
