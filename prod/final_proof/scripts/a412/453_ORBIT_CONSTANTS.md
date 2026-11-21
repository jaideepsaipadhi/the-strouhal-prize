# 453 — orbit constants for the monodromy glue (sampled; 16 phases; gal + lift, converged orbit Lg6)

Annulus Poincare (mean-free Neumann, [2,6]): lowest nonzero eigenvalues m=0: 0.669, m=1: 0.0660, m=2: 0.239
=> C_P = 1/sqrt(0.0660) = 3.89 (the m = 1 mode binds; 451's 1.3 was the radial-only value — wrong by 3x).
Sampled sups (floating point, dense grids; rigorous version needs a Lipschitz/interval pass):
| region | sup|grad U| | sup|U| | sup|grad Om| |
| annulus 2 <= r <= 6 | 1.19 | 1.19 | 2.33 |
| wake |eta|<=6, x 6-20 | 0.60 | 1.11 | 0.67 |
| wake x 20-50 | 0.25 | 1.08 | 0.23 |
| wake x 50-97 | 0.11 | 1.05 | 0.058 |
| 6 <= r <= 97 (all) | 0.54 | 1.08 | 0.42 |
(points beyond r = 100 excluded: gal is undefined there — first pass picked up garbage 1358 from them.)

Effect on the slow-block estimate (451):
- With the Helmholtz bound |grad p| <= U_inf |grad v| + G |v| the annulus glue has first-order coefficient
  |chi'| C_P U_inf = 1.16 -> Young potential 1.16^2/(4 nu) = 8.4 -> Weyl ~2000 modes.  Too costly.
- Sharper pressure: div U = div v = 0 gives Lap p = -2 d_j(v_i d_i U_j) -> |grad p| <= 2 |v . grad U| + (wall Neumann part,
  O(nu)) => no first-order term; annulus potential |chi'|(2 C_P G_A + U_inf) = 2.6 -> Weyl ~520.
- Mid-field wake strip (nu xi^3 > |grad Om|): xi = 2.6 / 1.8 / 1.1 on the three x-bands -> 62 + 111 + 98 = ~270.
- Near-field strain ~35.  TOTAL slow block ~830 (energy-worst-case), vs ~5-10 directions above 1 numerically.
Open: the wall part of the pressure (Neumann data nu curl curl v . n) needs its own bound; rigorous sups.
