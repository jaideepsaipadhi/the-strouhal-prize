# 438 — the k = 1 oscillation was gal's radial resolution; loop now converges

W's street is already a free complex envelope (full linearised NS per harmonic, carrier e^{ik Phi} only), and KW = 5
gives the identical overlap as KW = 3: the 437 k = 1 mismatch was NOT W's model.  gal's last two geometric elements
were [46, 68], [68, 100] at p = 10 — about 2 street wavelengths (lambda ~ 15) per element.  Graded mesh
9,10,128,10,G40:10,Z~40:48 (width-10 elements beyond r = 40, n = 203819, ~20 min/solve): k = 1 best-fit phase error
dropped from +-0.12 rad (oscillating in x) to < 0.005 rad.

Loop (rloop.sh, theta 0.3, m 3, no taper), seeded from the M = 128 round-6 orbit:

| round | |f| | Omega | St | C_D |
|---|---|---|---|---|
| 1 | 5.1e-3 | 0.382968 | 0.121903 | 1.40450 |
| 2 | 2.6e-3 | 0.383059 | 0.121931 | 1.40460 |
| 3 | 1.9e-3 | 0.383155 | 0.121962 | 1.40472 |
| 4 | 6.3e-4 | 0.383133 | 0.121955 | 1.40472 |
| 5 | 1.1e-4 | 0.383133 | 0.121955 | 1.40472 |
| 6 | 4.1e-5 | 0.383133 | 0.121955 | 1.40472 |
| 7 | 2.4e-5 | (gal not run) | | |

Overlap after round 6 (rel max |om_gal - om_W|, x = 65 / 75 / 85 / 95):
k = 0: 1.2e-3 / 8.9e-4 / 1.4e-3 / 2.6e-3;  k = 1: 1.3e-3 / 2.5e-3 / 2.6e-3 / 3.7e-3;  k = 2: 1.2e-2 / 2.5e-2 / 3.4e-2 / 4.4e-2.
(Before 436: up to 22% / 20% / >100%.)  Still grows toward r = 100; next is a resolution sweep (gal p 12 / M 160 vs W ND)
to see which side owns the last 1e-3 before freezing.

Orbit moved: Omega 0.38269 (M48) -> 0.38282 (M128) -> 0.383133 (M128 graded); St 0.12181 -> 0.121955; C_D 1.4111 -> 1.40472.
Saved: data/re50/coupled_rg6_{orbit,g_used}.npz, coupled_r7_{w,g}.npz.
