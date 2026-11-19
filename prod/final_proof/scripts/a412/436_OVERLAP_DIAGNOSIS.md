# 436 — overlap mismatch: it is gal's angular truncation

overlap.py / wcmp.py, orbit cpg20, W from x0 = 60 (cpT) and x0 = 40 (q3, gal seeded at R = 60).

| x | rel |om_gal - om_W| k=0 / k=1 (W60) | (W40) | |W40 - W60| |
|---|---|---|---|
| 65 | 1.3% / 8% | 3.7% / 12% | 2.7% / 6.8% |
| 75 | 5.7 / 9.9 | 9.1 / 14 | 3.5 / 6.2 |
| 85 | 12 / 10 | 15 / 16 | 3.5 / 6.0 |
| 95 | 22 / 20 | 25 / 18 | 3.3 / 6.1 |

The two W runs agree with each other to a flat 3% / 6%; both depart from gal by an amount that grows toward r = 100.
Angular Fourier content of W's vorticity on the circle r = x beyond gal's M = 48:
r = 65: 2.8% (k=0), 1.8% (k=1); r = 95: 24% / 8.4%. Beyond |m| = 150: <= 0.06%.
The wake's angular width is sigma_theta ~ sqrt(nu x)/x = 0.2/sqrt(x); gal's polar Fourier basis at M = 48 cannot hold it
near r = 100, and the g taper (|m| <= 32..40) cuts more. This is the residual floor and the overlap mismatch.

R = 30 test: W at x0 = 15 diverges (street NaN, singular LU) — the parabolic street model is not usable that close in.
Fixes: gal angular M ~ 160-200 (tail 1e-4..1e-5), drop the g taper; or a wake-aligned angular map in gal.
The flat 3-6% W40/W60 gap is inflow memory in W, to be removed once gal and W are consistent.
