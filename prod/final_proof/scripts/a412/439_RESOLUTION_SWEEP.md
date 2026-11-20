# 439 — resolution sweep at the round-6 coupled state

W side: ND 16/NE 32 -> ND 20/NE 40 (couple on the same gal orbit): overlap unchanged to 3 digits
(x = 95: k0 2.63e-3 -> 2.72e-3, k1 3.74e-3 -> 3.70e-3); g_A moves 6e-5.  ND 24/NE 48 is OOM on 8 GB.
=> the 1e-3 overlap gap is not W's.

gal side, same g (rg6), size 9,p,128,10,G40:10,Z~40:48:

| p | n | Omega | St | C_D |
|---|---|---|---|---|
| 10 | 203819 | 0.3831329 | 0.1219550 | 1.404716 |
| 11 | ~229k | 0.3832042 | 0.1219777 | 1.404802 |
| 12 | 254519 | 0.3832486 | 0.1219918 | 1.404830 |

Differences 7.1e-5, 4.4e-5: ratio ~0.62 per degree — slow.  Geometric extrapolation: Omega ~ 0.38332 (St ~ 0.12202),
i.e. p = 12 is still ~7e-5 off.  p10 vs p12 vorticity: k = 1 differs by a global amplitude +0.6% and phase 4e-3 already
at x = 2 — the near-critical amplitude (A ~ sqrt(Re - Re_c)) amplifies a small operator error; this is not a local wake
error.  gal's p-convergence, not W and not the coupling, is now the limiting error.
Next: per-element spectral-tail indicator (last Legendre coefficients per element and k) to find where p is short,
refine there only (h or p), then re-run the loop and the overlap.
