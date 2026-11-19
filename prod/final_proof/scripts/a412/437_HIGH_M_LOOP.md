# 437 — zoned high-M gal (M = 128 for r > 40, M = 48 inside) + untapered loop

Size 12,10,128,10,Z~40:48 (existing ZONE feature); gal solve ~15-20 min.  hloop.sh (aloop on this size), TAP=200 (no taper), theta 0.3, m 3.

| round | loop |f| | Omega | St | C_D |
|---|---|---|---|---|
| 1 | 3.2e-2 | 0.382466 | 0.121743 | 1.40568 |
| 2 | 2.8e-2 | 0.382676 | 0.121809 | 1.40481 |
| 3 | 1.1e-2 | 0.382885 | 0.121876 | 1.40432 |
| 4 | 1.3e-3 | 0.382785 | 0.121844 | 1.40421 |
| 5 | 6.5e-4 | 0.382821 | 0.121856 | 1.40423 |
| 6 | 5.2e-4 | 0.382818 | 0.121855 | 1.40422 |

Below the old 1.2e-3 floor and still falling.  Omega moved 1.3e-4 from the M = 48 value (0.38269), C_D 0.5% (1.4111 -> 1.4042):
the M = 48 orbit was wrong in the 4th digit, as 436 predicted.

Overlap after round 6 (gal vs W vorticity, x = 65..95): k = 0 now 0.5-1.7% (was 1-22%).
k = 1 still 8-12%, but a single complex scalar fits it to 1-2.6%: shapes agree, W's shedding amplitude/phase
oscillates against gal's (|c| 0.91-1.04, arg -0.07..+0.12 rad, non-monotone in x).  k = 2 disagrees in shape (30-44%).
So the remaining overlap error is W's street model (slaved phase e^{ik Phi}, convection-speed law, triad forcing of k = 2),
not gal.  Next: replace the slaved phase by a free complex envelope (or march k = 1, 2 as full parabolised harmonics) and
re-measure; then continue the loop.
