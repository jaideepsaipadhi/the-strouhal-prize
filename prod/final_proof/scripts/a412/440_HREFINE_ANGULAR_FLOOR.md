# 440 — h-refinement where the tails say; the overlap floor is angular truncation at M = 128

ptail.py (Legendre tail of psi_{k,m} per element): on 9,10,128,10,G40:10 the hotspot is the geometric element
[26.6, 40] (k = 2 tail 5.4e-5), then [11.8, 26.6].  Mesh 6,10,128,10,G12:7,Z~40:48 (width 6.8 from r = 12,
n = 276715, ~40 min/solve, ~6 of 7 GB): max tail 1.6e-6 (x35 better).

Coupled loop on it (sloop.sh; W ND 20/NE 40):

| round | |f| | Omega | St | C_D |
|---|---|---|---|---|
| 0 (old g) | - | 0.3833265 | 0.1220166 | 1.405015 |
| 1 | 2.3e-3 | 0.3832518 | 0.1219929 | 1.404939 |
| 2 | 1.1e-3 | 0.3831827 | 0.1219709 | 1.404853 |
| 3 | 4.5e-4 | 0.3831655 | 0.1219654 | 1.404821 |
| 4 | 2.8e-4 | 0.3831587 | 0.1219632 | 1.404790 |
| 5 | 1.8e-5 | (gal not run) | | |

Coupled Omega: 0.383133 (G40:10) -> ~0.383158 (G12:7): the 439 fixed-g p-sweep overstated the radial error
(7e-5 extrapolated); with re-coupling the radial refinement moves Omega 2.5e-5.

Overlap is unchanged (x = 95: k0 3.0e-3, k1 3.5e-3, k2 4.0e-2) under both W and gal radial refinement.
It equals the pointwise angular truncation of W's field at |m| <= 128 on r = x
(r = 95: 2.7e-3 / 2.6e-3 / 3.3e-2; r = 65: 8.5e-4 / 6.3e-4 / 4.8e-3).  The overlap floor is gal's Fourier truncation
of the narrow wake; M = 128 -> 160+ does not fit in 8 GB with this radial mesh.  Next: wake-aligned angular
coordinate in gal's outer zone (or let gal stop at r ~ 60 in the wake sector), then re-loop.
