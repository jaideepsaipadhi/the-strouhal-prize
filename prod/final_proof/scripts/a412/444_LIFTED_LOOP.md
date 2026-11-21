# 444 — coupled loop with the (fixed, phase-corrected) wake lift

lloop.sh: couple (W from x0 = 60, gal sampled WITH the lift) -> Anderson (theta 0.3, m 3, no taper) -> lifted gal Newton
(tol 1e-7 from round 2).  Lift lift12p (W x0 = 12, phase-corrected), mesh 6,10,128,10,G12:7,Z~40:48.
W x0 = 12 is used only to build the lift; the coupling W stays at x0 = 60 (its near-wake phase is suspect, 443).

| round | |f| | Omega | St | C_D |
|---|---|---|---|---|
| 1 | 2.6e-3 | 0.3830218 | 0.1219196 | 1.405129 |
| 2 | 3.3e-3 | 0.3831537 | 0.1219616 | 1.405168 |
| 3 | 8.8e-4 | 0.3831534 | 0.1219615 | 1.405169 |
| 4 | 5.2e-4 | 0.3831551 | 0.1219621 | 1.405175 |
| 5 | 1.5e-4 | 0.3831582 | 0.1219630 | 1.405177 |
| 6 | 7.0e-5 | 0.3831584 | 0.1219631 | 1.405177 |

Overlap (round 4 orbit vs round 5 W, rel max): k0 1.6e-3 / 1.4e-3 / 1.0e-3 / 9.0e-4 at x = 65 / 75 / 85 / 95
(decreasing toward r = 100 now; was rising to 3e-3 without the lift), k1 ~1.1e-3 flat, k2 0.7-2%.
Uncoupled lifted solves (fixed old g) gave 0.38328-0.38331: the re-coupling moved Omega back by ~1.5e-4, to
0.3831584 — within 2e-5 of the unlifted coupled value on the same mesh (0.383159): the lift's effect on Omega largely
cancels once g is consistent.  Saved: data/re50/lifted_loop_Lg6_{orbit,g_used}.npz, lifted_loop_Lw6_w.npz.
