# 764 — Exterior Q tables match the shift's boundary data; the disc state/table split is the open convention

1. Ψ's exterior on ẏ (`scripts/a412/qcmp.py`; ẏ from 763; 16 Picard periods, Q converged to 3e-4). I compare the
   Q table Ψ produces with Ȧ_m(t), where A_m = (ψ_m(R) + (R/m) ψ_m'(R))/2 is the exact r^m (exterior-induced)
   coefficient of the orbit at R (interior vorticity contributes only r^{−m} there):

   | m | best factor | arg | misfit |
   |---|---|---|---|
   | 1 | 2.016 | 0.002 | 7.8 % |
   | 2 | 2.017 | 0.004 | 7.7 % |
   | 3 | 2.018 | 0.007 | 8.2 % |
   | 5 | 2.019 | 0.013 | 10.6 % |

   By time harmonic, the k = ±1 amplitudes agree to 2–5 % (the ±k asymmetry is 3 %). The rest of the misfit is a
   spurious k = 0 component, ≈ 7 % of the k = 1 amplitude, where the truth is exactly 0. Also NST·H = 16.4 vs
   T = 16.3984. So the strip/memory exterior reproduces the shift's boundary data to ~5 % plus a mean offset.
   That is not the O(1) disagreement 763 suspected.

2. Background check (`bgcmp.py`, all four libdisc background fields vs integ5 on R48M176): k = 0 identical to
   machine precision; k = 1 within 1e-4 to 3e-3; k = 2 within 1e-3 to 1e-2. The linearization point is the orbit.

3. Disc-only, one full period from ẏ(0) with prescribed tables (`dperiod.py`); vorticity error vs ẏ(T):

   | tables | r < 10 | r < 30 | r < 47 |
   |---|---|---|---|
   | Q = 2Ȧ ("true") | 0.301 | 0.200 | 0.198 |
   | Q from Ψ | 0.292 | 0.194 | 0.193 |
   | Q = 0 | 0.289 | 0.192 | 0.192 |

   The choice of Q barely matters over a period, and all three miss ẏ(T) by 20–30 %.

4. One step (`dstep2.py`), r < 10, per-m vorticity error with the true m = 1 change of 2.3 %:
   - Q = 0: m=1 14.5 %, m=2 2.1 %;
   - Q = 2Ȧ: **m=1 66 %**, m=2 6.5 %.

   Feeding the "true" exterior data makes m = 1 much worse. So in libdisc's formulation the state Y and the
   table Q do not split ψ the way I assumed (Y = full ψ̇, Q = exterior r^m part). Most likely Y already carries
   the exterior harmonic (ψ̇ fits the SV-constrained space to 2e-4), and Q is added on top, so it double-counts.
   The m = 1 harmonic is uniform velocity ~ Q₁/R near the body, advecting the strong base vorticity, which is why
   m = 1 is so sensitive.

Status. Every shift test so far (761–764) used my guess at the Y/Q split. Until that split is read off the
disc's boundary-condition derivation (docs 566 CVEC/SV, 568 GBC, 574 OSEEN, 576 m = 0), no shift test is
trustworthy. That includes the cos 0.18 of 761/763 and the "no Floquet vector aligned with ẏ" of 760. What stands:
the frozen-row restriction (754), the phase lock (757), the smooth base (760), the exact background (764.2), and
that Ψ's exterior response matches the orbit's exterior-induced harmonic rate to ~5 % at k = ±1 with a ~7 %
spurious mean (764.1). The spectral fact that E has no eigenvalue near 1 (755, 760) does not depend on ẏ and
stands too.

Next: read 566/568 for the exact meaning of the pivot constraint y_p = s·y and of the Q data; then rebuild ẏ in
that split and redo 763/764.3.
