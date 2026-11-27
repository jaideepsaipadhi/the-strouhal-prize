# 565 — Coupled disc + wake strip: the feedback is not the RO error (retracts the mechanism in 560/561)

Built the two-way coupling (integ8c.c: FSTEP sampled forcing, DUMPALL; couple_lin.py: Picard over a half period).
Disc → strip: disc vorticity on the overlap r ≤ RO, exterior potential velocity (m ≥ 1 continuation plus m=0 swirl) for r > RO.
Strip → disc: Biot–Savart velocity of strip vorticity in r > RO at the disc quadrature points, entered as the forcing u·∇Ω.

Results (half period, H=0.1, M=K=3, ext BC):
- Picard converges in 2 sweeps: change 2e-5, then 8e-7 (RO=48); 3e-5, then 4e-8 (RO=36).
- Coupled vs uncoupled at RO=48: 1.2e-5 relative velocity on r<20.
- RO=36 vs RO=48: 2.43e-2 uncoupled and 2.43e-2 coupled, the same to three digits (76% m=0).

Reading. This is forced by causality. Over T/2 ≈ 4 the wake vorticity moves about 4 diameters, so almost nothing leaving r=36 gets past 48. The far-wake source can't produce a 2.4% difference inside r<20 on this window. The coupling is correct, but its effect is negligible here.

**Retraction:** 560/561's attribution of the RO^{-0.6} drift to the wake source beyond RO is wrong on this window. The drift lies in the disc model itself. The two candidates are:
1. a radial-resolution difference between the two exports (different nb and element layouts), or
2. the ext DtN condition's m=0 treatment, i.e. the circulation/swirl closure at RO.

The m=0 dominance points to (2). Route 2 (563's "every column needs gal+W") is therefore not forced by this evidence and is reopened.

Next: rerun RO=36 and RO=48 with identical element layouts on r<36. If the gap goes away, it is (1); otherwise check the m=0 ext row against the exact swirl Γ/(2πr) closure.
