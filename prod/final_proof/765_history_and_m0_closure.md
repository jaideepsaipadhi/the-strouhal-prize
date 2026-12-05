# 765 — The shift problem was met before (571–584); the current suspect is the m = 0 edge closure

1. History I should have read first. 574 derived the orbit's outer BC: row A (Laplace DtN, with W data gA), row B
   (Oseen vorticity DtN, data gB), and m = 0 with the ψ-flux free. It ran the phase-mode test with
   `phaseall.py` / `nest.py`, which build ∂_t x̄ analytically **in libdisc's own coordinates**:
   - coupled model (dtn1 + OSEEN + ABC): μ = 1.0014, shape defect 10 %;
   - exact nesting (576): μ = 1.0000, defect 2.7 %, later traced to radial resolution (578);
   - coupled with a 2-unit overlap and exact m = 0 edge data (580): 0.57 %.

   581–584 then found the m = 0 closure hypersensitive. The near-body m = 0 field needs Γ(R) to ~1e-3, the strip's
   Kelvin circulation reaches only ~1 % at T/2 (584), and interior identities admit a family of self-consistent
   m = 0 edge values (582). My own ẏ (760–764) was a hand rebuild of what phaseall.py already does correctly. In
   particular, 764.4's "Y/Q split" puzzle is answered by 574: the pivot row is affine, y_p = s·y + q_m(t).
   Q is the inhomogeneity of row A, not an added harmonic, so feeding 2Ȧ as Q double-counts by construction.
   761–764's shift numbers are therefore superseded. The E spectrum (755, 760) is unaffected.

2. Kelvin feedback cut (`floqg.py`, NOGK=1: GK no longer drives the m=0 edge u_θ(R); WSMOOTH=1; restricted space;
   no deflation; 60 matvecs). Top multipliers:
   1.6725 (pair, arg ±1.254), **0.9870 (real)**, 0.9650 (pair), 0.8842 (pair), 0.8215. With the feedback on (744) they
   were 1.676 (pair), 0.967 (pair), 0.957, 0.884 (pair), …
   - The unstable pair survives, almost unchanged. Its eigenvector: GK readout 0.99 (passive now), F 0.13,
     Y 0.10 with Y almost all m = 0 (0.089; m=1 0.036). So it lives in the m = 0 edge channel (Y_{m=0} ↔ F),
     not in the Kelvin loop. The carried F record is the previous period's forcing fed to the m = 0 edge solver
     (`m0run_F`: Fs = [forcing(0, Y0), F_prev]).
   - The real multiplier nearest 1 moves 0.957 → 0.987 when Kelvin is cut.

3. Reading. A μ = 1 eigenvector of the linear dynamics is a periodic solution, so lagged records (F, GK, Qtab)
   take their current values on it and cannot remove it. Its absence and the spurious unstable pair are
   properties of the linear dynamics, not of the record lag. Both point at the m = 0 edge closure (m0lib plus
   the F record): 574 found that this channel decides the phase-mode defect, and 581–584 found it
   hypersensitive. The present m0lib was built after 584 and has not had the 574/580 phase-mode test.

Next: run phaseall.py's ∂_t x̄ through the current E (cpladj.period_fwd) and through the m = 0 edge solver alone,
and measure the m = 0 edge-value defect against the exact value along the orbit, the 580 test on the current
closure. If the m = 0 channel fails it, the fix is a Kelvin/edge closure accurate to ~1e-3. That was the open
item of 584, and it now blocks the NK route.
