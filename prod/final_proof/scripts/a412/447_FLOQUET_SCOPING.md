# 447 — Floquet / monodromy scoping (floq.py)

Model: linearised vorticity equation about the converged orbit Lg6 (gal + lift, harmonics |k| <= 4), polar FD
(NR 140 stretched, NT 160), r in [1, 40] with sponge on [30, 40], implicit no-slip by influence matrix, CN/AB2, 820
steps per period (T = 16.398).  One period = 6 s.  Scoping model only (truncated domain, 2nd-order FD).

Leading Floquet multipliers (Arnoldi, 10): 1.0130 +- 0.1781i (|mu| 1.029) — the phase mode, displaced from 1 because the
orbit is not an exact solution of this truncated FD model; then 0.629, 0.474, 0.418, 0.407, 0.189.  => apart from the
phase direction the orbit is strongly stable: spectral gap |mu_2| = 0.63 (1/(1-|mu_2|) = 2.7).

Randomized sketch of singular values of M (120 probes): s1 = 6.48 (transient/non-normal amplification), s2 2.48,
s3 1.85, s6 0.52, s11 0.25, s21 0.18, s41 0.12, s61 0.097, s101 0.061, s120 0.045.
=> ||M|| ~ 6.5 but only ~5 directions exceed 1: M = M_low (rank ~5-10) + M_tail with ||M_tail|| <~ 0.25-0.5, so
(I - M)^{-1} = Woodbury on a ~10x10 block with tail factor 1/(1 - ||M_tail||) <= 1.3-2.  Not low-rank to small
tolerance (s ~ k^{-0.6}): the saving is the time dimension (x51) and the conditioning, not a tiny matrix.

Open cost: a RIGOROUS bound ||M_tail|| requires enclosing the propagator on the whole discretised space
(validated linear integration, n = 22k columns, ~37 h float on this box) or an analytic smoothing/energy estimate on the
complement of the slow subspace (to be found).  Sanity item: recover multiplier 1 by using the model's own orbit.
