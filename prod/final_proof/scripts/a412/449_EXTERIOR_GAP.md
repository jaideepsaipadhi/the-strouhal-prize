# 449 — the exterior in the monodromy route: spectral gap from a downstream exponential weight (vorticity form)

Obstruction (velocity/energy form, any norm without weights): the free Oseen operator nu Lap - d_x on the plane has
essential spectrum lambda = -nu xi^2 - i xi_1, touching 0; so the monodromy's essential spectrum touches |mu| = 1 and
I - M has no bounded inverse in L^2(exterior).  Energy weights that grow upstream fail in velocity form (pressure makes
algebraic upstream tails instantly) — consistent with the Sept ledger (energy methods fail for the k = 0 exterior).

Fix: VORTICITY form (no pressure; disturbance vorticity is exponentially small off-wake and upstream, Lemma V) with
norm |w|_eta^2 = int e^{-2 eta x} |w|^2.  Writing w = e^{eta x} q, the free part conjugates to
   nu Lap q - (1 - 2 nu eta) d_x q - eta (1 - nu eta) q,
so the essential spectrum shifts left by eta (1 - nu eta): per-period multiplier e^{-eta(1-nu eta) T}.
With the orbit's U in place of e1 the damping density is eta U_x(x) (U_x >= 1 - deficit ~ 0.7 in the wake,
negative only in the recirculation bubble, i.e. compact and inside the P block).
Choice of eta: the weight must stay compatible with the NK norms on r <= R0 ~ 100-200 (factor e^{eta x}):
   eta = 0.02: multiplier e^{-0.32} = 0.72 per period, weight factor e^{2} at x = 100, e^{4} at x = 200;
   eta = 0.01: 0.85, e^{1} / e^{2}.
=> Floquet gap without any diffusion gap; the far field needs NO certified columns; the slow space P is the Weyl count
of the near field (448, ~100-200) plus whatever the weighted-damping deficit leaves (recirculation bubble, wall layer).

Remaining terms to bound (paper): (a) u(w).grad Om (Biot-Savart of the weighted vorticity against the orbit vorticity
gradient: exponentially localised off-wake, ~x^{-1} in the wake) — relatively compact, constant needed in the weight;
(b) the wall: no-slip makes the vorticity boundary condition nonlocal; the wall-layer boundary term nu int w d_n w is
not signed -> treat the near-wall region with the velocity form inside the P block, glued by a partition of unity
(commutator terms ~ nu |grad chi| local, finite); (c) far wake beyond R0: already OU-controlled (group A), its constant
enters the Q-block coupling; (d) rigorous eigenvalue count for the near-field comparison operator.
