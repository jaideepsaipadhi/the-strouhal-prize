# 448 — squeezing lemma for the monodromy: the certified dimension is a Weyl count

Velocity form of the linearised equation, v = 0 on the wall, div v = 0:  d/dt |v|^2 = -2 <A(t) v, v>,
A(t) v = -nu Lap v + S(t,x) v  (advection by U is skew; only the symmetric strain S = sym grad U enters).
Fix B = -nu Lap_D - s(x) on the certified region Omega_c, s(x) = sup_t lambda_max(S(t,x)) (pointwise, time-sup).
Then <A v, v> >= <B v, v> for all t.  Let P = spectral projector of B onto eigenvalues < delta, Q = I - P, N = rank P.
   <A v, v> >= delta |Qv|^2 - |mu_1| |Pv|^2          (mu_1 = bottom of B)
   d/dt |Qv|^2 <= -2 delta |Qv|^2 + 2 c |Pv| |Qv|,   c = ||Q A(t) P|| (finite: P smooth, finite rank)
=> over one period, in the splitting (P, Q):  ||M_QQ|| <= e^{-delta T},  ||M_QP|| <= explicit (c, T, delta),
   M_PP, M_PQ from N validated linear integrations (columns of the N-dim slow space) + the coupling bounds.
   (I - M) inverted by a Schur complement on the N-dim block; phase direction bordered as usual.
Dimension: N(delta) = #{eigenvalues of B below delta} ~ Weyl  (1/(4 pi nu)) int_{Omega_c} (s(x) + delta) dA.
Measured s(x) on the converged orbit (12 phases, total field): sup s = 3.26 (wall), s <= 0.43 (r > 3), 0.25 (r > 10),
0.12 (r > 20).  int s dA / (4 pi nu) = 42 (r <= 10), 71 (r <= 20), 110 (r <= 40).
With delta = 0.05 (Q contracts by e^{-0.82} per period):  N ~ 71 + 126 = ~200 (r <= 20),  ~110 + 500 = ~600 (r <= 40).
Compare the space-time core 5e5 - 1e6 (446).

Caveats (open): (1) unbounded exterior has continuous spectrum down to 0 — no gap from diffusion; the far field must
contract by ADVECTION (outflow), so Omega_c is bounded and the exterior enters through the exterior lemmas
(group A / W) with transmission terms in the energy identity — the coupling constants are the real work;
(2) Weyl is heuristic — the rigorous N needs a certified eigenvalue count for B (small: Dirichlet Laplacian minus a
potential on Omega_c; Lehmann/Temple or a Lieb-Thirring-type bound); (3) div-free constraint ignored (upper bound, fine);
(4) transient growth ||M|| ~ 6.5 lives in the P-block and is handled exactly there.
