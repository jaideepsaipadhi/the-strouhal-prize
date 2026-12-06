# 782 — The m = 0 closures scored on one honest scale; the lagged Picard fixed point is the most accurate

Test (`scripts/a412/score.py`): E with the disc input held at ẏ(0) every period, so all exterior and m = 0 records
converge to the periodic response (16 periods; converged to 4 digits by period 9). Then compare y_T with ẏ(T) in
vorticity (r < 10 / 20 / 47), the Rayleigh quotient on vorticity at r < 20, and the row-A data q (well conditioned,
781). This is exactly the Ψ phase test, applied to each closure's own map.

| closure | vorticity defect r<10 / 20 / 47 | Rayleigh | q error |
|---|---|---|---|
| lagged (psi_fwd = Ψ, 766) | 0.046 / 0.035 / 0.037 | 1.039 / 1.027 (r<20) | 1.6–7 % per m |
| inline forced pivot (767) | 0.109 / 0.081 / 0.073 | 1.054 | 6.0 % |
| inline, no forcing (770) | 0.326 / 0.238 / 0.208 | 0.950 | 5.9 % |
| M0BLK single dynamics (776) | 0.097 / 0.074 / 0.070 | 1.058 | 5.7 % |

(The lagged E run this way, without Picard relaxation, does not converge: the 1.68 pair is excited. psi_fwd's
Picard closure converges to the same fixed point, which is the 766 row.)

Reading. At the periodic fixed point the lagged formulation is the **most accurate**, ≈ 2–3× better than any inline
variant. The reason is plain once stated: at the fixed point the carried records equal the current period's, so the
edge solver sees the true F(t) with Crank–Nicolson (F_n, F_{n+1}). The inline variants use forcing frozen across a
step, which is first-order in H. The lag only distorts E's *spectrum away from the fixed point*: the 1.68 pair and
the 0.957 phase mode are eigenvalues of a relaxation sweep, not of the flow's period map.

Consequence for the proof architecture. NK needs DF at the periodic orbit, i.e. the derivative of the fixed-point
problem. That derivative is (I − Ψ') with the records **slaved** (solved to periodicity), plus the Ω/phase bordering.
It is not (I − E) with the records as free state. Two corrections follow:
- 745–753's extended-state Neumann/deflation programme on E prices the wrong operator. Its contraction numbers
  describe the relaxation sweep. The operator to cost is Ψ' (the Schur map), which is what 697's interface
  factorization does.
- The m = 0 closure search of 767–779 answered a question about E's spectrum. For the fixed-point derivative the
  lagged closure with CN forcing is already the best available. Its remaining defect (≈ 3.6 % vorticity, q to a
  few per cent) is the closure accuracy that enters Z₁ as a model defect, via Kelvin and the m = 0 edge
  hypersensitivity (581–584).

Next: return to 697's interface factorization (Ψ' through a low-rank (I − L)⁻¹ on the interface data), and measure
the phase multiplier of Ψ' itself (Arnoldi on psi_fwd's linear map, where the records are slaved) as the
architecture's real spectral check.
