# 768 — The unstable pair is not the forcing lag: removing it makes the pair grow to ≈ 1.29

Inline edge solver with a predictor–corrector (`floqc.Efwd_inline`, PC=1): each step runs the disc with predicted
g, recomputes F_{n+1} from the new state, re-steps the edge solver with Crank–Nicolson forcing (F_n, F_{n+1}), and
re-runs the disc step from y_n. That removes the one-step lag. Growth of ‖E^k x‖ (`powgrow.py`, random start,
restricted space, WSMOOTH=1):

  step ratios k=5..12: 2.14, 0.87, 0.44, 3.45, 0.93, 2.09, 0.43, 3.34. That is the 4-step beat of a complex pair at
  arg ≈ ±1.7. Product over each 4-step cycle: 2.82 (k 5–8) and 2.80 (k 9–12), so ≈ **1.29 per period**.

Comparison of the edge-channel pair across variants:

| variant | pair |
|---|---|
| lagged E (744) | 1.676 |
| lagged, Kelvin cut (765) | 1.672 |
| inline, forcing lag 1 step (767) | 1.218 |
| inline, Kelvin cut (767b) | 1.212 |
| inline, predictor–corrector (768) | ≈ 1.29 |

The period lag inflated it from ≈ 1.2–1.3 to 1.68. But with every lag removed and Kelvin cut, a pair with modulus
≈ 1.2–1.3 remains. It is a property of the linear coupled model: the 1-D m = 0 edge solver (Dirichlet u_θ at both
ends of its r-grid, forced by the disc) wired to the disc's m = 0 edge pivot (A0 = P_fit(u)). The physical
Re = 50 cycle has no unstable multiplier. So this loop is an unphysical feedback created by the edge model.
It is slow: ≈ e^{0.014 t}, period ≈ 3.6 shedding periods.

Status of the coupled linearization:
- phase mode present at 0.9956 (inline, Kelvin on);
- one spurious unstable pair in the m = 0 edge loop.

Since the NK only needs I − E invertible plus the bordering, an unstable pair is not in itself fatal: 1 − μ is far
from 0 for |μ| = 1.2. But it means the model's linearization is not the flow's, so Z₁ would be certifying a
different operator.

Next: isolate the m = 0 loop as a small time-periodic system (disc m=0 block + edge solver + the m=0 ↔ m=±1
coupling through the base) and find the mechanism. Candidates: (i) A0 = P_fit(u) overwriting the pivot (no
energy-consistent coupling); (ii) the edge solver's inner Dirichlet end u(r_M0) = 0, where the real flow has the
disc's u_θ.
