"""492: rigorous-in-float bound on old-minus-septic lift channels 0..2 per cell (both are polynomials in t on each cell):
sup_t |sum_m |p_old - p_sep|| <= sum_m (max Bernstein coefficient of |difference|). Float rounding is ~1e-15, far below."""
import os, numpy as np, liftlib as ll
from math import comb
L = ll.Lift('/tmp/lift12p_fine.npz'); rf = L.rf; deg = 7; tt = np.linspace(0, 1, deg + 1)
V = np.vander(tt, deg + 1, increasing=True); Vi = np.linalg.inv(V)
# monomial -> Bernstein on [0,1]: b_j = sum_{i<=j} C(j,i)/C(n,i) a_i
MB = np.array([[comb(j, i) / comb(deg, i) if i <= j else 0 for i in range(deg + 1)] for j in range(deg + 1)])
worst = np.zeros(3); where = np.zeros(3); mabs = np.abs(np.arange(-L.ML, L.ML + 1)).astype(float); G = np.zeros(2)
for i in range(len(rf) - 1):
    a, b = rf[i], rf[i + 1]
    if b > 18.5: break
    r = a + tt * (b - a)
    os.environ['LIFT_SEPTIC'] = '1'; S = L.fields(r); os.environ['LIFT_SEPTIC'] = '0'; O = L.fields(r)
    cb = []
    for ch in range(3):
        D = (S[ch] - O[ch])                               # (k, m, deg+1) samples of a degree<=7 polynomial (old ch<=5, septic ch<=7)
        coef = D @ Vi.T                                   # monomial coefficients
        bern = coef @ MB.T
        bnd = abs(bern).max(-1).sum(-1).max()             # max over k of sum over m of sup |.|
        cb.append(abs(bern).max(-1))                     # (k, m) sup over the cell
        if bnd > worst[ch]: worst[ch], where[ch] = bnd, a
    ra = a                                            # 1/r <= 1/a on the cell
    grad = (cb[1] + mabs * cb[0] / ra).sum(-1).max()
    hess = (cb[2] + 2 * mabs * cb[1] / ra + (mabs ** 2 + 2 * mabs + 1) * cb[0] / ra ** 2 + cb[1] / ra).sum(-1).max()
    G = np.maximum(G, [grad, hess])
print('rigorous per-cell bound on sum_m |old - septic|, r in [2, 18.5]:')
for ch in range(3): print('  channel %d: %.2e  (worst cell at r = %.1f)' % (ch, worst[ch], where[ch]))
print('  |grad psi| error <= %.2e ; |Hess psi| error (each entry, crude sum) <= %.2e ; times k*Omega <= 1.15 for d_t' % tuple(G))
