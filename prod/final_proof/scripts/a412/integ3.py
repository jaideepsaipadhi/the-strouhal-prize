"""491 (integrator stage 2b, float): IMEX spectral deferred correction (Gauss-Lobatto in time) on the stage-1 operator,
with the per-step Lobatto polynomial as the trajectory and its exact defect at off-node points.
Substep solve: (I/D - nu Lap) w = rhs with the wall vorticity as influence-matrix multiplier (psi = psi_r = 0 exact).
usage: integ1 argv   env NR NT RO SPONGE DT (macro step) M (Lobatto nodes) K (sweeps) NSTEP"""
import os, sys, numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
import integ1 as I
from integ2 import rhs, defect
from numpy.polynomial import legendre as L
ms, NR, nu = I.ms, I.NR, I.nu
H = float(os.environ.get('DT', 0.04)); M = int(os.environ.get('M', 5)); K = int(os.environ.get('K', 7))
# Gauss-Lobatto nodes on [0,1]
x = np.r_[-1, np.sort(L.legroots(L.legder([0] * (M - 1) + [1]))), 1]; tau = (x + 1) / 2
V = np.vander(tau, M, increasing=True)
def lagr_int(a, b):                                    # row of weights: int_a^b l_j(s) ds
    P = np.linalg.inv(V); pw = np.arange(1, M + 1); return ((b ** pw - a ** pw) / pw) @ P
S = np.array([lagr_int(tau[m], tau[m + 1]) for m in range(M - 1)]) * H        # node-to-node quadrature
Dl = (tau[1:] - tau[:-1]) * H
solvers = {}
for d in np.unique(np.round(Dl, 14)):
    LU, IM = {}, {}
    for m in ms:
        LU[m] = I.lu_factor(I.dirichlet(I.I / d - nu * I.Lap[m]))
        b = np.zeros(NR + 1); b[-1] = 1; wh = I.lu_solve(LU[m], b); ph = I.lu_solve(I.LUp[m], np.r_[0, -wh[1:-1], 0])
        IM[m] = (wh, ph, (I.Dr @ ph)[-1])
    solvers[d] = (LU, IM)
def Limp(w): return np.stack([nu * I.Lap[m] @ w[:, j] for j, m in enumerate(ms)], 1)
def Nexp(w, t): return I.N_of(w, I.psi_of(w), t)
def implicit(rhsv, d):
    Sd = solvers[np.round(d, 14)]; out = np.empty_like(rhsv)
    for j, m in enumerate(ms): out[:, j], _ = I.solve_mode(m, rhsv[:, j], Sd)
    return out
# LU-trick preconditioner (Weiser 2015) on the zero-to-node form
import scipy.linalg as sla
Q = np.array([lagr_int(0.0, tau[m]) for m in range(M)])                            # (M, M), row 0 = 0
P_, L_, U_ = sla.lu(Q[1:, 1:].T); QD = np.zeros((M, M)); QD[1:, 1:] = U_.T         # lower triangular
QE = np.zeros((M, M))
for m in range(1, M):
    for j in range(m): QE[m, j] = tau[j + 1] - tau[j]
for m in range(1, M):
    d = round(H * QD[m, m], 14)
    if d not in solvers:
        LU, IM = {}, {}
        for mm in ms:
            LU[mm] = I.lu_factor(I.dirichlet(I.I / d - nu * I.Lap[mm]))
            b = np.zeros(NR + 1); b[-1] = 1; wh = I.lu_solve(LU[mm], b); ph = I.lu_solve(I.LUp[mm], np.r_[0, -wh[1:-1], 0])
            IM[mm] = (wh, ph, (I.Dr @ ph)[-1])
        solvers[d] = (LU, IM)
def sweep_lu(W, w0, t0):
    LI = [Limp(w) for w in W]; NE = [Nexp(w, t0 + tau[m] * H) for m, w in enumerate(W)]
    Fk = [a + b for a, b in zip(LI, NE)]; Wn = [w0]; LIn = [LI[0]]; NEn = [NE[0]]
    for m in range(1, M):
        r_ = w0 + H * sum(Q[m, j] * Fk[j] for j in range(M))
        r_ = r_ + H * sum(QD[m, j] * (LIn[j] - LI[j]) for j in range(1, m)) - H * QD[m, m] * LI[m]
        r_ = r_ + H * sum(QE[m, j] * (NEn[j] - NE[j]) for j in range(m))
        d = round(H * QD[m, m], 14); Wm = implicit(r_ / d, d)
        Wn.append(Wm); LIn.append(Limp(Wm)); NEn.append(Nexp(Wm, t0 + tau[m] * H))
    return Wn
def step(w0, t0):
    W = [w0]
    for m in range(M - 1):                             # provisional: IMEX Euler substeps
        d = Dl[m]; W.append(implicit(W[m] / d + Nexp(W[m], t0 + tau[m] * H), d))
    if os.environ.get('LUT', '1') == '1':
        for k in range(K): W = sweep_lu(W, w0, t0)
        return W
    for k in range(K):
        LI = [Limp(w) for w in W]; NE = [Nexp(w, t0 + tau[m] * H) for m, w in enumerate(W)]
        Fk = [a + b for a, b in zip(LI, NE)]; Wn = [w0]
        for m in range(M - 1):
            d = Dl[m]; quad = sum(S[m, j] * Fk[j] for j in range(M))
            Nm = Nexp(Wn[m], t0 + tau[m] * H)
            r_ = Wn[m] / d + (Nm - NE[m]) - LI[m + 1] + quad / d
            Wn.append(implicit(r_, d))
        W = Wn
    return W
def poly(W, s):                                        # Lobatto interpolant and its time derivative at s in [0,1]
    l = np.array([np.prod([(s - tau[k]) / (tau[j] - tau[k]) for k in range(M) if k != j]) for j in range(M)])
    dl = np.array([sum(np.prod([(s - tau[k]) / (tau[j] - tau[k]) for k in range(M) if k not in (j, i)]) / (tau[j] - tau[i])
                       for i in range(M) if i != j) for j in range(M)])
    return sum(l[j] * W[j] for j in range(M)), sum(dl[j] * W[j] for j in range(M)) / H
if __name__ == '__main__':
    shp = (NR + 1, len(ms)); rng = np.random.default_rng(1)
    w = (rng.standard_normal(shp) * np.exp(-np.arange(shp[1]) / 6.0)[None, :] * np.exp(-((I.r - 3) / 2) ** 2)[:, None]).astype(complex)
    w[0] = 0; w /= abs(w).max()
    nrm = lambda a: np.sqrt((abs(a[1:-1]) ** 2).sum())
    nst = int(os.environ.get('NSTEP', 20)); t = 0.0; out = []
    for n in range(nst):
        W = step(w, t)
        if n >= nst - 3:
            for s in (0.13, 0.5, 0.81):
                ws, wd = poly(W, s); dd = defect(ws, wd, t + s * H); out.append(nrm(dd) / nrm(rhs(ws, t + s * H)))
        w = W[-1]; t += H
    print('H %.3g M %d K %d: relative defect at off-node points  mean %.2e  max %.2e' % (H, M, K, np.mean(out), np.max(out)))
