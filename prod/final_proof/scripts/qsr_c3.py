#!/usr/bin/env python3
"""180 (items 27/28): on a layout (default L80f), per k:
  (a) T*_L (139 lever): gam_tt/nu, nu*g_T(T*_L), sin^2_a(J,T*_L), the obliqueness cost ||E||_a = sup ||t - Jc||_a/||t||_a,
      ||C||_a (core component of tail fields), and T_B's nu*g_T for the ratio X = 86*ratio (qsr_rho convention);
  (b) C3 two-level outer tail: V = first Lt tail bubbles as T*_L (w.r.t. J), W = next Lw bubbles (pure, T_B-type).
      gam_W/nu = lambda_min herm(L_WW) (a-norm), g_W = ||L_WW^-1||_a, eps_W = max(||L_VW||,||L_WV||)_a,
      two-level bound g_T <= g_V/(1 - g_V g_W eps_W^2) vs direct g_T of the full (V+W) T*_L tail.
Dense, float, IND.  usage: OMP_NUM_THREADS=2 python3 qsr_c3.py LAYOUT Lt Lw Mq k1,k2,..."""
import sys, os, time, numpy as np, scipy.linalg as sl
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from qsr_core import Model, MeanFlow, nu
lay, Lt, Lw, Mq = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); ks = [int(s) for s in sys.argv[5].split(',')]
t0 = time.time(); mf = MeanFlow(); md = Model(lay, Lt + Lw, Mq, mf)
nm, nl, nc, ntot = md.nm, md.nl, md.nc, md.nt
# split each element's tail bubbles into V (first Lt per element) and W (rest): bubble order from md.tidx -> B.bubble_idx
B = md.B; inv = {j: (e, kk) for (e, kk), j in B.bubble_idx.items()}
from qsr_core import layout as _layout
_, p0 = _layout(lay)
isV = np.array([inv[j][1] <= p0[inv[j][0]] + Lt - 6 for j in md.tidx])
print(f"# {lay} Lt={Lt} Lw={Lw} Mq={Mq}: nc/m={nc} nV/m={isV.sum()} nW/m={(~isV).sum()} | build {time.time()-t0:.0f}s", flush=True)
N = nm*nl
ic = np.concatenate([m*nl + np.arange(nc) for m in range(nm)])
iV = np.concatenate([m*nl + nc + np.where(isV)[0] for m in range(nm)])
iW = np.concatenate([m*nl + nc + np.where(~isV)[0] for m in range(nm)])
h = lambda A: (A + A.conj().T)/2
def anorm_ops(Ga, E):
    Gt = h(E.conj().T @ Ga @ E); return sl.cholesky(Gt, lower=True)
def nrm2(Lx, Ly, A):   # ||Lx^{-1} A Ly^{-H}||
    return np.linalg.norm(sl.solve_triangular(Lx, sl.solve_triangular(Ly, A.conj().T, lower=True).conj().T, lower=True), 2)
print("#    k | T*_L: gam_tt/nu nu*g_T sin2 ||E||_a ||C||_a | T_B nu*g_T | X=86*ratio | C3: gam_W/nu nu*g_W eps_W/nu  g_Vg_We^2  two-level nu*g_T  direct nu*g_T(V+W)")
for k in ks:
    L = md.dense_T().copy(); Ga = np.zeros((N, N), complex)
    for m in range(nm):
        s_ = slice(m*nl, (m+1)*nl); L[s_, s_] += 1j*k*mf.Om*md.Mk[m] + nu*md.Vis[m]; Ga[s_, s_] = md.Ga[m]
    Lcc = L[np.ix_(ic, ic)]
    def tstarL(it):
        C = sl.solve(Lcc.conj().T, L[np.ix_(it, ic)].conj().T)
        E = np.zeros((N, len(it)), complex); E[ic] = -C; E[it, np.arange(len(it))] = 1.0
        return E, C
    EV, CV = tstarL(iV); LgV = anorm_ops(Ga, EV)
    TV = EV.conj().T @ L @ EV
    gV = 1/np.linalg.svd(sl.solve_triangular(LgV, sl.solve_triangular(LgV, TV.conj().T, lower=True).conj().T, lower=True), compute_uv=False)[-1]
    gam = np.linalg.eigvalsh(h(sl.solve_triangular(LgV, sl.solve_triangular(LgV, TV.conj().T, lower=True).conj().T, lower=True)))[0]
    LgB = sl.cholesky(h(Ga[np.ix_(iV, iV)]), lower=True)
    Eop = np.linalg.norm(sl.solve_triangular(LgB, sl.solve_triangular(LgB, (EV.conj().T @ Ga @ EV).conj().T, lower=True).conj().T, lower=True), 2)
    Ea = np.sqrt(Eop)
    LgC = sl.cholesky(h(Ga[np.ix_(ic, ic)]), lower=True)
    Ca = np.linalg.norm(LgC.conj().T @ CV @ np.linalg.inv(LgB).conj().T, 2)
    Gp = Ga[np.ix_(iV, iV)] - Ga[np.ix_(iV, ic)] @ sl.solve(Ga[np.ix_(ic, ic)], Ga[np.ix_(ic, iV)])
    sin2 = sl.eigh(h(Gp), h(EV.conj().T @ Ga @ EV), eigvals_only=True)[0]
    # T_B (plain bubbles V) Schur complement norm
    SB = L[np.ix_(iV, iV)] - L[np.ix_(iV, ic)] @ sl.solve(Lcc, L[np.ix_(ic, iV)])
    gB = 1/np.linalg.svd(sl.solve_triangular(LgB, sl.solve_triangular(LgB, SB.conj().T, lower=True).conj().T, lower=True), compute_uv=False)[-1]
    # C3: W built three ways: 'B' pure bubbles, 'E' a-orthogonal to J+V, 'S' Stokes-adjoint-orthogonal to J+V (per m)
    iJV = np.r_[ic, iV]
    Sst = np.zeros((N, N), complex)
    for m in range(nm):
        s_ = slice(m*nl, (m+1)*nl); Sst[s_, s_] = 1j*k*mf.Om*md.Mk[m] + nu*md.Vis[m]
    # V-space basis (T*_L fields) + J, for orthogonalisation targets
    res = {}
    for tag in (WTAGS := os.environ.get('WTAGS', 'B,E,S').split(',')):
        EW = np.zeros((N, len(iW)), complex); EW[iW, np.arange(len(iW))] = 1.0
        if tag in ('E', 'S'):
            Bas = np.zeros((N, len(iJV)), complex); Bas[ic, np.arange(len(ic))] = 1.0; Bas[:, len(ic):] = EV
            Mx = Ga if tag == 'E' else Sst
            A_ = Bas.conj().T @ (Mx.conj().T if tag == 'S' else Mx) @ Bas     # condition <M y, A w'> = 0 for y in J+V (S: adjoint)
            rhs = Bas.conj().T @ (Mx.conj().T if tag == 'S' else Mx) @ EW
            EW = EW - Bas @ sl.solve(A_, rhs)
        LgW = anorm_ops(Ga, EW); LWW = EW.conj().T @ L @ EW
        WWn = sl.solve_triangular(LgW, sl.solve_triangular(LgW, LWW.conj().T, lower=True).conj().T, lower=True)
        gamW = np.linalg.eigvalsh(h(WWn))[0]; gW = 1/np.linalg.svd(WWn, compute_uv=False)[-1]
        LVW = EV.conj().T @ L @ EW; LWV = EW.conj().T @ L @ EV
        e1, e2 = nrm2(LgV, LgW, LVW), nrm2(LgW, LgV, LWV)
        res[tag] = (gamW, gW, e1, e2)
    gamW, gW, e1, e2 = res[WTAGS[0]]; eps = max(e1, e2)
    q = gV*gW*eps**2; two = gV/(1 - q) if q < 1 else float('inf')
    Efull, _ = tstarL(np.r_[iV, iW]); Lgf = anorm_ops(Ga, Efull); Tf = Efull.conj().T @ L @ Efull
    gF = 1/np.linalg.svd(sl.solve_triangular(Lgf, sl.solve_triangular(Lgf, Tf.conj().T, lower=True).conj().T, lower=True), compute_uv=False)[-1]
    print(f"  {k:4d} | {gam/nu:8.4f} {nu*gV:7.4f} {sin2:6.4f} {Ea:7.3f} {Ca:9.3g} | {nu*gB:7.4f} | {86*gV/gB:7.2f} | direct nu*g_T(V+W) {nu*gF:8.4f}  [{time.time()-t0:.0f}s]", flush=True)
    for tag, (gw_, g_, a1, a2) in res.items():
        qq = gV*g_*a1*a2; tl = gV/(1 - qq) if qq < 1 else float('inf')
        print(f"         W={tag}: gam_W/nu {gw_/nu:8.4f} nu*g_W {nu*g_:8.4f} ||L_VW||/nu {a1/nu:9.4f} ||L_WV||/nu {a2/nu:9.4f}  q=gV gW e1 e2 {qq:9.3g}  two-level nu*g_T {nu*tl:8.4f}", flush=True)
