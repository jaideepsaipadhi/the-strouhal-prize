"""W-PROBE: rho(I - D0^{-1} J) as a function of the advection bandwidth W in the preconditioner block D0.

Why.  At R_n=50, Re=60, K=2 the block-Jacobi iteration operator T = I - Pinv J measured |mu| = 3.5, 2.6, 1.3, 0.93
at amp=0.004 and 3.2 at amp=0.02 -- essentially INDEPENDENT of amplitude.  That rules out the harmonic coupling as
the cause, because the coupling blocks J_{k,k+-1} are proportional to psi_1 and hence to amp, while the diagonal
blocks are not.  As amp -> 0 the coupling vanishes and T collapses to block-diagonal with
    T_kk = I - D0(k)^{-1} J_kk,
and at amp = 0 the exact J_kk IS D0(k) with the FULL advection.  So the entire residual rho comes from the one
approximation inside D0: the advection is truncated to bandwidth W (hard-wired to min(16, M) = 16 against M = 59).
This is the same truncation that made Newton linear in the first polish run.

This script measures rho against W directly, with no Newton loop, so each data point is one factorisation plus one
small eigensolve.  It reports the factorisation cost too, because the useful answer is the SMALLEST W that gets
rho below ~0.5 -- at W = M the block has ~3300 nnz/row (vs 175 at W=16), i.e. ~1e8 nonzeros, and the LU will not fit.

Usage: python3 wprobe.py steadyP_*.npz hopf_*.npz [K] [amp] [W1,W2,...]
   e.g. python3 wprobe.py steadyP_50_11_24_59_polished.npz hopf_50_11_24_59.npz 2 0.004 16,24,32,40,59
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lusrv import LUFarm
from grid import Grid, WA
from residual import jvp
from glue import outer_psi_coeffs
from symmetry import embed, project, sym_project

st = np.load(sys.argv[1]); hf = np.load(sys.argv[2])
K   = int(sys.argv[3]) if len(sys.argv) > 3 else 2
amp = float(sys.argv[4]) if len(sys.argv) > 4 else 0.004
Ws  = [int(t) for t in (sys.argv[5] if len(sys.argv) > 5 else '16,24,32,40').split(',')]

Rn = float(st['Rn']); E = int(st['E']); Jd = int(st['J']); M = int(st['M']); Re = float(st['Re']); nu = 2.0/Re
if 'a' in st.files and abs(float(st['a'])-WA) > 1e-12:
    raise SystemExit('wake-map mismatch: file was built with a=%g, this run has WMAP=%g'
                     % (float(st['a']), WA))

g = Grid(Rn=Rn, E=E, J=Jd, Nphi=4*M+2, a=WA); nm = 2*M+1; NR = g.NR; n = NR*nm
OD = outer_psi_coeffs(g, M)
Om = float(hf['Omega'])
vec = hf['vec']; v_ps = vec[:n].reshape(NR, nm); v_om = vec[n:].reshape(NR, nm)
sc = amp*np.abs(st['om']).max()/max(1e-30, np.abs(v_om).max())
PSI = [sym_project(st['psi'], 0)] + [sym_project(sc*v_ps, 1)] + [np.zeros((NR, nm), complex) for _ in range(K-1)]
OM  = [sym_project(st['om'],  0)] + [sym_project(sc*v_om, 1)] + [np.zeros((NR, nm), complex) for _ in range(K-1)]
for k in range(2, K+1):
    PSI[k] = sym_project(PSI[k], k); OM[k] = sym_project(OM[k], k)

EMB = {}; PRJ = {}
for k in range(K+1):
    S_, _ = embed(k, M, NR); P_, _ = project(k, M, NR)
    EMB[k] = sp.block_diag([S_, S_]).tocsr(); PRJ[k] = sp.block_diag([P_, P_]).tocsr()
sizes = [EMB[k].shape[1] for k in range(K+1)]
off = np.cumsum([0] + sizes); NTOT = off[-1] + 1

def unpack(v):
    P_ = []; O_ = []
    for k in range(K+1):
        full = EMB[k] @ v[off[k]:off[k+1]]
        P_.append(full[:n].reshape(NR, nm)); O_.append(full[n:].reshape(NR, nm))
    return P_, O_, v[-1].real

def tangent(PSI, OM):
    t = np.zeros(NTOT, complex)
    for k in range(K+1):
        t[off[k]:off[k+1]] = PRJ[k] @ np.concatenate([(1j*k*PSI[k]).ravel(), (1j*k*OM[k]).ravel()])
    return t
tref = np.conj(tangent(PSI, OM))[:-1]; tref = tref/max(np.linalg.norm(tref), 1e-30)

def JV(dv):
    dP, dO, dOm = unpack(dv)
    R = jvp(g, M, PSI, OM, Om, dP, dO, dOm, K, nu)
    out = np.zeros(NTOT, complex)
    for k in range(K+1):
        out[off[k]:off[k+1]] = PRJ[k] @ np.concatenate([R[k][0].ravel(), R[k][1].ravel()])
    out[-1] = np.dot(tref, dv[:-1]); return out

print('R_n=%g E=%d J=%d M=%d Re=%g | K=%d amp=%g | NTOT=%d | probing W = %s'
      % (Rn, E, Jd, M, Re, K, amp, NTOT, Ws), flush=True)
print('%4s %10s %12s %12s %8s   %s' % ('W', 'dim/blk', 'nnz(D0)', 'nnz(LU)', 'fac s', 'top |mu| of I - D0^-1 J'), flush=True)

for W in Ws:
    try:
        t0 = time.time()
        farm = LUFarm(range(K+1), (Rn, E, Jd, M, WA), nu, W)
        dims = farm.factor(PSI[0], OM[0], Om)
        tf = time.time() - t0
        nnzD = sum(t[2] for t in farm.info); nnzLU = sum(t[3] for t in farm.info)

        def Pinv(b):
            blocks = {k: b[off[k]:off[k+1]] for k in range(K+1)}
            sol = farm.solve(blocks)
            out = np.zeros_like(b)
            for k in range(K+1): out[off[k]:off[k+1]] = sol[k]
            out[-1] = b[-1]; return out

        Top = spla.LinearOperator((NTOT, NTOT), dtype=complex,
                                  matvec=lambda z: (lambda y: y - Pinv(JV(y)))(np.ravel(z).astype(complex)))
        lr, _ = spla.eigs(Top, k=4, which='LM', tol=1e-4, maxiter=300)
        mus = ' '.join('%.4f' % abs(z) for z in sorted(lr, key=lambda z: -abs(z)))
        print('%4d %10d %12d %12d %8.1f   %s' % (W, dims[0], nnzD, nnzLU, tf, mus), flush=True)
        farm.stop()
    except Exception as e:
        print('%4d  FAILED: %s' % (W, e), flush=True)
        try: farm.stop()
        except Exception: pass
print('\nwant: the smallest W with top |mu| below ~0.5 and an LU that still fits.', flush=True)
