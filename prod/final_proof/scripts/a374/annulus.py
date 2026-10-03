"""374 steps 3-4: NONLINEAR outer-annulus solve with the hybrid basis (self-consistency go/no-go).
Annulus [a,b], harmonics k=0..K (k<0 by conjugation), Chebyshev collocation in r (Nr nodes), hybrid angular basis per node.
Rows: interior nodes -> strong vorticity residual (hres) tested against the node's orthonormalised basis; end nodes -> psi, psi_r data.
Data: wake stream function (D/2pi)(theta - pi erf(z/2)) at k=0, decaying street Hermite profile at k=1 (both ends, self-similar in z).
usage: python3 annulus.py n [m0] [Nr] [NT] [fourierM]   (fourierM>0: plain Fourier basis |m|<=M instead, for contrast)"""
import sys, os, time, numpy as np
from math import comb
from scipy.special import erf
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hbasis as hb, hres
nu = 2/65; Om = 0.4392314457; K = 1; s = 0.8
n = int(sys.argv[1]); m0 = int(sys.argv[2]) if len(sys.argv) > 2 else 8
Nr = int(sys.argv[3]) if len(sys.argv) > 3 else 16; NT = int(sys.argv[4]) if len(sys.argv) > 4 else 4096
FM = int(sys.argv[5]) if len(sys.argv) > 5 else 0
a, b = 60.0, 200.0
th = 2*np.pi*np.arange(NT)/NT - np.pi
# Chebyshev nodes/differentiation on [a,b]
j = np.arange(Nr); xc = np.cos(np.pi*j/(Nr-1))[::-1]; rn = a + (b-a)*(xc+1)/2
cc = np.ones(Nr); cc[0] = cc[-1] = 2; cc *= (-1)**j
X = np.tile(xc, (Nr, 1)).T; dX = X - X.T; D = np.outer(cc, 1/cc)/(dX + np.eye(Nr)); D -= np.diag(D.sum(1)); D *= 2/(b-a)
UC = float(os.environ.get('UC','0.88'))
DpK = []
for k in range(K+1):
    ph = -1j*k*Om/UC; Dk = D + ph*np.eye(Nr); E = np.exp(ph*(rn-a))[:, None]; L_ = [np.eye(Nr)]
    for q in range(4): L_.append(Dk @ L_[-1])
    DpK.append([E*Lq for Lq in L_])
Dp = DpK[0]
def colsB(r):
    if FM:
        Fo = np.exp(1j*np.outer(np.arange(-FM, FM+1), th)); return [Fo] + [np.zeros_like(Fo)]*4
    return hb.basis_rderivs(r, th, m0, n, s, nu)
Bd = [colsB(r) for r in rn]; Nb = Bd[0][0].shape[0]
# orthonormal test functions per node (theta quadrature weights 2pi/NT)
Tst = []
for i in range(Nr):
    Q, _ = np.linalg.qr(Bd[i][0].T); Tst.append(Q.conj().T)
def base_d(r):
    th_ = th; f = [r - 2 + 1/r, 1 - 1/r**2, 2/r**3, -6/r**4, 24/r**5]
    return [fq*np.sin(th_) for fq in f]
BASE = [base_d(r) for r in rn]
def zz(r): return 2*np.sqrt(r)*np.sin(th/2)/(s*np.sqrt(nu))
Dw = 0.5; A1 = 0.05; g1 = 4e-3
def data(r, d):   # psi data and r-derivative at the ends, built from the same basis functions (consistent)
    B = colsB(r) if not FM else hb.basis_rderivs(r, th, 0, 4, s, nu)
    S = B[d][-1]; G = B[d][1:5] if FM else B[d][2*m0+1:2*m0+5]
    p0 = Dw/(2*np.pi)*S
    e = A1*np.exp(-g1*r); de = -g1*e
    g = G[1] + 0.5j*G[2]
    p1 = e*g if d == 0 else (e*g + de*(B[0][1:5] if FM else B[0][2*m0+1:2*m0+5])[1] if d == 1 else None)
    if d == 1:
        G0 = (B[0][1:5] if FM else B[0][2*m0+1:2*m0+5]); p1 = e*(G[1] + 0.5j*G[2]) + de*(G0[1] + 0.5j*G0[2])
    return np.array([p0, p1])
DA = [data(a, 0), data(a, 1)]; DB = [data(b, 0), data(b, 1)]
def unpack(x):
    return x.view(complex).reshape(K+1, Nr, Nb)
def psi_all(Ak):   # Ak (K+1,Nr,Nb) -> psi_d[i][d] (2K+1, NT)
    Ader = [np.stack([DpK[k][q] @ Ak[k] for k in range(K+1)]) for q in range(5)]
    out = []
    for i in range(Nr):
        P = []
        for d in range(5):
            v = sum(comb(d, q)*(Ader[q][:, i, :] @ Bd[i][d-q]) for q in range(d+1))
            full = np.zeros((2*K+1, NT), complex); full[K:] = v; full[:K] = np.conj(v[1:][::-1]); P.append(full)
        out.append(P)
    return out
def F(x):
    Ak = unpack(x); P = psi_all(Ak); rows = np.zeros((K+1, Nr, Nb), complex)
    for i in range(Nr):
        if i in (0, 1, Nr-2, Nr-1):
            continue
        R = hres.residual(P[i], rn[i], K, Om, nu, NT, base=BASE[i])
        rows[:, i] = (Tst[i] @ R[K:].T).T*np.sqrt(2*np.pi/NT)
    for (i, d, dat) in ((0, 0, DA[0]), (1, 1, DA[1]), (Nr-1, 0, DB[0])):
        ii = 0 if i in (0, 1) else Nr-1
        rows[:, i] = (Tst[ii] @ (P[ii][d][K:] - dat).T).T*np.sqrt(2*np.pi/NT)
    # v97 outflow: soft condition zeta_r(perturbation) = 0 at r = b instead of psi_r data (avoids an O(nu) outflow layer)
    ii = Nr-1; r_ = rn[ii]; p = P[ii]; d2 = lambda f: np.fft.ifft(-(np.fft.fftfreq(NT,1/NT))**2*np.fft.fft(f,axis=-1),axis=-1)
    z1 = -(p[3] + p[2]/r_ - p[1]/r_**2 + d2(p[1])/r_**2 - 2*d2(p[0])/r_**3)
    rows[:, Nr-2] = (Tst[ii] @ (z1[K:]*r_**2).T).T*np.sqrt(2*np.pi/NT)
    return rows.reshape(-1).view(float).copy()
N = 2*(K+1)*Nr*Nb
x = np.zeros(N); t0 = time.time(); f = F(x); te = time.time()-t0
print(f"n={n} m0={m0} FM={FM} Nb={Nb} unknowns(real)={N}  one F eval {te:.3f}s  |F0| {np.linalg.norm(f):.3e}", flush=True)
h = 1e-6; J = np.empty((N, N)); t0 = time.time()
for c_ in range(N):
    e_ = np.zeros(N); e_[c_] = h; J[:, c_] = (F(x+e_) - f)/h
print(f"Jacobian {time.time()-t0:.0f}s  cond~{np.linalg.cond(J):.1e}", flush=True)
import scipy.linalg as sl
lu = sl.lu_factor(J)
import scipy.sparse.linalg as spl
for it in range(15):
    nf = np.linalg.norm(f)
    Jv = spl.LinearOperator((N, N), matvec=lambda v: (F(x + 1e-7*max(1,np.linalg.norm(x))*v/max(np.linalg.norm(v),1e-300)) - f)/(1e-7*max(1,np.linalg.norm(x))/max(np.linalg.norm(v),1e-300)))
    Mp = spl.LinearOperator((N, N), matvec=lambda v: sl.lu_solve(lu, v))
    dx, info = spl.gmres(Jv, -f, M=Mp, rtol=1e-10, restart=60, maxiter=4)
    lam = 1.0
    while lam > 1e-3:
        fn = F(x + lam*dx)
        if np.linalg.norm(fn) < nf: break
        lam /= 2
    x = x + lam*dx; f = fn; print(f" NK it {it}: |F| {np.linalg.norm(f):.3e} (lam {lam}, gmres info {info})", flush=True)
    if np.linalg.norm(f) < 1e-12: break
# independent check: strong residual at MID nodes (Chebyshev interpolation), relative to sup |advection-scale|
Ak = unpack(x)
from numpy.polynomial import chebyshev as C
def at(r):
    xx = 2*(r-a)/(b-a) - 1
    V = np.array([C.chebval(xx, np.eye(Nr)[q]) for q in range(Nr)])   # Lagrange via Chebyshev? use barycentric instead
    return V
w_bary = (-1.0)**j*np.r_[0.5, np.ones(Nr-2), 0.5]
def lag(r, q=0):
    # barycentric Lagrange weights at r for nodes rn (derivatives via differentiation matrices applied to nodal values)
    diff = r - rn
    if np.min(np.abs(diff)) < 1e-12: L = (np.abs(diff) < 1e-12).astype(float); return L
    L = (w_bary/diff); L = L/L.sum(); return L
res = []
for r in [rn[k_] for k_ in range(2, Nr-2)][::2] + [0.5*(rn[k_]+rn[k_+1]) for k_ in range(2, Nr-3)][::2]:
    L = lag(r); P = []
    Bm = colsB(r)
    Ader = [np.stack([np.exp(-1j*k*Om/UC*(r-a))*((L*np.exp(1j*k*Om/UC*(rn-a))) @ (DpK[k][q] @ Ak[k])) for k in range(K+1)]) for q in range(5)]
    for d in range(5):
        v = sum(comb(d, q)*(Ader[q] @ Bm[d-q]) for q in range(d+1))
        full = np.zeros((2*K+1, NT), complex); full[K:] = v; full[:K] = np.conj(v[1:][::-1]); P.append(full)
    R = hres.residual(P, r, K, Om, nu, NT, base=base_d(r))
    ux = np.abs(hres.residual([q*0 for q in P], r, K, Om, nu, NT, base=base_d(r))).max()
    zeta0 = -(P[2] + P[1]/r)   # rough scale
    dth2=lambda f: np.fft.ifft(-(np.fft.fftfreq(NT,1/NT))**2*np.fft.fft(f,axis=-1),axis=-1)
    zt=-(P[2]+P[1]/r+dth2(P[0])/r**2)
    res.append((r, np.abs(R).max(), np.abs(R[K]).max()/np.abs(zt[K]).max(), np.abs(R[K+1]).max()/np.abs(zt[K+1]).max()))
sc = max(1e-300, np.abs(f).max())
print(" mid-node strong residual / max|zeta_k| (k=0 | k=1):", " ".join(f"r{r:.0f}:{r0:.1e}|{r1:.1e}" for r, _, r0, r1 in res))
