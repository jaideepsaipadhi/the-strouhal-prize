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
NQ = int(os.environ.get('NQ', str(2*Nr)))
xg, wg = np.polynomial.legendre.leggauss(NQ); rq = a + (b-a)*(xg+1)/2; wq = wg*(b-a)/2
wb_ = (-1.0)**j*np.r_[0.5, np.ones(Nr-2), 0.5]
def interp_row(r):
    d_ = r - rn
    if np.min(np.abs(d_)) < 1e-13: return (np.abs(d_) < 1e-13).astype(float)
    L = wb_/d_; return L/L.sum()
IQ = np.array([interp_row(r) for r in rq])
Bd = [colsB(r) for r in rn]; Nb = Bd[0][0].shape[0]
BQ = [colsB(r) for r in rq]
# orthonormal test functions per node (theta quadrature weights 2pi/NT)
Tst = []
for i in range(Nr):
    Q, _ = np.linalg.qr(Bd[i][0].T); Tst.append(Q.conj().T)
TQ = []
for B_ in BQ:
    Q, _ = np.linalg.qr(B_[0].T); TQ.append(Q.conj().T)
def base_d(r):
    th_ = th; f = [r - 2 + 1/r, 1 - 1/r**2, 2/r**3, -6/r**4, 24/r**5]
    return [fq*np.sin(th_) for fq in f]
BASE = [base_d(r) for r in rn]
BASEQ = [base_d(r) for r in rq]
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
def psiQ(Ak):
    Ader = [np.stack([IQ @ (DpK[k][q] @ Ak[k]) * np.exp(-1j*k*Om/UC*(rq-a))[:, None] / 1.0 for k in range(K+1)]) for q in range(5)]
    # DpK already carries e^{ph(rn-a)}; IQ interpolates the SMOOTH part, so strip/reapply the phase:
    return Ader
def F(x):
    Ak = unpack(x)
    rows = []
    for q_ in range(5): pass
    # smooth parts at nodes for each derivative order, then interpolate and re-apply phase at rq
    sm = [np.stack([np.exp(1j*k*Om/UC*(rn-a))[:, None]*(DpK[k][q] @ Ak[k]) for k in range(K+1)]) for q in range(5)]
    for iq, r in enumerate(rq):
        ph = np.exp(-1j*np.arange(K+1)*Om/UC*(r-a))[:, None]
        P = []
        for d in range(5):
            v_ = sum(comb(d, q)*((ph*np.einsum('j,kjb->kb', IQ[iq], sm[q])) @ BQ[iq][d-q]) for q in range(d+1))
            full = np.zeros((2*K+1, NT), complex); full[K:] = v_; full[:K] = np.conj(v_[1:][::-1]); P.append(full)
        R = hres.residual(P, r, K, Om, nu, NT, base=BASEQ[iq])
        rows.append((TQ[iq] @ R[K:].T).T*np.sqrt(2*np.pi/NT*wq[iq]))
    P0 = psi_all(Ak)
    WBC = 30.0
    for (ii, d, dat) in ((0, 0, DA[0]), (0, 1, DA[1]), (Nr-1, 0, DB[0])):
        rows.append(WBC*(Tst[ii] @ (P0[ii][d][K:] - dat).T).T*np.sqrt(2*np.pi/NT))
    ii = Nr-1; r_ = rn[ii]; p = P0[ii]; d2 = lambda f: np.fft.ifft(-(np.fft.fftfreq(NT,1/NT))**2*np.fft.fft(f,axis=-1),axis=-1)
    z1 = -(p[3] + p[2]/r_ - p[1]/r_**2 + d2(p[1])/r_**2 - 2*d2(p[0])/r_**3)
    rows.append(WBC*(Tst[ii] @ (z1[K:]*r_**2).T).T*np.sqrt(2*np.pi/NT))
    return np.concatenate([np.asarray(q_).reshape(-1) for q_ in rows]).view(float).copy()
N = 2*(K+1)*Nr*Nb
x = np.zeros(N); t0 = time.time(); f = F(x); te = time.time()-t0
print(f"n={n} m0={m0} FM={FM} Nb={Nb} unknowns(real)={N}  one F eval {te:.3f}s  |F0| {np.linalg.norm(f):.3e}", flush=True)
import hres_b
def Fb(X, bc_only=False):
    """batched F: X (B, N) real -> (B, Nrow)"""
    Bn = X.shape[0]; Ak = X.view(complex).reshape(Bn, K+1, Nr, Nb)
    sm = [np.stack([np.exp(1j*k*Om/UC*(rn-a))[None, :, None]*(DpK[k][q] @ Ak[:, k]) for k in range(K+1)], 1) for q in range(5)]
    rows = []
    def full_(v_):
        fl = np.zeros((Bn, 2*K+1, NT), complex); fl[:, K:] = v_; fl[:, :K] = np.conj(v_[:, 1:][:, ::-1]); return fl
    for iq, r in enumerate([] if bc_only else rq):
        ph = np.exp(-1j*np.arange(K+1)*Om/UC*(r-a))[None, :, None]
        loc = [ph*np.tensordot(sm[q], IQ[iq], axes=([2],[0])) for q in range(5)]
        P = [full_(sum(comb(d, q)*(loc[q] @ BQ[iq][d-q]) for q in range(d+1))) for d in range(5)]
        R = hres_b.residual_b(P, r, K, Om, nu, NT, base=BASEQ[iq])
        rows.append((R[:, K:] @ TQ[iq].T)*np.sqrt(2*np.pi/NT*wq[iq]))
    WBC = 30.0
    def nodefield(ii):
        ph = np.exp(-1j*np.arange(K+1)*Om/UC*(rn[ii]-a))[None, :, None]
        loc = [ph*sm[q][:, :, ii] for q in range(5)]
        return [full_(sum(comb(d, q)*(loc[q] @ Bd[ii][d-q]) for q in range(d+1))) for d in range(5)]
    PA = nodefield(0); PB = nodefield(Nr-1)
    for (P_, d, dat, ii) in ((PA, 0, DA[0], 0), (PA, 1, DA[1], 0), (PB, 0, DB[0], Nr-1)):
        rows.append(WBC*((P_[d][:, K:] - dat[None]) @ Tst[ii].T)*np.sqrt(2*np.pi/NT))
    r_ = rn[-1]; p = PB; d2 = lambda f: np.fft.ifft(-(np.fft.fftfreq(NT,1/NT))**2*np.fft.fft(f,axis=-1),axis=-1)
    z1 = -(p[3] + p[2]/r_ - p[1]/r_**2 + d2(p[1])/r_**2 - 2*d2(p[0])/r_**3)
    rows.append(WBC*((z1[:, K:]*r_**2) @ Tst[-1].T)*np.sqrt(2*np.pi/NT))
    out = np.concatenate([q_.reshape(Bn, -1) for q_ in rows], 1)
    return out.view(float).reshape(Bn, -1)
f = Fb(x[None])[0]
print(f"check batched F vs F: {np.abs(f - F(x)).max():.2e}", flush=True)
Nrow = f.size; CH = int(os.environ.get('CH', '64'))
for it in range(int(os.environ.get('GNIT', '6'))):
    t0 = time.time(); J = np.empty((Nrow, N)); tt = 1.0
    for c0 in range(0, N, CH):
        c1_ = min(N, c0+CH); E_ = np.zeros((c1_-c0, N)); E_[np.arange(c1_-c0), np.arange(c0, c1_)] = tt
        J[:, c0:c1_] = ((Fb(x[None] + E_) - Fb(x[None] - E_))/(2*tt)).T      # exact for quadratic F
    dx = np.linalg.lstsq(J, -f, rcond=None)[0]
    lam = 1.0; nf = np.linalg.norm(f)
    while lam > 1e-3:
        fn = Fb((x + lam*dx)[None])[0]
        if np.linalg.norm(fn) < nf: break
        lam /= 2
    x = x + lam*dx; f = fn
    print(f" GN it {it}: |F| {np.linalg.norm(f):.3e} lam {lam} ({time.time()-t0:.1f}s)", flush=True)
    if lam == 1.0 and it > 0 and abs(np.linalg.norm(f) - nf) < 1e-6*nf: break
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
