# gw_cw.py — 45 §2 / R1 mode-Wiener orbit data (List II #8), plus the orbit sups that no other script measures.
#   G_W := sum_{j,m} rho^|j| (1 + sqrt(|j|/KGP)) sup_r |d_r U^_{j,m}(r)|      (deciding threshold 3.95 at K_GP = 287, 45 §5)
#   C_W := sum_{j,m} rho^|j| (1 + sqrt(|j|/KGP)) sup_r |U^_{j,m}(r)|
# U = FULL orbit velocity (incl. the uniform stream; 45 R1: C_W >~ 1 already for e_1), polar components (u_r, u_theta),
# |U^_{j,m}| = sqrt(|u^_r|^2 + |u^_theta|^2); m = PHYSICAL theta-Fourier index (theta = phi - a(xi) sin phi; phi-coefficients
# are NOT admissible, 30 §5.3); d_r at fixed theta = e^{-xi} Dxt.  sup_r is taken on a Chebyshev-interpolated fine radial
# grid (REFINE x (N+1) points), so every number here is FLOAT / INDICATIVE (a grid sup, not an enclosure).
# Also prints (same caveat):
#   ||tau||_A cross-check (wall d_r u_theta, j,m Wiener sum; must match tau_wiener.py and satisfy G_W >= ||tau||_A),
#   G_A(40 true) := sum_j rho^|j| sup_x |grad U_j|_F   (40's datum; tau_wiener's ||tau||_A was only its proxy),
#   G_0 := sup_x |grad Ubar|_F (time mean, 19/40 ASSUMED 2.5), sup_{x,t} |grad U|_F,
#   C_0 := sup_x |Ubar| (ASSUMED 1.5), C_osc^W := sum_{j!=0} rho^|j| sup_x |U_j| (ASSUMED 0.25),
#   and the same sups restricted to r <= RLOC (default 1.5; 37's near-body local sups G, C_osc).
# Usage (cwd with the rdeal-patched spec_core.py importable):
#   python3 gw_cw.py ORBIT.npy N Np K [rho=1] [KGP=287] [REFINE=4] [MMAX=200] [RLOC=1.5]
# Memory ~ NT*Nx*F*16 B * few (N96/K8/F=2048: < 2 GB).  Time: ~1-3 min at N96/K8.
import sys, math
import numpy as np
sys.path.insert(0, '.'); sys.path.insert(1, '/root/cyl/prod')
import spec_core as sc
from numpy.polynomial import chebyshev as Ch

a = sys.argv
fn, N, Np, K = a[1], int(a[2]), int(a[3]), int(a[4])
rho = float(a[5]) if len(a) > 5 else 1.0
KGP = float(a[6]) if len(a) > 6 else 287.0
REF = int(a[7]) if len(a) > 7 else 4
MMAX = int(a[8]) if len(a) > 8 else 200
RLOC = float(a[9]) if len(a) > 9 else 1.5
S = sc.Spec(N, Np, K)
S.set_conj(on=False)
x = np.load(fn)
psi, om, D, Om, Re = S.unpack(x)
r = S.r[None, :, None]
# velocity (u_r, u_th) = (d_th psi / r, -d_r psi) with d_r = e^{-xi} d_xi|_theta
ur = S.Dth(psi)/r
ut = -S.Dxt(psi)/r
def dr(f): return S.Dxt(f)/r
def dth(f): return S.Dth(f)
# polar gradient (Frobenius): [[d_r u_r, (d_th u_r - u_th)/r], [d_r u_th, (d_th u_th + u_r)/r]]
g11 = dr(ur); g12 = (dth(ur) - ut)/r; g21 = dr(ut); g22 = (dth(ut) + ur)/r
NT = psi.shape[0]
jj = np.round(np.fft.fftfreq(NT, 1.0/NT)).astype(int)
H = lambda f: np.fft.fft(f, axis=0)/NT          # time harmonics (fft order)
Ur, Ut, R11, R12, R21, R22 = map(H, (ur, ut, g11, g12, g21, g22))
dUr, dUt = H(dr(ur)), H(dr(ut))
w = np.array([rho**abs(j)*(1 + math.sqrt(abs(j)/KGP)) for j in jj])
wA = np.array([rho**abs(j) for j in jj])

# ---- pointwise sups on the collocation grid (x = (xi, phi))
gF = lambda a_, b_, c_, d_: np.sqrt(np.abs(a_)**2 + np.abs(b_)**2 + np.abs(c_)**2 + np.abs(d_)**2)
Umod = np.sqrt(np.abs(Ur)**2 + np.abs(Ut)**2)                    # (NT, Nx, Np)
Gmod = gF(R11, R12, R21, R22)
loc = (S.r <= RLOC)
i0 = list(jj).index(0)
G_A_true = sum(wA[i]*Gmod[i].max() for i in range(NT))
G_A_loc = sum(wA[i]*Gmod[i][loc].max() for i in range(NT))
G0 = Gmod[i0].max(); G0loc = Gmod[i0][loc].max()
Gxt = gF(g11, g12, g21, g22).max()
C0 = Umod[i0].max(); C0loc = Umod[i0][loc].max()
CoscW = sum(wA[i]*Umod[i].max() for i in range(NT) if jj[i] != 0)
CoscWloc = sum(wA[i]*Umod[i][loc].max() for i in range(NT) if jj[i] != 0)

# ---- theta-Fourier modes at every collocation radius, then Chebyshev-refined sup_r
F = 2048; ph = 2*np.pi*np.arange(F)/F
kp = S.kp
Eint = np.exp(1j*np.outer(kp, ph))                               # phi-trig interpolant -> fine phi
ms = np.arange(-MMAX, MMAX + 1)
def theta_modes(f):
    """f: (NT, Nx, Np) complex harmonic field on the phi grid -> (NT, Nx, 2M+1) theta-Fourier coefficients."""
    c = np.fft.fft(f, axis=2)/Np                                 # phi coefficients
    out = np.zeros((NT, S.Nx, ms.size), complex)
    for i in range(S.Nx):
        ai = S.a[i]
        th = ph - ai*np.sin(ph); Th = 1 - ai*np.cos(ph)
        B = np.exp(-1j*np.outer(th, ms))*(Th/F)[:, None]          # (F, 2M+1)
        out[:, i, :] = (c[:, i, :] @ Eint) @ B
    return out
Mr, Mt, dMr, dMt = map(theta_modes, (Ur, Ut, dUr, dUt))
# Chebyshev interpolation in the radial variable (S.xi = L(1 - x)/2, x = Gauss-Lobatto nodes)
xn = 1 - 2*S.xi/S.L
xf = np.cos(np.pi*np.arange(REF*S.Nx)/(REF*S.Nx - 1))
V = Ch.chebvander(xn, S.N); Vf = Ch.chebvander(xf, S.N)
P = Vf @ np.linalg.solve(V, np.eye(S.Nx))                         # (Nf, Nx) exact polynomial interpolation
def rsup(A, B):
    Af = np.einsum('fi,jim->jfm', P, A); Bf = np.einsum('fi,jim->jfm', P, B)
    return np.sqrt(np.abs(Af)**2 + np.abs(Bf)**2).max(axis=1)     # (NT, 2M+1)
Gjm = rsup(dMr, dMt); Cjm = rsup(Mr, Mt)
G_W = float(np.sum(w[:, None]*Gjm)); C_W = float(np.sum(w[:, None]*Cjm))
G_W_rho1 = float(np.sum(Gjm))
tailG = float(np.sum(w[:, None]*Gjm[:, np.abs(ms) > MMAX - 10]))
tau_m = np.abs(dMt[:, 0, :])                                      # wall d_r u_theta modes (xi = 0 is the first node)
assert abs(S.xi[0]) < 1e-14
tauA = float(np.sum(wA[:, None]*tau_m))

print("file %s  N=%d Np=%d K=%d  rho=%.3f  K_GP=%g  Re=%.4f Om=%.6f St=%.6f D=%.6f" % (fn, N, Np, K, rho, KGP, Re, Om, Om/(2*np.pi), D))
print("per harmonic j: sum_m sup_r|d_r U_jm|, sum_m sup_r|U_jm|")
for i in np.argsort(jj):
    print("  j=%3d  %10.4f  %10.4f" % (jj[i], Gjm[i].sum(), Cjm[i].sum()))
print("G_W = %.4f   (deciding threshold 3.95 at K_GP = 287, 45 §5; closes at K_GP iff G_W <~ 3.95)" % G_W)
print("C_W = %.4f   (45 used the proxy 1.3)" % C_W)
print("   G_W without the (1+sqrt(|j|/K)) factor = %.4f ; |m| > %d tail of G_W = %.2e" % (G_W_rho1, MMAX - 10, tailG))
print("||tau||_A (wall, from the same modes) = %.4f   [cross-check vs tau_wiener.py; need G_W >= ||tau||_A]" % tauA)
print("G_A (40's true datum, sum_j rho^|j| sup_x|grad U_j|_F) = %.4f ; r <= %.2f: %.4f" % (G_A_true, RLOC, G_A_loc))
print("G_0 = sup|grad Ubar|_F = %.4f (ASSUMED 2.5) ; r <= %.2f: %.4f ; sup_{x,t}|grad U|_F = %.4f" % (G0, RLOC, G0loc, Gxt))
print("C_0 = sup|Ubar| = %.4f (ASSUMED 1.5) ; r <= %.2f: %.4f" % (C0, RLOC, C0loc))
print("C_osc^W = sum_{j!=0} rho^|j| sup|U_j| = %.4f (ASSUMED 0.25) ; r <= %.2f: %.4f" % (CoscW, RLOC, CoscWloc))
print("ALL VALUES FLOAT grid sups (INDICATIVE). Frobenius norm >= operator norm for grad (conservative).")
