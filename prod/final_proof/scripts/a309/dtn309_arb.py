"""309 (a): validated enclosure of the r = R row-B DtN tables and an a posteriori residual bound of the DECLARED row B
on exact Oseen exterior solutions (python-flint arb/acb).

Exterior solutions (gal_bc.exact_dtn docstring): om = e^{lam x} W, W = sum_n c_n K_n(mu r) e^{in th}; column-normalised by
K^_n (unitary P), their trace pairs at R in m-space are
    Phi = A,   Phi' = Bm + A G,   A_mn = I^_{|m-n|}(lam R),  Bm = lam/2 (I^_{|m-n-1|} + I^_{|m-n+1|}),  G = diag mu K_n'(mu R)/K_n(mu R).
Declared row B (per mode):  exact: R (om_r - X om), X = L(k, Om) U_r^T (float tables, rcond 1e-15)
                            symbol: R-ring operator of gal_bc.Closure.symbol (resummed), DFT on 2M+1 points.
Residual of the declared row on the exterior field with coefficients v:  rowB(A v, (Bm + A G) v) =: R E v.
  (1) TABLES: arb enclosures of I^_j(lam R) (j <= 2M+2) and G_n (n <= M) vs the float tables used by gal_bc.
  (2) VISIBLE-SUBSPACE BOUND: for traces om = U_r a in the numerically visible range (S_i >= tau S_0, float SVD of A
      converted exactly to arb), v = V_r S_r^{-1} a satisfies A v = U_r a + Delta a with Delta enclosed, and
          |row B defect| <= R ||E V_r S_r^{-1}||_F |a|   (rigorous, arb; ||.||_2 <= ||.||_F).
      So on visible traces r_DtN <= R*eps_vis*|om| with eps_vis := ||E V_r S_r^-1||_F (and the trace is within ||Delta|| |a|
      of an exact exterior trace).
  (3) The INVISIBLE part (trace components outside range U_r, upstream weight <= ~ e^{-2 lam R} relative) is NOT bounded
      here: ||E A^{-1}|| on it is of size 1/S_min (float floor ~1e-20; true ~e^{-2 lam R}).  OPEN (orbit input: the
      upstream exterior amplitude of the core continuation).
usage: GAL_DTN_CACHE=<dir> python3 dtn309_arb.py MODE(exact|symbol) M R [k=0] [Omega=0.472] [tau=1e-6]"""
import sys, os, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'gal'))
os.environ.setdefault('GAL_DTN_CACHE', os.path.join(os.environ.get('TMPDIR', '/tmp'), 'dtn309cache'))
import gal_bc as gb
from flint import arb, acb, arb_mat, acb_mat, ctx
ctx.prec = 160
mode = sys.argv[1] if len(sys.argv) > 1 else 'symbol'
M = int(sys.argv[2]) if len(sys.argv) > 2 else 24
R = float(sys.argv[3]) if len(sys.argv) > 3 else 300.0
k = int(sys.argv[4]) if len(sys.argv) > 4 else 0
Om = float(sys.argv[5]) if len(sys.argv) > 5 else 0.472
tau = float(sys.argv[6]) if len(sys.argv) > 6 else 1e-6
Re = 65.0
N = 2*M + 1
lamA = arb(65)/4; RA = arb(repr(R)); x = lamA*RA
lam = Re/4
t0 = time.time()

# ---- (1) tables
Ih_a = [arb(j).__class__(0) for j in range(2*M + 3)]
ex = (-x).exp()
Ih_a = [x.bessel_i(arb(j))*ex for j in range(2*M + 3)]
Ih_f = gb._ive_table(lam*R, 2*M + 2)
errI = max(abs(Ih_a[j] - arb(float(Ih_f[j]))).upper().mid().__float__() for j in range(2*M + 3))
nuA = arb(2)/65
lamE = acb(0, 1)*k*arb(repr(Om))
mu = (lamA*lamA + 2*lamA*lamE).sqrt()
if mu.real < 0: mu = -mu
z = mu*RA
G_a = []
for n in range(M + 1):
    Kn = z.bessel_k(acb(n)); Kp = -(z.bessel_k(acb(n - 1)) + z.bessel_k(acb(n + 1)))/2
    G_a.append(mu*Kp/Kn)
xb = gb._ExactBasis.get(M, R, Re, 1e-15)
g_f, _ = xb.logderiv(k, Om)
errG = max((abs(G_a[n] - acb(complex(g_f[n])))/abs(G_a[n])).upper().mid().__float__() for n in range(M + 1))
print(f"[tables] M={M} R={R:g} k={k} Om={Om}: max|I^_j(arb) - float| <= {errI:.3e} (j<=2M+2);  "
      f"max rel|G_n(arb) - float| <= {errG:.3e} (n<=M)   [{time.time()-t0:.1f}s]", flush=True)

# ---- matrices in arb/acb
n = np.arange(-M, M + 1)
def Ihm(d): return Ih_a[abs(int(d))]
A = acb_mat(N, N); Bm = acb_mat(N, N)
for i in range(N):
    for j in range(N):
        d = n[i] - n[j]
        A[i, j] = Ihm(d)
        Bm[i, j] = lamA*(Ihm(d - 1) + Ihm(d + 1))/2
Gd = [G_a[abs(int(m))] for m in n]
# visible subspace from the float SVD of A (as used / as test vectors)
Af = Ih_f[np.abs(n[:, None] - n[None, :])]
U, S, Vh = np.linalg.svd(Af)
rv = int((S >= tau*S[0]).sum())
W = Vh[:rv].T/S[:rv]                     # N x rv  (V_r S_r^-1)
PERMODE = os.environ.get('PERMODE')        # e.g. "0,1,4,16,64": single exterior modes e_n (mr_study-type test)
if PERMODE:
    sel = [int(v) for v in PERMODE.split(',')]
    W = np.zeros((N, len(sel))); U = np.zeros((N, N))
    for c_, nn in enumerate(sel): W[M + nn, c_] = 1.0
    rv = len(sel); U = Af @ W              # Delta := 0 by construction
Wa = acb_mat([[acb(float(W[i, j])) for j in range(rv)] for i in range(N)])
Ua = acb_mat([[acb(float(U[i, j])) for j in range(rv)] for i in range(N)])
AW = A*Wa
Delta = AW - Ua
GW = acb_mat([[Gd[i]*Wa[i, j] for j in range(rv)] for i in range(N)])
om, omr = AW, Bm*Wa + A*GW                # exterior trace pairs (columns) of v = V_r S_r^-1 e_j
print(f"[visible] rank(tau={tau:g}) = {rv} of N={N}; S_0={S[0]:.3e}, S_r={S[rv-1]:.3e}   [{time.time()-t0:.1f}s]", flush=True)

def frob_upper(Mx):
    s = arb(0)
    for i in range(Mx.nrows()):
        for j in range(Mx.ncols()):
            s += abs(Mx[i, j])**2
    return float(s.sqrt().upper())

if mode == 'exact':
    cl = gb.Closure(M, R, Re, dtn='exact')
    Lf = cl.exact_factor(k, Om); Urf = cl.exact_basis().Ur
    La = acb_mat([[acb(complex(Lf[i, j])) for j in range(Lf.shape[1])] for i in range(N)])
    UrTa = acb_mat([[acb(float(Urf[j, i])) for j in range(N)] for i in range(Urf.shape[1])])
    E = omr - La*(UrTa*om)                  # om_r - X om   (row B / R)
    print(f"[exact] declared rank r = {Urf.shape[1]}", flush=True)
else:
    cl = gb.Closure(M, R, Re, dtn='symbol')
    q2, tsin, rs, Rm, _ = cl.symbol(k, Om)
    # symbol quantities recomputed in acb (exact formulas of Closure.symbol)
    th = [2*arb.pi()*b/N for b in range(N)]
    t = lamA/mu; j2 = 1 - 1/z
    q2a = [z*(t*th_.cos() - 1) - acb(1)/2 + j2/(8*z) + j2*(z*t*t*th_.sin()**2/2 + (t/2)*th_.cos()) for th_ in th]
    tsa = [j2*t*th_.sin() for th_ in th]
    rsa = [1/(1 - q) for q in q2a]
    Rma = [j2*(z - (z*z + arb(int(m))**2).sqrt()) for m in n]
    errS = max(max(abs(q2a[b] - acb(complex(q2[b]))).upper().mid().__float__() for b in range(N)),
               max(abs(Rma[i] - acb(complex(Rm[i]))).upper().mid().__float__() for i in range(N)))
    print(f"[symbol] max |symbol(arb) - float| <= {errS:.3e}", flush=True)
    F = acb_mat([[(acb(0, 1)*int(n[i])*th[b]).exp() for i in range(N)] for b in range(N)])        # to_ring
    Fi = acb_mat([[(acb(0, -1)*int(n[i])*th[b]).exp()/N for b in range(N)] for i in range(N)])    # from_ring
    imom = acb_mat([[acb(0, 1)*int(n[i])*om[i, j] for j in range(rv)] for i in range(N)])
    Rmom = acb_mat([[Rma[i]*om[i, j] for j in range(rv)] for i in range(N)])
    Fo, Fr, Fim, FRm = F*om, F*omr, F*imom, F*Rmom
    g = acb_mat([[rsa[b]*(RA*Fr[b, j] - q2a[b]*Fo[b, j] - tsa[b]*Fim[b, j] - FRm[b, j]) for j in range(rv)] for b in range(N)])
    E = (Fi*g)*(1/RA)                       # so that row B = R * E
eps = frob_upper(E)
omrn = frob_upper(omr); omrl = float(sum((abs(omr[i, j])**2 for i in range(N) for j in range(rv)), arb(0)).sqrt().lower())
print(f"[{mode}] eps_vis := ||E V_r S_r^-1||_F <= {eps:.4e}   (row-B defect per unit visible trace = R*eps = {R*eps:.4e});"
      f"  ||Delta||_F <= {frob_upper(Delta):.3e};  relative to ||om_r||_F (>= {omrl:.3e}): {eps/omrl:.3e}   [{time.time()-t0:.1f}s]")
# per-column profile (largest few)
if PERMODE:
    for c_, nn in enumerate(sel):
        e_ = float(sum((abs(E[i, c_])**2 for i in range(N)), arb(0)).sqrt().upper())
        o_ = float(sum((abs(omr[i, c_])**2 for i in range(N)), arb(0)).sqrt().lower())
        w_ = float(sum((abs(om[i, c_])**2 for i in range(N)), arb(0)).sqrt().lower())*lam
        print(f"  exterior mode n={nn}: |E e_n| <= {e_:.3e}; |om_r e_n| >= {o_:.3e} (rel {e_/o_:.3e}); lam|om e_n| >= {w_:.3e} (rel {e_/w_:.3e})")
cols = sorted(((abs(float(sum((abs(E[i, j])**2 for i in range(N)), arb(0)).sqrt().upper())), j) for j in range(rv)), reverse=True)[:5]
print("  largest visible-direction defects |E w_j| (j = singular index):", ", ".join(f"j={j}: {v:.3e}" for v, j in cols))
