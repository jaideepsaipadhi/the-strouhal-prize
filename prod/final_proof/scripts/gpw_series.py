# 45_GP_WIENER: Wiener-in-angle Neumann expansion of the wall-drift second-order term.
#   T - T0 = -s G P L1^{-1} d,   L1^{-1} = sum_{n<N} G(-PG)^n + L1^{-1}(-PG)^N   (right resolvent expansion)
#   explicit terms t_n = s G P G (PG)^n d  : bounded in the mode-Wiener class with y-profiles (45 §2-§3)
#   remainder  R_N = s G P L1^{-1} (PG)^N d : 40's sup route (Lambda, D_fl/(1-qhat)) on data (PG)^N d
# FLOAT (INDICATIVE).  Usage: python3 gpw_series.py [Omega] [Chat]      (~2-5 min)
import sys, math
import numpy as np
from scipy.special import kv
OM = float(sys.argv[1]) if len(sys.argv) > 1 else 0.42
CH = float(sys.argv[2]) if len(sys.argv) > 2 else 2.0      # Chat: angular-Wiener sup of U (cap); 1e9 = no cap
sys.argv = sys.argv[:2]
import drift2_bound as D
nu = D.nu; SQ = D.SQ
kap = np.exp(1j*np.pi/4)

# u-quadrature (scaled distance u = s|zeta|), alpha-quadrature on [0,pi] (x2 by symmetry)
def _gl(edges, n):
    x, w = np.polynomial.legendre.leggauss(n); U = []; Wt = []
    for a, b in zip(edges[:-1], edges[1:]):
        U.append((b-a)/2*x + (a+b)/2); Wt.append((b-a)/2*w)
    return np.concatenate(U), np.concatenate(Wt)
uu, wu = _gl([0, 0.05, 0.3, 1, 3, 8, 16, 30, 55], 24)
k1u = np.abs(kv(1, kap*uu))*uu/(2*np.pi)          # |grad G| in scaled units x u (Jacobian)
aa, wa = _gl([0, np.pi/4, np.pi/2, 3*np.pi/4, np.pi], 16); wa = 2*wa
KMASS = np.sum(k1u*wu)*np.sum(wa)                 # int |grad G_lambda| * nu s  (compare pi)
TG = np.linspace(0, 140, 1401)                    # t = s y grid for profiles

def Mop(phi, s, G, C):
    """ out(t_x) = int int k1(u) u  min(G t_z/s, C) phi(t_z) du dalpha   (exact disc geometry, U=0 inside disc) """
    out = np.empty_like(TG)
    f = np.minimum(G*TG/s, C)*phi
    ca = np.cos(aa)
    for i0 in range(0, len(TG), 200):
        tx = TG[i0:i0+200][:, None, None]
        r = 1 + tx/s; rho = uu[None, :, None]/s
        tz = s*(np.sqrt(r*r + 2*r*rho*ca[None, None, :] + rho*rho) - 1)
        val = np.interp(np.clip(tz, 0, None), TG, f, right=0.0)*(tz > 0)
        out[i0:i0+200] = np.einsum('iua,u,a->i', val, k1u*wu, wa)
    return out

_DT = {}
def _dtab(s):
    key = round(s, 9)
    if key not in _DT:
        y = TG/s; wy = np.gradient(y); r = 1 + y
        N = int(8*s) + 400
        n = np.arange(1, N+1)[:, None].astype(float)
        yy = np.maximum(y[None, :], 1e-12)
        A = (r*D.Dpm(n, s, yy) + n*D.Dm(n, s, yy))*wy[None, :]*((s + 2*n + 2)/(nu*s*s))
        _DT.clear(); _DT[key] = A
    return _DT[key]
def dir_coef(s, f):
    """ sup_n (|R_n|/(nu s^2)) int (r Dpm_n + |n| Dm_n) f(y) dy  over n = 1..8s+400 ;  f given on y = TG/s """
    I = _dtab(s) @ f
    j = int(np.argmax(I)); return I[j], j + 1

def slipcoef(phi, s, G, C):
    """ C[phi]: per unit Wiener mass of omega (profile phi), bound on sum_n |a_n| of s(G div(U omega)) """
    f = np.minimum(G*TG/s, C)*phi                 # flux profile, in y
    trace = Mop(phi, s, G, C)[0]/(nu*s)
    dcoef, nb = dir_coef(s, f)
    n0 = 2*(1 + 2/s)/(nu*s)*np.max(f)
    return max(trace + dcoef, n0), trace, dcoef, n0, nb

def series(K, G, C=CH, Nmax=8, sfac=1.0, verbose=True):
    s = D.s_of(K)*sfac
    phi = np.exp(-SQ*TG)                         # 21 §3.4 layer profile (source k'=K)
    P1, qh = D.gp(K, 0.0); Dfl = P1/math.sqrt(nu*OM)
    lam = max(D.Lam(D.s_of(k), G, 1.3, 0.0)[0] for k in [K, 2*K, 5*K])
    Wy = np.sqrt((2 + TG/s)*(3 + 2*TG/s))
    q1 = slipcoef(phi, s, G, C)
    rows = []; expl = 0.0; best = None
    for N in range(0, Nmax+1):
        f = np.minimum(G*TG/s, C)*phi
        XiN = np.max(Wy*f)/math.sqrt(K)                    # ||(PG)^N d||_Y per S', with the (1/(nu s))^N already in phi
        rem = lam*Dfl/(1 - qh)*XiN
        tot = expl + rem
        rows.append((N, expl, rem, tot))
        if best is None or tot < best[3]: best = (N, expl, rem, tot)
        if N == Nmax: break
        phi = Mop(phi, s, G, C)/(nu*s)                     # profile of (G P)^{N+1} omega_L'
        c = slipcoef(phi, s, G, C)
        expl += c[0]                                       # t_N = s G P [ (GP)^{N+1} omega_L' ]
    if verbose:
        print("K=%d s=%.1f G=%.2f Chat=%.3g | qhat=%.3f Dfl=%.2f Lam=%.2f | q_W=%.4f (trace %.4f dir %.4f n0 %.4f, n*=%d) vs 30: %.4f"
              % (K, s, G, C, qh, Dfl, lam, q1[0], q1[1], q1[2], q1[3], q1[4], 4.36*G/(K*OM)))
        for r_ in rows: print("   N=%d  explicit=%.4g  remainder=%.4g  dq<=%.4g" % r_)
    return q1[0], best

if __name__ == "__main__":
    print("Omega=%.2f  kernel mass nu s int|gradG| = %.5f (pi=%.5f)" % (OM, KMASS, math.pi))
    from multiprocessing import Pool
    jobs = [(K, G) for G in [2.0, 5.0, 11.22] for K in [287, 400, 600, 900]]
    def one(a):
        import io, contextlib
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf): q, b = series(a[0], a[1], Nmax=5)
        return a, q, b, buf.getvalue()
    with Pool(2) as pool: out = pool.map(one, jobs)
    for a, q, b, txt in out: print(txt, end="")
    print("\nSUMMARY (Omega=%.2f, Chat=%.3g): q_W + dq  [dq, N*]   | with 30's q=4.36G/(K Om): q30 + dq" % (OM, CH))
    for a, q, b, txt in out:
        q30 = 4.36*a[1]/(a[0]*OM)
        print("  G=%5.2f K=%5d  q_W=%.4f dq=%.4g (N*=%d, explicit %.4g, rem %.4g)  q_W+dq=%.4f   q30+dq=%.4f"
              % (a[1], a[0], q, b[3], b[0], b[1], b[2], q + b[3], q30 + b[3]))
