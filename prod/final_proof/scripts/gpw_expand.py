# 45_GP_WIENER: finite-order expansion of the wall-drift second-order term T - T0 in the mode-Wiener envelope class,
# with a near/far split of the expanded drift.  FLOAT (INDICATIVE) evaluation of the PROVED chain of 45 §1-§3.
# Usage: python3 gpw_expand.py [Omega] [K] [G ...]      e.g.  python3 gpw_expand.py 0.42 287 2 5 11.22 20   (~20-60 s per (K,G))
#
# Identity (45 §1):  T = s L1^{-1} d ,  L1^{-1} g = G g - L1^{-1} P G g,  P G g = g' + h'  (near / far part of the flux)
#   T - T0 = -sum_{n=1}^{N-1} s G g_n  (+/-) ...   bounded by
#   dq <= sum_{n=1}^{N-1} Slip(f_n^near) + [Slip(f_N^near) + M Xi(f_N^near)] + sum_{m=1}^{N} [Slip(f_m^far) + M Xi(f_m^far)]
#   M = Lam * Dfl/(1-qhat)   (40 §3 + 19 §3: the only place the theta-sup class enters)
# Envelopes (radial, r >= 1, per unit input Wiener amplitude S', t = s*y):
#   e_0 = e^{-b' y},  f_n = min(G y, C) e_n,  f_n^near = f_n 1{t < td} (n>=1; f_0 unsplit),  f_n^far = f_n - f_n^near,
#   e_{n+1}(x) = int |grad G_lam(x - z)| f_n^near(|z|) dz            (conv matrix, built once per s)
import sys, math, time
import numpy as np
from scipy.special import kve
argv = sys.argv[1:]
OM = float(argv[0]) if argv else 0.42
sys.argv = [sys.argv[0], str(OM)]
import drift2_bound as D40
nu = D40.nu; SQ = D40.SQ
kap = np.exp(1j*np.pi/4)

_x, _w = np.polynomial.legendre.leggauss(12)
edges = np.concatenate([[0.0], np.geomspace(1e-4, 45.0, 60)])
U = np.concatenate([(b-a)/2*_x + (a+b)/2 for a, b in zip(edges[:-1], edges[1:])])
WU = np.concatenate([(b-a)/2*_w for a, b in zip(edges[:-1], edges[1:])])
zz = kap*U
KG = U*np.abs(kve(1, zz))*np.exp(-zz.real)          # u|K1(kap u)|
KP = U*np.abs(kve(0, zz))*np.exp(-zz.real)          # u|K0(kap u)|
NPH = 360
PH = (np.arange(NPH) + 0.5)*np.pi/NPH
CPH = np.cos(PH)
T = np.concatenate([np.linspace(0, 2, 41), np.linspace(2, 40, 191)[1:], np.linspace(40, 200, 81)[1:]])
NT = len(T)

_mat = {}
def convmat(s, kern, rows=None):
    """ matrix A with (A f)_i = int k(|x_i - z|) f(|z|) dz, x_i at r = 1 + T_i/s, f piecewise-linear on T, 0 for t<0 or t>T[-1] """
    key = (round(s, 8), kern, rows is None)
    if key in _mat: return _mat[key]
    idx = range(NT) if rows is None else rows
    A = np.zeros((len(idx), NT))
    rho = U/s
    Kk = KG if kern == 'g' else KP
    pref = (1/(2*math.pi*nu*s)) if kern == 'g' else (1/(2*math.pi*nu*s*s))
    wu = pref*WU*Kk*(2*math.pi/NPH)                   # x (2 * pi/NPH) = int_0^{2pi} dphi via symmetric midpoint
    for a, i in enumerate(idx):
        rx = 1 + T[i]/s
        R = np.sqrt(rx*rx + rho[:, None]**2 + 2*rx*rho[:, None]*CPH[None, :])
        tz = (s*(R - 1)).ravel()
        wt = np.repeat(wu, NPH)
        ok = (tz >= 0) & (tz <= T[-1])
        tz, wt = tz[ok], wt[ok]
        j = np.clip(np.searchsorted(T, tz) - 1, 0, NT - 2)
        th = (tz - T[j])/(T[j+1] - T[j])
        np.add.at(A[a], j, wt*(1 - th)); np.add.at(A[a], j + 1, wt*th)
    _mat[key] = A
    return A

_dir = {}
def dirmat(s):
    key = round(s, 8)
    if key in _dir: return _dir[key]
    y = T/s; r = 1 + y
    wy = np.gradient(y)
    Ls = np.arange(1, int(8*s) + 400)
    M = np.zeros((len(Ls), NT))
    for a, l in enumerate(Ls):
        l = float(l)
        M[a] = (s + 2*l + 2)/(nu*s*s)*wy*(r*D40.Dpm(l, s, y) + l*D40.Dm(l, s, y))
    _dir[key] = (Ls, M)
    return _dir[key]

def slip(f, s):
    """ layer-amplitude gain of the free re-solve of a flux with mode-Wiener envelope f (45 §2, Lemma S) """
    Ag = convmat(s, 'g', rows=[0]); Ap = convmat(s, 'p', rows=[0])
    tr = float(Ag[0] @ f); a0 = (s + 2)*float(Ap[0] @ f)
    Ls, M = dirmat(s)
    dv = M @ f; i = int(np.argmax(dv))
    return max(tr + dv[i], a0), tr, dv[i], int(Ls[i]), a0

def Wy(y): return np.sqrt((2 + y)*(3 + 2*y))

_gp = {}
def Mconst(K, G, C):
    if K not in _gp: _gp[K] = D40.gp(K, 0.0)
    P1, qh = _gp[K]
    Dfl = P1/math.sqrt(nu*OM)
    lam = max(D40.Lam(D40.s_of(k), G, C, 0.0)[0] for k in [K, 2*K, 5*K])
    return lam*Dfl/(1 - qh), lam, Dfl, qh

def expand(K, G, C, N, td, M, sp_fac=1.0, s_fac=1.0):
    sK = D40.s_of(K); s = sK*s_fac; sp = sK*sp_fac
    y = T/s; cap = np.minimum(G*y, C)
    A = convmat(s, 'g')
    Xi = lambda f: np.max(Wy(y)*f)/math.sqrt(K*sp_fac**2)
    near = (T < td).astype(float)
    f0 = cap*np.exp(-SQ*sp*y)
    q1 = slip(f0, s)[0]
    e = A @ f0
    explicit = 0.0; far = 0.0; hist = []
    for n in range(1, N + 1):
        f = cap*e
        fn, ff = f*near, f*(1 - near)
        if ff.max() > 0: far += slip(ff, s)[0] + M*Xi(ff)
        sn = slip(fn, s)[0]
        term = sn + M*Xi(fn)                          # stop here: terminal bound for s L1^{-1} g_n
        hist.append((n, explicit + term + far, sn, M*Xi(fn), far))
        explicit += sn
        e = A @ fn
    best = min(hist, key=lambda h: h[1])
    return q1, best, hist

def best_dq(K, G, C=1.3, N=8, tds=(2, 3, 5, 8, 12, 20, 40, 1e9), **kw):
    M, lam, Dfl, qh = Mconst(K, G, C)
    out = None
    for td in tds:
        q1, b, hist = expand(K, G, C, N, td, M, **kw)
        if out is None or b[1] < out['dq']:
            out = dict(dq=b[1], N=b[0], td=td, q1=q1, M=M, lam=lam, Dfl=Dfl, qh=qh, hist=hist, parts=b)
    return out

if __name__ == "__main__":
    K = int(argv[1]) if len(argv) > 1 else 287
    Gs = [float(g) for g in argv[2:]] or [2.0, 5.0, 11.22, 20.0]
    t0 = time.time()
    s = D40.s_of(K)
    A = convmat(s, 'g')
    i80 = int(np.searchsorted(T, 80))
    print("self-test s=%.2f: (A 1)(t=80)/(int u|K1| /(nu s)) = %.4f (target ~1; int u|K1| = %.4f, 30's pi is an upper bound)"
          % (s, (A @ np.ones(NT))[i80]/(D40.Mg/(nu*s)), D40.Mg))
    print("matrix build %.1f s" % (time.time() - t0))
    for G in Gs:
        o = best_dq(K, G)
        q30 = 4.36*G/(K*OM)
        print("K=%d G=%.2f C=1.3 Om=%.2f | M=Lam*Dfl/(1-qhat)=%.1f (Lam %.2f, Dfl %.2f, qhat %.3f) | first order (envelope) %.4f vs 30: %.4f"
              % (K, G, OM, o['M'], o['lam'], o['Dfl'], o['qh'], o['q1'], q30))
        for h in o['hist']:
            print("     N=%d  dq_N=%.4g   [last explicit slip %.3g, terminal M*Xi %.3g, far pieces %.3g]" % h)
        print("  => best dq=%.4g at N=%d, t_delta=%g ;  q30+dq = %.4g   (%.0f s)" % (o['dq'], o['N'], o['td'], q30 + o['dq'], time.time() - t0))
