# 40_WALL_DRIFT2: bound for the second-order wall-loop term  T - T0 = s( G P L1^{-1} d ),  P = div(U .).
# FLOAT (INDICATIVE) evaluation of the PROVED chain of 40 §2-§4.   Usage: python3 drift2_bound.py [Omega]   (~1-3 min)
#   chain:  dq(K) <= [ G_A * Xi_eta(K) * Dfl_eta(K)/(1-qhat_eta(K)) ] * sup_{k>=K} Lam_eta(k)
#   Lam(k) = G_A*(Trace(s)+N0(s)) + Dir(s; G_A, C_A, eta*s_K)          (slip of the free re-solve of the flux U*omega1)
import sys, math
import numpy as np
from scipy.special import kv, kve, ive
from scipy.integrate import quad
nu = 2.0/65.0
OM = float(sys.argv[1]) if len(sys.argv) > 1 else 0.42
SQ = math.sqrt(2.0)/3.0
kap = np.exp(1j*np.pi/4)
Bal, al = 8.81880913, 0.75
def s_of(k, Om=None): return math.sqrt(abs(k)*(Om or OM)/nu)

# ---------------- s-independent kernel constants (1-D quadrature, float) ----------------
def f1(r): return abs(kv(1, kap*r))
def f0(r): return abs(kv(0, kap*r))
def fpp(r):
    z = kap*r; return abs(kap**2*(kv(0, z) + kv(1, z)/z))
Mg  = quad(lambda r: r*f1(r), 0, 80, limit=400)[0]                    # int|g| (should be <= pi)
M2  = quad(lambda r: r*r*f1(r), 0, 80, limit=400)[0]                  # int |g||zeta|
Lg  = quad(lambda r: r*r*math.sqrt((fpp(r)**2 + (f1(r)/r)**2)/2), 0, 80, limit=400, points=[1e-6, 1e-3, 0.1])[0]
m0  = quad(lambda r: r*r*f0(r), 0, 80, limit=400)[0]                  # int |G_lambda||z| (x 2pi nu s^3)
print("Omega=%.3f  kernel constants: int|g|=%.4f (pi=%.4f)  M2=%.4f  Lg=%.4f  m0=%.4f" % (OM, Mg, math.pi, M2, Lg, m0))

# ---------------- majorants of 30 §2 ----------------
def rho_low(n, s, t): return np.where(n == 0, (s*t)**2/(s*t + 4.0), (n - 1) + SQ*s*t)
def Qn(n, s, y):
    a, b = n - 1.0, SQ*s
    out = s*s*(y/b - (a/b**2)*np.log((a + b*(1+y))/(a + b)))
    return np.where(n == 1, s*s*y/b, out)
def Dm(n, s, y):  return (1+y)**(-n)*np.minimum(2.0, Qn(n, s, y))
def Dpm(n, s, y):
    g = np.minimum(np.exp(-SQ*s*y), (1+y)**(-n))
    return n/(1+y)*Dm(n, s, y) + g*s*s*(1+y)/rho_low(n, s, 1+y)
def tail_sq(N, x):   # sum_{n>N} n^2 x^n  and sum_{n>N} x^n   (closed form)
    A = x**(N+1)*((N+1)**2 - (2*N*N + 2*N - 1)*x + N*N*x*x)/(1 - x)**3
    return A, x**(N+1)/(1 - x)

y = np.concatenate([np.geomspace(1e-8, 1e-2, 500), np.geomspace(1e-2, 3e3, 1500)[1:]])
wy = np.gradient(y); r = 1 + y
psi = ((1 + r)*np.sqrt(1 + 2*r))**-0.5          # L2(dtheta/2pi) mean of 1/W on the circle of radius r (exact)
def wnorm(s):
    """ sqrt(2 sum_{n>=1} w_n^2) for w^theta and w^r, per y  (Parseval over n != 0);  n > N by the closed-form tail"""
    N = int(8*s) + 400
    out = np.zeros_like(y)
    ch = 200
    St = np.zeros_like(y); Sr = np.zeros_like(y)
    for n0 in range(1, N + 1, ch):
        n = np.arange(n0, min(n0 + ch, N + 1))[:, None].astype(float)
        Rn = s + 2*n + 2
        St += np.sum((Rn*n*Dm(n, s, y[None, :])/(nu*s*s))**2, axis=0)
        Sr += np.sum((Rn*r[None, :]*Dpm(n, s, y[None, :])/(nu*s*s))**2, axis=0)
    x = (1/(1 + y))**2
    A, B = tail_sq(N, x)
    St += (6*y/nu)**2*A                       # w^th_n <= 6 n y q^n / nu        (n > N >= s+2)
    Sr += 2*(6/nu)**2*(y*y*A + r**4*B)         # w^r_n  <= (6/nu) q^n (n y + r^2)
    return np.sqrt(2*St), np.sqrt(2*Sr)
_wcache = {}
def Lam(s, GA, CA, loc):
    """per unit sup W e^{loc y}|omega1| of the source harmonic: trace + n=0 + Dirichlet"""
    A = M2/(nu*s*s); Bl = Lg/(nu*s)
    tr = min(math.sqrt(2*math.pi*A*Bl), Bal*(2*A)**(1 - al)*Bl**al)
    n0 = (s + 2)*m0/(nu*s**3)
    key = round(s, 6)
    if key not in _wcache: _wcache[key] = wnorm(s)
    wt, wr = _wcache[key]
    D = np.sum(wy*(wt + wr)*np.minimum(GA*y, CA)*psi*np.exp(-loc*y))
    return GA*(tr + n0) + D, GA*tr, GA*n0, D

# ---------------- weighted GP kernel (19 radial majorant x e^{eta r}) ----------------
_x, _w = np.polynomial.legendre.leggauss(40)
def _grid(R):
    e = np.concatenate([[0], np.geomspace(1e-7, R, 80)])
    rr = np.concatenate([(b-a)/2*_x + (a+b)/2 for a, b in zip(e[:-1], e[1:])])
    ww = np.concatenate([(b-a)/2*_w for a, b in zip(e[:-1], e[1:])]); return rr, ww
def radial(g, l, eta, G0, C0):
    c = np.sqrt(g)/2; kp = np.sqrt(1j + g/4); a = kp.real
    if a - c - eta <= 0.02: return [np.inf]*3
    rr, wr = _grid(45.0/(a - c - eta))
    E = np.exp((c - a)*rr)
    K0 = kve(0, kp*rr); K1 = kve(1, kp*rr); i0 = ive(0, c*rr); i1 = ive(1, c*rr)
    A = c**2*abs(K0)**2 + abs(kp*K1)**2; B = 2*c*np.real(K0*np.conj(kp*K1))
    m1 = rr*np.sqrt(np.maximum(i0*(A*i0 - B*i1), 0))*E
    W = (1 + 1.5*l*rr)*np.exp(eta*rr)
    return [np.sum(m1*W*wr), np.sum(m1*W*np.minimum(G0*l*rr, 2*C0)*wr)]
def gp(K, eta, C0=1.5, G0=2.5, Co=0.25, Om=None):
    Om = Om or OM
    l = math.sqrt(nu/(K*Om)); gk = C0**2/(nu*K*Om)
    P1 = 0; qh = 0
    for g in np.linspace(0, gk, 12):
        M1, H = radial(g, l, eta, G0, C0)
        P1 = max(P1, M1); qh = max(qh, (H + Co*M1)/math.sqrt(nu*K*Om))
    return P1, qh

def Xi(K, eta):
    """sup_{k'>=K} sup_y W e^{eta s_K y} y e^{-b' y} / sqrt(k')   (W^2 <= (2+y)(3+2y)); worst k' = K"""
    sK = s_of(K); best = 0
    for kp in [K, 1.5*K, 3*K, 10*K]:
        b = SQ*s_of(kp) - eta*sK
        yy = np.linspace(1e-6, 60/b, 20000)
        best = max(best, np.max(np.sqrt((2+yy)*(3+2*yy))*yy*np.exp(-b*yy))/math.sqrt(kp))
    return best

def run(K, GA, CA, eta, qt_cap=None, verbose=False):
    sK = s_of(K)
    P1, qh = gp(K, eta)
    if qt_cap is not None: qh = qt_cap
    if qh >= 1: return None
    Dfl = P1/math.sqrt(nu*OM)
    first = GA*Xi(K, eta)*Dfl/(1 - qh)                  # ||omega1||_{X_eta} per unit S'
    lam = 0; parts = None
    for k in [K, 2*K, 5*K, 20*K]:
        L = Lam(s_of(k), GA, CA, eta*sK)
        if L[0] > lam: lam, parts = L[0], L
    return dict(K=K, eta=eta, P1=P1, qhat=qh, Dfl=Dfl, Xi=Xi(K, eta), first=first, Lam=lam, parts=parts, dq=first*lam)

if __name__ == "__main__":
    CA = 1.3
    print("\n(A) building blocks at K=287, G_A=10, C_A=1.3")
    for eta in [0.0, 0.05, 0.1, 0.15, 0.2]:
        o = run(287, 10.0, CA, eta)
        if o is None: print("  eta=%.2f: qhat>=1" % eta); continue
        print("  eta=%.2f  P1*=%.3f qhat=%.3f Dfl=%.2f Xi=%.3e | ||w1||/S'=%.4f | Lam=%.3f (trace %.3f, n0 %.4f, Dir %.3f) | dq=%.4f"
              % (eta, o['P1'], o['qhat'], o['Dfl'], o['Xi'], o['first'], o['Lam'], o['parts'][1], o['parts'][2], o['parts'][3], o['dq']))
    print("\n(B) dq table: rows G_A, cols K; entry = min over eta in {0,.05,.1,.15,.2} (eta used)  [q from 30: 4.36 G/(K Om)]")
    for GA in [2.0, 5.0, 10.0, 11.22, 20.0]:
        row = []
        for K in [287, 392, 1000, 3000]:
            best = None
            for eta in [0.0, 0.05, 0.1, 0.15, 0.2]:
                o = run(K, GA, CA, eta)
                if o and (best is None or o['dq'] < best['dq']): best = o
            q = 4.36*GA/(K*OM)
            row.append("K=%4d: dq=%.3g(eta %.2f) q=%.3f tot=%.3f" % (K, best['dq'], best['eta'], q, q + best['dq']))
        print(" G_A=%5.2f | " % GA + " | ".join(row))
    print("\n(C) eta=0 (19's proved L1 bound, no localisation) for reference, G_A=5,10:")
    for GA in [5.0, 10.0]:
        for K in [287, 392, 1000, 3000]:
            o = run(K, GA, CA, 0.0)
            print("  G_A=%4.1f K=%4d dq=%.3g  Lam=%.3f  first=%.4f" % (GA, K, o['dq'], o['Lam'], o['first']))
