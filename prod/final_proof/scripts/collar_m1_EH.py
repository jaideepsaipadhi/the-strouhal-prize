# 41: collar e-Hoelder constant E_H for the M^1 (e1-Oseen) model via the 31 §2.2 path lemma (FLOAT, INDICATIVE).
# Input: npz from collar_m1_kernel.py (nu_j(r,theta) = |k| ||grad^j G^O||_F, theta in [0,pi]).
# Gamma_grad(t; beta) = int_{t'>0} min(nu1(x-y) + nu1(x-y*), 2 t' mu2(d_y)) W_b(|x-y|) gain / min(1,t') dy
#   half-plane model, wall normal at angle beta to the drift e1 (beta scanned over [0, 2pi)),
#   nu1 direction-resolved (ray envelope, dilated by one theta cell), mu2 = direction-free ray envelope.
# E_H(beta) = sup_{delta<=1} (2 int_0^delta Ghat + delta Ghat(delta))/delta^alpha, Ghat = nonincreasing majorant on (0,3].
import numpy as np, sys, time, itertools, sympy as sp
from scipy.special import kv
al = 0.75; nu = 2/65
# ---- drift-free closed-form radial Frobenius norms (as 31 App. A; used for r > 60 far field) ----
_x, _y, _r = sp.symbols('x y r', positive=True); _f = sp.Function('f'); _F = sp.symbols('f1:5'); RAD = {}
for n in range(1, 5):
    for idx in itertools.product([0, 1], repeat=n):
        nx = idx.count(0)
        d = sp.diff(_f(sp.sqrt(_x**2+_y**2)), *([_x]*nx + [_y]*(n-nx))).subs(_y, 0).subs(_x, _r).doit()
        for j in range(4, 0, -1): d = d.subs(sp.Derivative(_f(_r), (_r, j)), _F[j-1])
        RAD[idx] = sp.lambdify(tuple(_F) + (_r,), d, 'numpy')
def velS(k, Om, rg):
    lam = 1j*k*Om; kap = np.sqrt(lam/nu); z = kap*rg; K0 = kv(0, z); K1 = kv(1, z)
    Kd = [K0, -K1, K0+K1/z, -K1-K0/z-2*K1/z**2, K0+2*K1/z+3*K0/z**2+6*K1/z**3]
    g = [kap**j*Kd[j]/(2*np.pi*nu) for j in range(5)]
    lnd = [np.log(rg), 1/rg, -1/rg**2, 2/rg**3, -6/rg**4]
    h = [(kap**j*Kd[j]+lnd[j])/(2*np.pi) for j in range(5)]
    T = lambda fd, n: {i: RAD[i](*fd[1:5], rg) for i in itertools.product([0, 1], repeat=n)}
    Tg1, Tg2, Th2, Th3, Th4 = T(g, 1), T(g, 2), T(h, 2), T(h, 3), T(h, 4)
    s = [0, 0, 0]
    for a in (0, 1):
        for b in (0, 1):
            s[0] = s[0] + abs((g[0] if a == b else 0) - Th2[(a, b)]/lam)**2
            for c in (0, 1):
                s[1] = s[1] + abs((Tg1[(c,)] if a == b else 0) - Th3[(a, b, c)]/lam)**2
                for d in (0, 1):
                    s[2] = s[2] + abs((Tg2[(c, d)] if a == b else 0) - Th4[(a, b, c, d)]/lam)**2
    return np.array([k*np.sqrt(v) for v in s])
Wb = lambda r: np.sqrt((1+r)*(1+2*r))

def load(fn):
    d = np.load(fn); rg, th, NU = d['rg'], d['th'], d['NU']
    return rg, th, NU

def envelopes(rg, NU):
    # ray envelope sup_{r'>=r}, then dilate by one theta cell (covers interpolation + circle rotation <= 0.021 rad)
    E = np.maximum.accumulate(NU[:, ::-1, :], axis=1)[:, ::-1, :]
    D = E.copy(); D[:, :, 1:] = np.maximum(D[:, :, 1:], E[:, :, :-1]); D[:, :, :-1] = np.maximum(D[:, :, :-1], E[:, :, 1:])
    return D

class Kern:
    def __init__(self, rg, th, D, j, rmax, farS=None):
        # farS = (rS, nuS_env, rho): beyond rg[-1] use rho * drift-free envelope (O = S(1 + O(1/(|lam| r))) far field)
        self.farS = farS
        self.lr = np.log(rg); self.th = th; self.L = np.log(D[j] + 1e-300); self.rmax = rmax
        # small-r power-law extrapolation per direction from the first two nodes
        self.p = (self.L[1] - self.L[0])/(self.lr[1] - self.lr[0])
        self.free = np.log(D[j].max(1) + 1e-300)           # direction-free envelope (log)
        self.pf = (self.free[1] - self.free[0])/(self.lr[1] - self.lr[0])
    def dirv(self, r, ang):
        a = np.abs(np.angle(np.exp(1j*ang)))                 # fold to [0,pi]
        it = np.clip(np.rint(a/(self.th[1]-self.th[0])).astype(int), 0, len(self.th)-1)
        lr = np.log(np.maximum(r, 1e-300))
        n = len(self.lr); pos = np.clip((lr - self.lr[0])/(self.lr[1]-self.lr[0]), 0, n-1)
        i0 = np.clip(np.floor(pos).astype(int), 0, n-2); w = pos - i0
        v = (1-w)*self.L[i0, it] + w*self.L[i0+1, it]
        v = np.where(lr < self.lr[0], self.L[0, it] + self.p[it]*(lr - self.lr[0]), v)
        return self._far(np.exp(v), r)
    def _far(self, v, r):
        if self.farS is not None:
            rS, nS, rho = self.farS
            v = np.where(r > np.exp(self.lr[-1]), rho*np.exp(np.interp(np.log(np.maximum(r, 1e-300)), np.log(rS), np.log(nS))), v)
        return v*(r <= self.rmax)
    def free_v(self, r):
        lr = np.log(np.maximum(r, 1e-300))
        v = np.interp(lr, self.lr, self.free)
        v = np.where(lr < self.lr[0], self.free[0] + self.pf*(lr - self.lr[0]), v)
        return self._far(np.exp(v), r)

ZMAX = 250.0
rr = np.geomspace(1e-7, ZMAX, 560); ph = np.linspace(0, 2*np.pi, 721)[:-1] + 1e-3
RR, PH = np.meshgrid(rr, ph, indexing='ij'); dA = (np.gradient(rr)*rr)[:, None]*(ph[1]-ph[0])

def Gam(t, K1, K2, beta, zmax=ZMAX, cmp=False):
    tau = RR*np.cos(PH); tp = t + RR*np.sin(PH); ok = (tp > 0) & (RR <= zmax); tp = np.where(ok, tp, 1)
    zs = np.hypot(tau, tp + t); ds = np.hypot(tau, np.maximum(t - tp, 0))
    # local x-y = (-tau, t-tp), x-y* = (-tau, t+tp); local e_y (inward normal) at angle beta to drift
    angd = np.arctan2(t - tp, -tau) + beta - np.pi/2
    angr = np.arctan2(t + tp, -tau) + beta - np.pi/2
    if cmp:
        f = lambda d: d*np.sqrt(np.clip(1 - d/99 - 1e-4, 0.97, 1))   # as 31 run1.py (shrink only |z|<=2)
        A = K1.dirv(f(RR), angd) + K1.dirv(f(zs)*0.99998, angr)
        B = 2*tp*1.0204*K2.free_v(f(ds))
        w = Wb(RR)*1.0051*1.0102
    else:
        A = K1.dirv(RR, angd) + K1.dirv(zs, angr); B = 2*tp*K2.free_v(ds); w = Wb(RR)
    g = np.where(tp <= 2, 1/np.sqrt(99), 1.0)
    return np.sum(ok*np.minimum(A, B)*w*g/np.minimum(1, tp)*dA)

tl = np.array([1e-4,3e-4,1e-3,3e-3,0.01,0.03,0.1,0.2,0.3,0.5,0.7,1.0,1.3,1.7,2.0,2.5,3.0])
def EH(G):
    Gh = np.maximum.accumulate(G[::-1])[::-1]                         # nonincreasing majorant on [t,3]
    B = (Gh[0]-Gh[1])/np.log(tl[1]/tl[0]); A = Gh[0]                 # log-extrapolation below 1e-4
    I0 = tl[0]*(A + B)                                                # int_0^{t0} (A + B ln(t0/t)) dt
    cum = I0 + np.concatenate([[0], np.cumsum(0.5*(Gh[1:]+Gh[:-1])*np.diff(tl))])
    m = tl <= 1.0
    v = (2*cum[m] + tl[m]*Gh[m])/tl[m]**al
    i = np.argmax(v)
    return v[i], tl[m][i], cum[m][-1], Gh[m][-1], B

if __name__ == "__main__":
    t0 = time.time(); fn = sys.argv[1]; nb = int(sys.argv[2]) if len(sys.argv) > 2 else 16
    cmp = len(sys.argv) > 3 and sys.argv[3] == 'cmp'
    zcut = float(sys.argv[4]) if len(sys.argv) > 4 else ZMAX       # 2.0 -> the |z|<=2 part used by the 31 §3 lemma
    rg, th, NU = load(fn); D = envelopes(rg, NU)
    k = float(fn.split('_k')[1].split('_')[0]); Om = float(fn.split('_Om')[1].split('_')[0])
    rS = np.geomspace(rg[-1]*0.5, 300, 400); VS = velS(k, Om, rS)
    envS = lambda v: np.maximum.accumulate(v[::-1])[::-1]
    m = rg >= rg[-1]*0.5
    rho = [max(1.0, float((D[j][m].max(1)/np.interp(rg[m], rS, envS(VS[j]))).max())) for j in range(3)]
    print("far-field ratio O/S on [r_max/2, r_max] (j=0,1,2):", np.round(rho, 4), flush=True)
    K1 = Kern(rg, th, D, 1, 300.0, (rS, envS(VS[1]), rho[1])); K2 = Kern(rg, th, D, 2, 300.0, (rS, envS(VS[2]), rho[2]))
    betas = np.linspace(0, 2*np.pi, nb, endpoint=False)
    res = []
    for b in betas:
        G = np.array([Gam(t, K1, K2, b, zmax=zcut, cmp=cmp) for t in tl])
        e = EH(G); res.append((b, *e)); np.save(fn.replace('.npz', '_G_b%d%s_z%g.npy' % (round(np.degrees(b)), '_cmp' if cmp else '', zcut)), np.array([tl, G]))
        print("beta=%5.1f deg  E_H=%8.1f at delta=%.3g  int0^1 Ghat=%7.1f  Ghat(1)=%6.1f  slope/e-fold=%6.1f | G(1e-4,1e-2,.1,1,3)=%s"
              % (np.degrees(b), *e, [round(float(np.interp(np.log(x), np.log(tl), G)), 1) for x in [1e-4, 1e-2, 0.1, 1, 3]]), flush=True)
    r = max(res, key=lambda z: z[1])
    print("MAX over beta: E_H=%.1f at beta=%.1f deg (delta=%.3g)   time %.1fs" % (r[1], np.degrees(r[0]), r[2], time.time()-t0))
