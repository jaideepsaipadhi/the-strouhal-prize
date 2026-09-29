"""phase_street.py -- travelling-street phase removal (35_STREET_PHASE.md).

Convention (numpy / spec_core): f(x, tau) = sum_k f_k(x) e^{i k tau}, tau = Om t, harmonics from fft over the NT
time nodes (axis 0).  A street f(x1 - c t) has f_k ~ e^{-i k Om x1 / c}.  Phase removal:

    omega_k = e^{i k S(x)} w_k ,   psi_k = e^{i k S(x)} psit_k ,   S(x) = -(Om_S / c_s) g(x1)      (1)

g = entire ramp:  u = (x1 - x_on)/wd,  g = wd*(u(1+erf u)/2 + e^{-u^2}/(2 sqrt(pi))),  g' = (1+erf u)/2,
g'' = e^{-u^2}/(wd sqrt(pi)).   g ~ 0 upstream, g = x1 - x_on + O(e^{-u^2}) downstream.   0 <= g' <= 1.
S is even in y (depends on x1 only), real, k-independent.  (1) is spec_core's CONJ with Phi = -S.

Transformed operators (D_k := grad + i k grad S):
    Lap_k f = Lap f + 2 i k gradS.grad f + i k (Lap S) f - k^2 |gradS|^2 f
    Poisson_k:   Lap_k psit_k + w_k = 0
    Vort_k:      i k Om w_k + sum_{j+l=k} (D_j^perp psit_j).(D_l w_l) - nu Lap_k w_k = 0,   D^perp = (D_y, -D_x)
 and e^{ikS} (transformed row)_k == (physical row)_k exactly.

python3 phase_street.py test      # all tests, < 20 s
"""
import numpy as np
from scipy.special import erf

SQPI = np.sqrt(np.pi)


class StreetPhase:
    def __init__(self, Om_S=0.437, c_s=0.85, x_on=4.0, wd=1.5):
        self.Om_S, self.c_s, self.x_on, self.wd = float(Om_S), float(c_s), float(x_on), float(wd)
        self.kap = self.Om_S/self.c_s                       # |grad S| downstream = street wavenumber of k=1

    def g(self, x):
        u = (x - self.x_on)/self.wd
        return self.wd*(u*(1 + erf(u))/2 + np.exp(-u*u)/(2*SQPI))

    def g1(self, x): return (1 + erf((x - self.x_on)/self.wd))/2

    def g2(self, x):
        u = (x - self.x_on)/self.wd; return np.exp(-u*u)/(self.wd*SQPI)

    # S and its derivatives in Cartesian form
    def S(self, x, y=None): return -self.kap*self.g(x)
    def Sx(self, x, y=None): return -self.kap*self.g1(x)
    def lapS(self, x, y=None): return -self.kap*self.g2(x)

    # ---- on a spec_core grid (xi, phi) -> x1 = r cos theta
    def on_spec(self, sp):
        """returns S, Dxt S (= r d_r S), Dth S (= d_theta S) on (Nx, Np), analytic."""
        r = sp.r[:, None]; th = sp.theta
        x = r*np.cos(th); sx = self.Sx(x)
        return self.S(x), r*np.cos(th)*sx, -r*np.sin(th)*sx


# ---------------- conversion of spec_core node arrays (NT, Nx, Np), real ----------------
def kt_of(NT): return np.round(np.fft.fftfreq(NT, 1.0/NT)).astype(int)


def to_w(f_nodes, Sg):
    """physical time-node field -> demodulated time-node field (real).  w_k = e^{-ikS} f_k."""
    kt = kt_of(f_nodes.shape[0])
    H = np.fft.fft(f_nodes, axis=0)*np.exp(-1j*kt[:, None, None]*Sg[None])
    return np.real(np.fft.ifft(H, axis=0))


def from_w(w_nodes, Sg):
    kt = kt_of(w_nodes.shape[0])
    H = np.fft.fft(w_nodes, axis=0)*np.exp(1j*kt[:, None, None]*Sg[None])
    return np.real(np.fft.ifft(H, axis=0))


def x_to_w(sp, x, Sg):
    psi, om, D, Om, Re = sp.unpack(x)
    return sp.pack(to_w(psi, Sg), to_w(om, Sg), D, Om, Re)


def x_from_w(sp, xw, Sg):
    psi, om, D, Om, Re = sp.unpack(xw)
    return sp.pack(from_w(psi, Sg), from_w(om, Sg), D, Om, Re)


def S_apply_nodes(f):
    """Fix(S) symmetry on a field (NT, Nx, Np): (Sf)(tau, xi, phi) = -f(tau + pi, xi, -phi) (26 section 1)."""
    NT, _, Np = f.shape; kt = kt_of(NT)
    H = np.fft.fft(f, axis=0)*((-1.0)**np.abs(kt))[:, None, None]
    g = np.real(np.fft.ifft(H, axis=0))
    return -g[:, :, (-np.arange(Np)) % Np]


# ---------------- transformed interior rows on the spec_core grid (harmonic form) ----------------
class SpecOps:
    """complex, per-harmonic versions of spec_core's Dxt, Dth with the phase terms; phi products 3/2-dealiased."""
    def __init__(self, sp, SP):
        self.sp = sp; self.Sg, self.DxS, self.DtS = SP.on_spec(sp)

    def dph(self, f): return np.fft.ifft(1j*self.sp.kp*np.fft.fft(f, axis=-1), axis=-1)
    def Dxt(self, f): return self.sp.Dx @ f + self.sp.c*self.dph(f)
    def Dth(self, f): return self.dph(f)/self.sp.Th
    def Dxk(self, f, k): return self.Dxt(f) + 1j*k*self.DxS*f
    def Dthk(self, f, k): return self.Dth(f) + 1j*k*self.DtS*f

    def pprod(self, a, b):
        sp = self.sp; ip = sp.kp % sp.Npp
        def pad(f):
            P = np.zeros((f.shape[0], sp.Npp), complex); P[:, ip] = np.fft.fft(f, axis=-1)
            return np.fft.ifft(P, axis=-1)*sp.Npp/sp.Np
        q = np.fft.fft(pad(a)*pad(b), axis=-1)[:, ip]
        return np.fft.ifft(q, axis=-1)*sp.Np/sp.Npp

    def rows(self, psit_h, w_h, Om, Re, demod=True):
        """psit_h, w_h: dict k -> (Nx, Np) complex harmonic (|k| <= K, unnormalised like fft/NT not needed:
        pass harmonics normalised as fft(...)/NT).  Returns dict k -> (G_k, F_k) of spec_core's interior rows
        (G = r^2(Lap psi + om), F = nu Lap om - u.grad om - Om d_tau om) in the demodulated frame."""
        nu = 2.0/Re; K = max(psit_h); E2 = self.sp.E2[0]
        s = 1.0 if demod else 0.0
        Dx = lambda f, k: self.Dxk(f, s*k); Dt = lambda f, k: self.Dthk(f, s*k)
        px = {k: Dx(psit_h[k], k) for k in psit_h}; pt = {k: Dt(psit_h[k], k) for k in psit_h}
        wx = {k: Dx(w_h[k], k) for k in w_h}; wt = {k: Dt(w_h[k], k) for k in w_h}
        out = {}
        for k in psit_h:
            G = Dx(px[k], k) + Dt(pt[k], k) + E2*w_h[k]
            adv = 0
            for j in psit_h:
                l = k - j
                if abs(l) > K: continue
                adv = adv + self.pprod(pt[j], wx[l]) - self.pprod(px[j], wt[l])
            F = nu*(Dx(wx[k], k) + Dt(wt[k], k))/E2 - adv/E2 - 1j*k*Om*w_h[k]
            out[k] = (G, F)
        return out


def harmonics(f_nodes):
    NT = f_nodes.shape[0]; kt = kt_of(NT); H = np.fft.fft(f_nodes, axis=0)/NT
    return {int(k): H[q] for q, k in enumerate(kt)}


# ---------------- Cartesian (continuum) identity test ----------------
def cheb(n):
    x = np.cos(np.pi*np.arange(n + 1)/n); c = np.r_[2, np.ones(n - 1), 2]*(-1)**np.arange(n + 1)
    X = np.tile(x, (n + 1, 1)).T; dX = X - X.T
    D = np.outer(c, 1/c)/(dX + np.eye(n + 1)); D -= np.diag(D.sum(1)); return D, x


def cart_rows(psi_h, w_h, SP, X, Y, Dx, Dy, Om, nu, demod):
    """Poisson and vorticity rows per harmonic on a Cartesian tensor grid; demod: use D_k with gradS."""
    Sx = SP.Sx(X) if demod else 0*X; lS = SP.lapS(X) if demod else 0*X
    dx = lambda f: f @ Dx.T; dy = lambda f: Dy @ f
    Dk = lambda f, k: (dx(f) + 1j*k*Sx*f, dy(f))              # S depends on x only
    lapk = lambda f, k: dx(dx(f)) + dy(dy(f)) + 2j*k*Sx*dx(f) + 1j*k*lS*f - k*k*Sx**2*f
    K = max(psi_h); P, V = {}, {}
    D_ = {k: Dk(w_h[k], k) for k in w_h}; Pp = {k: Dk(psi_h[k], k) for k in psi_h}
    for k in psi_h:
        P[k] = lapk(psi_h[k], k) + w_h[k]
        adv = 0
        for j in psi_h:
            l = k - j
            if abs(l) > K: continue
            ux, uy = Pp[j][1], -Pp[j][0]
            adv = adv + ux*D_[l][0] + uy*D_[l][1]
        V[k] = 1j*k*Om*w_h[k] + adv - nu*lapk(w_h[k], k)
    return P, V


def test():
    import time, sys, os
    rng = np.random.default_rng(1)
    t0 = time.time(); ok = True
    SP = StreetPhase(Om_S=0.437, c_s=0.85, x_on=4.0, wd=1.5)
    # (T1) Cartesian continuum identity: e^{ikS} transformed rows == physical rows of e^{ikS} fields
    n = 72; D, x = cheb(n); a, b, c_, d = 3.0, 12.0, -3.0, 3.0
    xs = a + (b - a)*(x + 1)/2; ys = c_ + (d - c_)*(x + 1)/2
    Dx = D*2/(b - a); Dy = D*2/(d - c_)
    Y, X = np.meshgrid(ys, xs, indexing='ij')
    K = 3; ks = range(-K, K + 1)
    def fld(k, s):
        cf = rng.normal(size=4) + 1j*rng.normal(size=4)
        f = (cf[0] + cf[1]*X/10 + cf[2]*Y/3)*np.exp(-(Y - 0.5*s)**2/2 - (X - 7)**2/20) + cf[3]*0.1*np.exp(-Y**2/4)
        return f
    wt = {}; pt = {}
    for k in range(0, K + 1):
        wt[k] = fld(k, 1); pt[k] = fld(k, -1)
        if k == 0: wt[0] = wt[0].real + 0j; pt[0] = pt[0].real + 0j
        else: wt[-k] = np.conj(wt[k]); pt[-k] = np.conj(pt[k])
    Sg = SP.S(X)
    wp = {k: np.exp(1j*k*Sg)*wt[k] for k in ks}; pp = {k: np.exp(1j*k*Sg)*pt[k] for k in ks}
    P1, V1 = cart_rows(pp, wp, SP, X, Y, Dx, Dy, 0.437, 2/65, demod=False)
    P2, V2 = cart_rows(pt, wt, SP, X, Y, Dx, Dy, 0.437, 2/65, demod=True)
    e1 = max(np.abs(P1[k] - np.exp(1j*k*Sg)*P2[k]).max()/np.abs(P1[k]).max() for k in ks)
    e2 = max(np.abs(V1[k] - np.exp(1j*k*Sg)*V2[k]).max()/np.abs(V1[k]).max() for k in ks)
    print('T1 continuum identity (Cheb %d^2, K=%d): Poisson rel %.1e, vorticity rel %.1e' % (n, K, e1, e2))
    ok &= e1 < 1e-9 and e2 < 1e-9
    # spec_core grid tests
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, '/root/cyl/prod')
    import spec_core_patched as sc
    sp = sc.Spec(24, 33, 4); Sg, DxS, DtS = SP.on_spec(sp)
    NT = sp.NT; sh = (NT, sp.Nx, sp.Np)
    f = rng.normal(size=sh)
    # (T2) roundtrip
    e = np.abs(from_w(to_w(f, Sg), Sg) - f).max()/np.abs(f).max(); print('T2 roundtrip to_w/from_w: %.1e' % e); ok &= e < 1e-13
    xs_ = np.concatenate([rng.normal(size=2*sp.nf), [1.3, 0.437, 65.0]])
    e = np.abs(x_from_w(sp, x_to_w(sp, xs_, Sg), Sg) - xs_).max(); print('T2b roundtrip full state: %.1e' % e); ok &= e < 1e-12
    # (T3) sup norms per harmonic invariant
    Hf = np.fft.fft(f, axis=0); Hw = np.fft.fft(to_w(f, Sg), axis=0)
    e = np.abs(np.abs(Hf) - np.abs(Hw)).max()/np.abs(Hf).max(); print('T3 |f_k| = |w_k| pointwise: %.1e' % e); ok &= e < 1e-13
    # (T4) Fix(S) equivariance of the map
    e = np.abs(to_w(S_apply_nodes(f), Sg) - S_apply_nodes(to_w(f, Sg))).max()/np.abs(f).max()
    print('T4 M o Sym = Sym o M (Fix(S) equivariance): %.1e' % e); ok &= e < 1e-13
    # (T5) transformed interior rows == spec_core CONJ rows with Phi = -S (production code path)
    x = np.linspace(-1, 1, 1)
    r = sp.r[None, :, None]; th = sp.theta[None]
    tau = 2*np.pi*np.arange(NT)[:, None, None]/NT
    def smooth():
        cf = rng.normal(size=6)
        return sum(cf[m]*np.cos(m*tau + cf[5])*np.exp(-(np.log(r) - 1.5)**2)*np.cos((m % 3)*th + 0.3*m)/(1 + m)
                   for m in range(5)) * (1 - 1/r)**2
    psi_w, om_w = smooth(), smooth()
    xw = sp.pack(psi_w, om_w, 1.0, 0.437, 65.0)
    sp.CONJ = True; sp.Phi = -Sg; sp.Phi_xi = -DxS; sp.Phi_th = -DtS; sp.PhiL = -Sg[-1]
    G, F = sp.resid(xw, parts=True)
    Gh, Fh = harmonics(G), harmonics(F)
    ops = SpecOps(sp, SP)
    out = ops.rows(harmonics(psi_w), harmonics(om_w), 0.437, 65.0, demod=True)
    eg = max(np.abs(out[k][0] - Gh[k]).max() for k in out)/max(np.abs(Gh[k]).max() for k in out)
    ef = max(np.abs(out[k][1] - Fh[k]).max() for k in out)/max(np.abs(Fh[k]).max() for k in out)
    print('T5 SpecOps transformed rows vs spec_core CONJ(Phi=-S): G %.1e  F %.1e' % (eg, ef)); ok &= eg < 1e-11 and ef < 1e-11
    print('ALL PASS' if ok else 'FAILURES', '(%.1f s)' % (time.time() - t0))
    return ok


if __name__ == '__main__':
    import sys
    if len(sys.argv) > 1 and sys.argv[1] == 'test': sys.exit(0 if test() else 1)
    print(__doc__)
