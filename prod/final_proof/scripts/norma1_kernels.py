# 12_NORM_A1 -- INDICATIVE float computations for the k != 0 velocity-form norms.
# (1) time-harmonic Oseen tensor via the unsteady-Stokes (heat-Leray) kernel:
#       E_lam(z) = int_0^inf e^{-lam t} K(z - t e1, t) dt,  K_ij = delta_ij Gam - d_i d_j Psi,  Lap Psi = Gam,
#       Gam = e^{-r^2/4nu t}/(4 pi nu t),  Psi'(r) = (1 - e^{-r^2/4nu t})/(2 pi r).
#     Check: lam = 0 reproduces 07's grad(Oseen tensor).
# (2) k-uniform majorant M(z) = int_0^inf |grad K(z - t e1, t)|_F dt  (|e^{-lam t}| = 1 for lam in iR);
#     c_M = sup_{|z|>=1} W^2 M,  c0_M = sup_{|z|<1} nu|z| M.
# (3) true c_{E,k} = sup W^2 |grad E_lam| for a few k (oscillatory t-integral).
# (4) mu_k := |k| int |G_lam| W dz,  G_lam = e^{a z1} K0(q r)/(2 pi nu), q = sqrt(a^2 + i k Omega/nu).
# Usage: python3 norma1_kernels.py [part]   (parts: check, maj, ek, mu; default all). Float only.
import numpy as np, sympy as sp, sys, time
from scipy.special import kv, kve
nu = 2/65; a = 1/(2*nu)

# ---- symbolic grad K (3-tensor d_k K_ij), Cartesian in (x, y) at fixed t ----
x, y, t = sp.symbols('x y t', real=True)
r = sp.sqrt(x**2 + y**2); u = r**2/(4*nu*t)
Gam = sp.exp(-u)/(4*sp.pi*nu*t)
f = (1 - sp.exp(-u))/(2*sp.pi*r)          # Psi'(r)
dPsi = [x*f/r, y*f/r]
X = [x, y]
K = [[(Gam if i == j else 0) - sp.diff(dPsi[j], X[i]) for j in range(2)] for i in range(2)]
gK = [sp.diff(K[i][j], X[k]) for i in range(2) for j in range(2) for k in range(2)]
Kf = sp.lambdify((x, y, t), [K[i][j] for i in range(2) for j in range(2)], 'numpy')
gKf = sp.lambdify((x, y, t), gK, 'numpy')

# composite Gauss-Legendre panels on [0, T]
gl_x, gl_w = np.polynomial.legendre.leggauss(24)
def panels(z1, z2, extra_dense=False):
    """break points for the t-integral: clustered around t = z1 (the wake passage) and near 0."""
    w = np.sqrt(4*nu*max(abs(z1), 1.0)) + abs(z2)
    br = [0.0]
    c = z1 if z1 > 0 else 0.0
    # geometric grid around c
    offs = w*np.concatenate([[0], np.geomspace(1e-3, 1e4, 60)])
    pts = np.unique(np.clip(np.concatenate([c - offs, c + offs, np.geomspace(1e-4, 1e6, 80)]), 0, None))
    pts = pts[pts <= 1e6 + max(c, 0)]
    if extra_dense:  # oscillation: refine so each panel <= 1 unit of t for t < 3000
        fine = np.arange(0, min(pts[-1], 400.0), 0.5)
        pts = np.unique(np.concatenate([pts, fine]))
    return pts

def tnodes(pts):
    A, B = pts[:-1], pts[1:]
    tt = (0.5*(B-A)[:, None]*(gl_x[None, :]+1) + A[:, None]).ravel()
    ww = (0.5*(B-A)[:, None]*gl_w[None, :]).ravel()
    return tt, ww

def gradE_lam(z1, z2, lam, majorant=False, dense=False):
    pts = panels(z1, z2, dense); tt, ww = tnodes(pts)
    tt = np.maximum(tt, 1e-300)
    g = np.array(gKf(z1 - tt, z2*np.ones_like(tt), tt), dtype=float)   # (8, n)
    if majorant:
        return (np.sqrt((g**2).sum(0))*ww).sum()
    ph = np.exp(-lam*tt)
    return (g*ph*ww).sum(1)            # complex 8-vector

def W2(z1, z2):
    rr = np.hypot(z1, z2); return (1+rr)*(1+rr-z1)

def part_check():
    sys.path.insert(0, '/root/cyl/prod/final_proof/scripts')
    _av = sys.argv; sys.argv = sys.argv[:1]
    import oseen_cE as O
    sys.argv = _av
    print("[check] lam=0 heat-Leray time integral vs 07 closed form (grad E, Frobenius)")
    for (z1, z2) in [(0.97, 0.25), (3.0, -2.0), (50.0, 2.0), (-20.0, 5.0), (200.0, 0.0), (0.0, 30.0)]:
        v = gradE_lam(z1, z2, 0.0).real
        d1, d2 = O.gradE(np.array([z1]), np.array([z2]))
        ref = np.array([d1[0][0], d2[0][0], d1[1][0], d2[1][0], d1[2][0], d2[2][0], d1[3][0], d2[3][0]])
        # our ordering: (i,j,k) -> d_k K_ij ; ref ordering E11,E12,E21,E22 each (d1,d2)
        print("  z=(%7.2f,%6.2f)  |gradE| int=%.6e  closed=%.6e  maxdiff=%.2e" % (z1, z2, np.linalg.norm(v), np.linalg.norm(ref), np.abs(v-ref).max()))

def wake_grid(rs, nth_uni=40, nw=30):
    out = []
    for rr in rs:
        ws = np.linspace(0, 8, nw)
        th1 = 2*np.arcsin(np.minimum(1, ws/np.sqrt(2*a*rr+1e-300)))
        th = np.unique(np.concatenate([th1, np.linspace(0, np.pi, nth_uni)]))
        for T in th:
            out.append((rr*np.cos(T), rr*np.sin(T)))
    return out

def part_maj():
    t0 = time.time()
    rs = np.geomspace(1, 1e4, 41)
    best = (0, None); prof = {}
    for (z1, z2) in wake_grid(rs):
        m = gradE_lam(z1, z2, 0, majorant=True); val = W2(z1, z2)*m
        rr = round(np.hypot(z1, z2), 6)
        prof[rr] = max(prof.get(rr, 0), val)
        if val > best[0]: best = (val, (z1, z2))
    print("[maj] c_M = sup_{|z|>=1} W^2 M = %.4f at z=(%.3f,%.3f)  (07: c_E=8.34 for the signed k=0 kernel)" % (best[0], *best[1]))
    for rr in (1.0, 10.0, 100.0, 1000.0, 1e4):
        k = min(prof, key=lambda q: abs(q-rr)); print("      r=%8.1f  max_theta W^2 M = %.4f" % (k, prof[k]))
    # local constant
    b0 = 0
    for rr in np.geomspace(1e-3, 1, 25):
        for T in np.linspace(0, np.pi, 41):
            z1, z2 = rr*np.cos(T), rr*np.sin(T)
            b0 = max(b0, nu*rr*gradE_lam(z1, z2, 0, majorant=True))
    print("[maj] c0_M = sup_{|z|<1} nu|z| M = %.4f   (07: c0=0.175 for the signed kernel; Stokeslet limit 1/2pi=%.4f)" % (b0, 1/(2*np.pi)))
    print("[maj] time %.1fs" % (time.time()-t0))

def part_ek(Om=0.48):
    t0 = time.time()
    rs = np.geomspace(1, 100, 9); ks = (1, 3, 10, 30); best = {k: 0 for k in ks}
    for (z1, z2) in wake_grid(rs, nth_uni=10, nw=8):
        pts = panels(z1, z2, True); tt, ww = tnodes(pts); tt = np.maximum(tt, 1e-300)
        g = np.array(gKf(z1 - tt, z2*np.ones_like(tt), tt), dtype=float)*ww
        for k in ks:
            v = (g*np.exp(-1j*k*Om*tt)).sum(1); best[k] = max(best[k], W2(z1, z2)*np.linalg.norm(v))
    for k in ks:
        print("[ek] k=%2d Omega=%.2f  sup_{1<=|z|<=100} W^2|grad E_lam| = %.4f" % (k, Om, best[k]))
    print("[ek] time %.1fs" % (time.time()-t0))

def mu_k(k, Om):
    q = np.sqrt(a*a + 1j*k*Om/nu); kap = q.real - a
    # polar integral; r up to 40/kap, theta clustered at 0 (wake width ~ 1/sqrt(a r))
    Rmax = max(60.0/kap, 50.0)
    rr = np.concatenate([np.geomspace(1e-6, 1, 200)[:-1], np.geomspace(1, Rmax, 3000)])
    tot = 0.0
    # theta grid in s-variable
    for i in range(len(rr)-1):
        rm = 0.5*(rr[i]+rr[i+1]); dr = rr[i+1]-rr[i]
        wth = 1/np.sqrt(a*max(rm, 1e-3))
        th = np.concatenate([np.linspace(0, min(np.pi, 12*wth), 60)[:-1], np.linspace(min(np.pi, 12*wth), np.pi, 60)])
        z1 = rm*np.cos(th)
        # |e^{a z1} K0(q r)| computed as |K0(q r) e^{q r}| * e^{a z1 - Re(q) r}
        K = np.abs(kve(0, q*rm))*np.exp(a*z1 - q.real*rm)
        Wz = np.sqrt((1+rm)*(1+rm-z1))
        integ = K*Wz/(2*np.pi*nu)
        tot += 2*np.trapezoid(integ, th)*rm*dr
    return abs(k)*tot, kap

def part_mu():
    t0 = time.time()
    print("[mu] mu_k = |k| int |G_lam| W  (inverse on the ik m data part; Z-cost /Omega absorbed: u = ik G*m)")
    for Om in (0.45, 0.48, 0.52):
        row = []
        for k in (1, 2, 3, 5, 8, 12, 20, 30, 40):
            m, kap = mu_k(k, Om); row.append("k=%d:%.1f(kap=%.4f)" % (k, m, kap))
        print("  Omega=%.2f  " % Om + "  ".join(row))
    # heuristic closed form check at k=1: Gamma(3/2) kap^{-3/2} * |k|
    m, kap = mu_k(1, 0.48); print("  closed-form heuristic k=1 Om=.48: |k|*Gamma(3/2)*kap^-1.5 = %.1f vs quad %.1f" % (0.886227*kap**-1.5, m))
    print("[mu] time %.1fs" % (time.time()-t0))


def part_mubound():
    """rigorous-in-structure majorant: |K0(w)| <= K0(Re w) (integral rep K0(w)=int_0^inf e^{-w cosh s} ds),
    and K0(x) <= sqrt(pi/2x) e^{-x} (DLMF 10.40(ii), l=1, a_1(0)=-1/8 <0). Hence
    |G_lam(z)| <= (2 pi nu)^{-1} sqrt(pi/(2 alpha r)) e^{-kappa r - a s},  s = r - z1, alpha = Re q, kappa = alpha - a.
    mubar_k := |k| int of that majorant times W.  Theta integral done in closed-ish form by quadrature (float)."""
    from scipy.integrate import quad
    print("[mubar] majorant of mu_k (float quadrature of an explicit elementary integrand)")
    for Om in (0.45, 0.52):
        row = []
        for k in (1, 2, 3, 5, 10, 20, 40):
            q = np.sqrt(a*a + 1j*k*Om/nu); al = q.real; kap = al - a
            def inner(rm):
                g = lambda th: np.exp(-a*rm*(1-np.cos(th)))*np.sqrt((1+rm)*(1+rm*(1-np.cos(th))))
                w = 1/np.sqrt(a*max(rm, 1e-6)); c = min(np.pi, 20*w)
                return 2*(quad(g, 0, c, limit=200)[0] + (quad(g, c, np.pi, limit=200)[0] if c < np.pi else 0))
            F = lambda rm: np.sqrt(np.pi/(2*al*rm))*np.exp(-kap*rm)*inner(rm)*rm/(2*np.pi*nu)
            Rm = 80/kap
            br = [0, 1e-3, 1, 10, 100, 1000, 1e4, 1e5]; br = [b for b in br if b < Rm] + [Rm]
            tot = sum(quad(F, br[i], br[i+1], limit=400)[0] for i in range(len(br)-1))
            row.append("k=%d:%.1f" % (k, k*tot))
        print("  Omega=%.2f  " % Om + "  ".join(row))

if __name__ == "__main__":
    parts = sys.argv[1:] or ['check', 'maj', 'mu', 'ek', 'mubound']
    for p in parts: globals()['part_' + p]()
