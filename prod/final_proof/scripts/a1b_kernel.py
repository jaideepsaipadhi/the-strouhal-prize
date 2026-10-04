# 79_OUTER_EDGE_V2 §1: the Lemma 3' kernel constants at k != 0 (true time-harmonic Oseen kernel E_k).
# FLOAT, INDICATIVE (grid numerics with stated convergence checks; not interval arithmetic).
#
#   E_k = P G_lam,  lam = i*Om*k,  G_lam(z) = e^{a z1} K0(q r)/(2 pi nu),  q = sqrt(a^2 + lam/nu)   (12 §5.1)
#   E_k = G_lam I - dd Lap^{-1} G_lam,  and the Leray part is computed as
#     dd Lap^{-1} G_lam = FFT^{-1}[ xi xi/|xi|^2 FFT(G_res - M g_s) ] + M dd Psi_g + (dd Phi + dd K0(qr)/2pi)/(nu q^2)
#   with G_res = (e^{a z1} - 1) K0(q r)/(2 pi nu) (continuous at 0), g_s a unit Gaussian, M = mass of G_res
#   (so the FFT'd function has zero mass; periodic images decay like r^-3), and the two subtracted pieces in closed
#   form (Lap^{-1}[K0(qr)/(2 pi nu)] = (Phi + K0(qr)/2pi)/(nu q^2)).  For |z| > L/2 (outside the trusted part of the
#   periodic box) E_k = G_lam I - [M0 ddPhi - M1 d1 ddPhi + (M11 d11 + M22 d22) ddPhi / 2], moments of G_lam:
#   M0 = 1/lam, M1 = 1/lam^2, M11 = 2/lam^3 + 2 nu/lam^2, M22 = 2 nu/lam^2 (exact, from 1/m(xi) at xi = 0).
#
#   Lambda_R(k) = sup_{|x|>=100} W(x) || |E_k|_F(x - .) ||_{L2(98<=|y|<=100)}        (66 Lemma 3', per unit ||R_t||)
#   Lambda_c(k) = sup_{|x|>=100} W(x) max_{rho=98,99} || |E_k|_F(x - .) ||_{L2(|y|=rho)}   (circle terms, route (ii))
#   N_k = ||E_k||_{L2(R^2)} (Plancherel, exact 1-D quadrature) -- global check of the grid.
# Usage: python3 a1b_kernel.py [k1,k2,...] [--check] [--fine]      default k-list: all of KS (two calls < 10 min each:
#        'python3 a1b_kernel.py 1,2,4,8,16' and 'python3 a1b_kernel.py 32,64,128,256,400 --check')
import sys, time, json, os
import numpy as np, scipy.fft as sfft
from scipy.special import kve
from scipy import integrate
nu = 2/65; a = 1/(2*nu); Om = 0.42          # Om: lower end of the certified range (64 json); smaller Om = less screening
HERE = os.path.dirname(os.path.abspath(__file__))
KS = [1, 2, 4, 8, 16, 32, 64, 128, 256, 400]
BOX = {1: (512, 4096), 2: (512, 4096), 4: (256, 4096), 8: (128, 4096), 16: (64, 4096), 32: (32, 4096),
       64: (16, 4096), 128: (8, 4096), 256: (4, 4096), 400: (4, 4096)}     # half-width L, points N (h = 2L/N)

def W(x1, x2):
    r = np.hypot(x1, x2); return np.sqrt((1 + r)*(1 + r - x1))

def ddrad(Fp, Fpp, z1, z2, r):
    """d_i d_j of a radial function with F'(r), F''(r): (11, 12, 22)."""
    c = z1/r; s = z2/r; Fr = Fp/r
    return Fpp*c*c + Fr*(1 - c*c), (Fpp - Fr)*c*s, Fpp*s*s + Fr*(1 - s*s)

def ddPhi_n(z1, z2, a1, b2):
    """d1^a1 d2^b2 of Phi = log|z|/2pi, |alpha| >= 1: (1/2pi) Re[i^b (-1)^(n-1) (n-1)! zeta^-n]."""
    n = a1 + b2; zeta = z1 + 1j*z2
    from math import factorial
    return (1j**b2*(-1)**(n - 1)*factorial(n - 1)*zeta**(-n)).real/(2*np.pi)

class Kernel:
    def __init__(self, k, L=None, N=None, dtype=np.complex128):
        self.k = k; self.lam = 1j*Om*k; self.q = np.sqrt(a*a + self.lam/nu + 0j)
        L0, N0 = BOX[k] if k in BOX else (8, 4096)
        self.L = L or L0; self.N = N or N0; self.h = 2*self.L/self.N
        lam, q = self.lam, self.q
        self.mom = dict(M0=1/lam, M1=1/lam**2, M11=2/lam**3 + 2*nu/lam**2, M22=2*nu/lam**2)
        self._build(dtype)

    def G(self, z1, z2):
        """G_lam, closed form (kve-scaled, no overflow; Re q >= a)."""
        r = np.hypot(z1, z2); out = np.zeros(np.shape(r), complex)
        ex = a*z1 - self.q.real*r; m = (ex > -45) & (r > 0)
        w = self.q*r[m]; out[m] = kve(0, w)*np.exp(a*z1[m] - w)/(2*np.pi*nu); return out

    def far(self, z1, z2):
        """E_k for |z| >> support of the non-G part: G I - multipole of dd Lap^-1 G (4 moments)."""
        M = self.mom; G = self.G(z1, z2); out = []
        for (i, j) in ((1, 1), (1, 2), (2, 2)):
            d = lambda a1, b2: ddPhi_n(z1, z2, a1 + (i == 1) + (j == 1), b2 + (i == 2) + (j == 2))
            Lij = M['M0']*d(0, 0) - M['M1']*d(1, 0) + 0.5*(M['M11']*d(2, 0) + M['M22']*d(0, 2))
            out.append((G if i == j else 0) - Lij)
        return out

    def _build(self, dtype):
        N, h, q = self.N, self.h, self.q
        n = np.fft.fftfreq(N, 1/N)*h
        Z1, Z2 = np.meshgrid(n, n, indexing='ij'); R = np.hypot(Z1, Z2); R[0, 0] = 1.0
        # closed-form K0/K1 only where they are not negligible
        Gf = np.zeros((N, N), complex); Gr = np.zeros((N, N), complex)
        ex_w = a*Z1 - q.real*R; mw = ex_w > -45; mw[0, 0] = False
        w = q*R[mw]; k0 = kve(0, w)
        Gf[mw] = k0*np.exp(a*Z1[mw] - w)/(2*np.pi*nu)
        mc = (q.real*R < 45); mc[0, 0] = False
        wc = q*R[mc]; k0c = kve(0, wc)*np.exp(-wc); k1c = kve(1, wc)*np.exp(-wc)
        Gr[:] = Gf; Gr[mc] -= k0c/(2*np.pi*nu)
        # closed-form Leray part of the subtracted K0(qr)/(2 pi nu): (dd Phi + dd K0/2pi)/(nu q^2)
        Fp = np.zeros((N, N), complex); Fpp = np.zeros((N, N), complex)
        Rm = R[mc]
        Fp[mc] = (1/Rm - q*k1c)/(2*np.pi); Fpp[mc] = (-1/Rm**2 + q*q*k0c + q*k1c/Rm)/(2*np.pi)
        nm = ~mc; nm[0, 0] = False
        Fp[nm] = 1/(2*np.pi*R[nm]); Fpp[nm] = -1/(2*np.pi*R[nm]**2)
        cf = [x/(nu*q*q) for x in ddrad(Fp, Fpp, Z1, Z2, R)]
        del Fp, Fpp
        # zero-mass Gaussian correction
        s = max(4*h, 0.02*self.L); e = np.exp(-R**2/(2*s*s))
        Mres = Gr.sum()*h*h; Gr -= Mres*e/(2*np.pi*s*s); Gr[0, 0] = 0
        gp = (1 - e)/(2*np.pi*R); gpp = (-(1 - e) + (R**2/s**2)*e)/(2*np.pi*R**2)
        gc = ddrad(gp, gpp, Z1, Z2, R)
        del e, gp, gpp
        Gh = sfft.fft2(Gr.astype(dtype), workers=2); del Gr
        xi = 2*np.pi*np.fft.fftfreq(N, h); X1, X2 = np.meshgrid(xi, xi, indexing='ij'); K2 = X1**2 + X2**2; K2[0, 0] = 1
        E2 = np.zeros((N, N)); comps = []
        for idx, (A, B) in enumerate(((X1, X1), (X1, X2), (X2, X2))):
            Lf = sfft.ifft2(Gh*(A*B/K2), workers=2)
            Lij = Lf + Mres*gc[idx] + cf[idx]
            Eij = (Gf if idx != 1 else 0) - Lij
            Eij[0, 0] = 0
            E2 += (2 if idx == 1 else 1)*np.abs(Eij)**2
            comps.append(Eij.astype(np.complex64))
        self.Z1, self.Z2, self.R = Z1, Z2, R
        self.E2 = E2; self.comps = comps; self.Mres = Mres
        self.Rin = self.L/2
        keep = (R <= self.Rin); keep[0, 0] = False
        self.pts = (Z1[keep].copy(), Z2[keep].copy(), E2[keep].copy())
        # interpolator of |E|^2 (fftshifted grid) for circle integrals, trusted for 0.5 <= |z| <= Rin
        from scipy.interpolate import RegularGridInterpolator
        g = np.fft.fftshift(n)
        self.interp = RegularGridInterpolator((g, g), np.fft.fftshift(E2), bounds_error=False, fill_value=np.nan)

    def E2_at(self, z1, z2):
        """|E|_F^2 at arbitrary points (interp inside Rin, multipole outside)."""
        r = np.hypot(z1, z2); out = np.empty(np.shape(r))
        inn = r <= self.Rin
        out[inn] = self.interp(np.stack([z1[inn], z2[inn]], -1))
        if (~inn).any():
            E11, E12, E22 = self.far(z1[~inn], z2[~inn])
            out[~inn] = np.abs(E11)**2 + 2*np.abs(E12)**2 + np.abs(E22)**2
        return out

    def plancherel_grid(self):
        """grid L2 mass of E over the trusted disc + multipole far tail (r in [Rin, 4000])."""
        inner = self.pts[2].sum()*self.h**2
        rr = np.geomspace(self.Rin, 4000, 600); th = np.linspace(0, 2*np.pi, 2048, endpoint=False)
        Rr, Tt = np.meshgrid(rr, th, indexing='ij')
        E11, E12, E22 = self.far(Rr*np.cos(Tt), Rr*np.sin(Tt))
        f = (np.abs(E11)**2 + 2*np.abs(E12)**2 + np.abs(E22)**2)*Rr
        outer = np.trapezoid(f.sum(1)*(2*np.pi/2048), rr)
        return inner + outer

    def collar(self, x1, x2, nS=12, nPsi=8192):
        """int_{98<=|y|<=100} |E(x-y)|^2 dy: grid sum over |x-y| <= Rin + collar quadrature beyond."""
        z1, z2, e2 = self.pts
        ry = np.hypot(x1 - z1, x2 - z2); m = (ry >= 98) & (ry <= 100)
        inner = e2[m].sum()*self.h**2
        gs, gw = np.polynomial.legendre.leggauss(nS); s = 99 + gs; ws = gw
        ps = np.linspace(0, 2*np.pi, nPsi, endpoint=False)
        S, P = np.meshgrid(s, ps, indexing='ij'); Y1 = S*np.cos(P); Y2 = S*np.sin(P)
        Z1 = x1 - Y1; Z2 = x2 - Y2; far = np.hypot(Z1, Z2) > self.Rin
        outer = 0.0
        if far.any():
            E11, E12, E22 = self.far(Z1[far], Z2[far]); f = np.zeros(S.shape)
            f[far] = np.abs(E11)**2 + 2*np.abs(E12)**2 + np.abs(E22)**2
            outer = ((f*S).sum(1)*(2*np.pi/nPsi)*ws).sum()
        return inner + outer

    def circle(self, x1, x2, rho, nPsi=16384):
        ps = np.linspace(0, 2*np.pi, nPsi, endpoint=False)
        z1 = x1 - rho*np.cos(ps); z2 = x2 - rho*np.sin(ps)
        return self.E2_at(z1, z2).sum()*rho*2*np.pi/nPsi

def plancherel_exact(k):
    """||E_k||^2_{L2} = (2pi)^-2 int dxi/|lam + i xi1 + nu|xi|^2|^2  (|P|_F = 1), polar in xi, analytic in angle."""
    w = Om*k
    def inner(rho):   # int_0^{2pi} dphi / |i(w + rho cos) + nu rho^2|^2 = int dphi/((nu rho^2)^2 + (w + rho cos)^2)
        A = (nu*rho*rho)**2
        f = lambda p: 1.0/(A + (w + rho*np.cos(p))**2)
        return integrate.quad(f, 0, np.pi, limit=400, points=[np.arccos(np.clip(-w/rho, -1, 1))] if rho > w else None)[0]*2
    val = 0.0
    edges = [0, max(w, 1e-3)*0.5, w, 2*w + 1, 10*w + 10, 1e3, 1e5]
    for lo, hi in zip(edges[:-1], edges[1:]):
        if hi > lo:
            val += integrate.quad(lambda r: r*inner(r), lo, hi, limit=400, epsabs=1e-12, epsrel=1e-9)[0]
    val += 1/(4*np.pi*nu**2*1e5**2)*(2*np.pi)**2/(2*np.pi)   # tail |m| ~ nu rho^2
    return val/(2*np.pi)**2

def direct_E(z1, z2, k, T=300.0):
    """E_k(z) by quadrature of the heat-Leray representation (12 §5.2): int_0^inf e^{-lam t}[Gam I - ddPsi_t](z - t e1) dt."""
    w = Om*k
    def K(t, i, j):
        y1 = z1 - t; y2 = z2; r2 = y1*y1 + y2*y2; u = r2/(4*nu*t)
        eu = np.exp(-u); Gm = eu/(4*np.pi*nu*t)
        yy = (y1 if i == 1 else y2)*(y1 if j == 1 else y2)/r2
        dd = ((1 - eu)*((i == j) - 2*yy) + 2*u*eu*yy)/(2*np.pi*r2)
        return (Gm if i == j else 0) - dd
    out = []
    for (i, j) in ((1, 1), (1, 2), (2, 2)):
        pts = [max(z1, 1e-6)] if z1 > 0 else None
        re = integrate.quad(lambda t: K(t, i, j), 1e-12, T, weight='cos', wvar=w, limit=4000)[0]
        im = -integrate.quad(lambda t: K(t, i, j), 1e-12, T, weight='sin', wvar=w, limit=4000)[0]
        # tail: K ~ -ddPhi(z - t e1); two integrations by parts
        g = lambda t: K(t, i, j); hstep = 1e-3
        gT = g(T); gpT = (g(T + hstep) - g(T - hstep))/(2*hstep); lam = 1j*w
        tail = np.exp(-lam*T)*(gT/lam + gpT/lam**2)
        out.append(re + 1j*im + tail)
    return out

def scan(ker, verbose=True):
    """sup of W*sqrt(collar) and of W*sqrt(circle) over |x| >= 100."""
    best = (0, None); bestc = (0, None); rows = []
    Rs = [100, 100.25, 100.5, 101, 103, 110, 150]
    if ker.k >= 4: Rs += [300, 1000, 1e4]
    for R in Rs:
        ths = np.linspace(0, np.pi, 19 if R <= 101 else 13)
        rowR = 0; rowc = 0
        for t in ths:
            x1, x2 = R*np.cos(t), R*np.sin(t); Wx = W(x1, x2)
            v = Wx*np.sqrt(ker.collar(x1, x2)); rowR = max(rowR, v)
            if v > best[0]: best = (v, (R, t))
            if R <= 101:
                vc = Wx*np.sqrt(max(ker.circle(x1, x2, 98.0), ker.circle(x1, x2, 99.0)))
                rowc = max(rowc, vc)
                if vc > bestc[0]: bestc = (vc, (R, t))
        rows.append((R, rowR, rowc))
        if verbose: print(f"   R={R:8.2f}  W||E||_L2(collar) max over theta = {rowR:9.3f}   circles {rowc:9.3f}", flush=True)
    # refine around the argmax
    R0, t0 = best[1]
    for R in sorted({R0, max(100, R0 - 0.1), R0 + 0.1}):
        for t in np.linspace(max(0, t0 - np.pi/24), min(np.pi, t0 + np.pi/24), 13):
            x1, x2 = R*np.cos(t), R*np.sin(t); v = W(x1, x2)*np.sqrt(ker.collar(x1, x2))
            if v > best[0]: best = (v, (R, t))
    return best, bestc, rows

if __name__ == "__main__":
    t0 = time.time()
    ks = [int(s) for s in sys.argv[1].split(',')] if len(sys.argv) > 1 and not sys.argv[1].startswith('--') else KS
    check = '--check' in sys.argv; fine = '--fine' in sys.argv
    res = {}
    out = os.path.join(HERE, 'a1b_kernel_%s.json' % '_'.join(map(str, ks)))
    if os.path.exists(out):
        res = {int(k): v for k, v in json.load(open(out)).items()}
    print(f"nu={nu:.5f} a={a} Om={Om}")
    for k in ks:
        ker = Kernel(k)
        Nk2 = plancherel_exact(k); Ng = ker.plancherel_grid()
        print(f"k={k:4d}  L={ker.L} h={ker.h:.5f}  q={ker.q:.4f}  kappa=Re q - a={ker.q.real - a:.4f}  "
              f"screen sqrt(nu/(k Om))={np.sqrt(nu/(k*Om)):.4f}   ({time.time()-t0:.0f}s)", flush=True)
        print(f"   Plancherel ||E_k||_L2: exact {np.sqrt(Nk2):.5f}   grid+multipole {np.sqrt(Ng):.5f}   (rel {np.sqrt(Ng/Nk2)-1:+.2e})")
        best, bestc, rows = scan(ker)
        corr = W(best[1][0]*np.cos(best[1][1]), best[1][0]*np.sin(best[1][1]))*np.sqrt(max(Nk2 - Ng, 0))
        print(f"   Plancherel deficit (mass the grid misses, all charged to the collar at the argmax): +{corr:.3f} in quadrature")
        best = (best[0], best[1], float(np.hypot(best[0], corr)))
        print(f"   ==> Lambda_R({k}) = {best[0]:.3f} (deficit-corrected {best[2]:.3f}) at R={best[1][0]}, theta={best[1][1]:.3f};  Lambda_c({k}) = {bestc[0]:.3f} at {bestc[1]}"
              f"   ({time.time()-t0:.0f}s)", flush=True)
        res[k] = dict(Lambda_R=best[0], Lambda_R_corr=best[2], arg=best[1], Lambda_c=bestc[0], N_exact=float(np.sqrt(Nk2)),
                      N_grid=float(np.sqrt(Ng)), L=ker.L, h=ker.h, rows=rows)
        json.dump({str(kk): v for kk, v in res.items()}, open(out, 'w'), indent=1)
        if fine and k in (4, 64):
            x1, x2 = best[1][0]*np.cos(best[1][1]), best[1][0]*np.sin(best[1][1])
            v1 = W(x1, x2)*np.sqrt(ker.collar(x1, x2)); L1, h1 = ker.L, ker.h
            del ker; import gc; gc.collect()
            kf = Kernel(k, L=L1/2, N=4096)
            v2 = W(x1, x2)*np.sqrt(kf.collar(x1, x2))
            print(f"   resolution check at argmax: h={h1:.4f}: {v1:.3f}   h={kf.h:.4f} (L={kf.L}): {v2:.3f}   "
                  f"(Plancherel grid {np.sqrt(kf.plancherel_grid()):.5f} vs exact {np.sqrt(Nk2):.5f})", flush=True)
            ker = kf
        if check and k in (4, 64, 400):
            for (z1, z2) in ((0.7, 0.3), (-1.5, 2.0), (3.0, 0.4), (0.05, 0.02)):
                i1 = int(round(z1/ker.h)) % ker.N; i2 = int(round(z2/ker.h)) % ker.N
                zz1, zz2 = ker.Z1[i1, i2], ker.Z2[i1, i2]
                g = [c[i1, i2] for c in ker.comps]; d = direct_E(zz1, zz2, k)
                err = max(abs(g[j] - d[j]) for j in range(3))/max(abs(x) for x in d)
                print(f"   direct-quadrature check z=({zz1:.4f},{zz2:.4f}): grid E11={g[0]:.5f} direct {d[0]:.5f}; max rel err {err:.2e}")
        del ker
    print("done %.0fs" % (time.time() - t0))
