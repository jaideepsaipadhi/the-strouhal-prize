# 43: velocity-level interior e-Hoelder functional for the e1-Oseen (M^1) and drift-free (S) velocity resolvents.
# FLOAT, INDICATIVE.  Usage: python3 eblock_vel_kernel.py [Omega] [k1,k2,...] [N]
#
# Kernel.  G^O = P-hat/(lam + i xi1 + nu|xi|^2)   (Leray-projected e1-Oseen resolvent, lam = i k Om),
#          G^S = calG I - lam^{-1} Hess h,  calG = K0(kap r)/(2 pi nu), h = (K0(kap r) + ln r)/(2 pi), kap = sqrt(lam/nu)
#          (exact closed form, = P-hat/(lam + nu|xi|^2)).
#          G^O = G^S + D,   D-hat = P-hat [1/(lam+i xi1+nu|xi|^2) - 1/(lam+nu|xi|^2)]  (= O(|xi|^-3): FFT-accurate).
# Functional (interior, data |F(y)| <= s / W(y)^2 on D, W(x) <= W(y) W(x-y), W(y)^2 >= 2 on D):
#   E_D(delta, v) = int |k| |G(z + delta v) - G(z)|_F  W(z)/sqrt2 dz      (box part, |z_i| <= L-1)
#                 + delta * T1,  T1 = int_{r >= L-1} c1/(Om r^3) * W_b(r)/sqrt2 * 2 pi r dr,  c1 = 4/(2pi) (lead ∇³ ln r term)
#   E_int(k) = sup_{delta <= 1, v} E_D(delta, v)/delta^alpha.
# Spectral filter exp(-(|xi|/0.6 xi_N)^8) on D-hat (D is C^{0,1}: the filter only perturbs D within a few h of 0).
# Checks printed: scalar Oseen calG^O via the same FFT difference vs the closed form e^{a z1}K0(q r)/(2 pi nu);
#                 S-model mass int |k||grad G^S|_F W_b (31 gives 278 at k=26, Om=.42); far-field ratio vs c1/(Om r^3).
import numpy as np, sys, time
from scipy.special import kv
nu = 2/65; al = 0.75; a_ = 1/(2*nu)
Om = float(sys.argv[1]) if len(sys.argv) > 1 else 0.42
ks = [int(x) for x in sys.argv[2].split(',')] if len(sys.argv) > 2 else [26, 50, 100, 200, 400, 1000]
N = int(sys.argv[3]) if len(sys.argv) > 3 else 4096
c1 = 4/(2*np.pi)

def Lbox(k):
    lam = k*Om; q = np.sqrt(a_*a_ + 1j*lam/nu); kw = q.real - a_
    return float(min(7.0, max(1.5, 1.0 + 16.0/kw)))

def grids(L):
    h = 2*L/N; x = (np.arange(N) - N//2)*h
    X, Y = np.meshgrid(x, x, indexing='ij')
    xi = 2*np.pi*np.fft.fftfreq(N, h)
    return h, x, X, Y, xi

def GS(X, Y, k, h):
    lam = 1j*k*Om; kap = np.sqrt(lam/nu)
    r = np.hypot(X, Y); r = np.where(r == 0, 0.3*h, r)     # origin cell: log-singular, point value at r = 0.3h
    z = kap*r; K0 = kv(0, z); K1 = kv(1, z)
    cG = K0/(2*np.pi*nu)
    h1 = (-kap*K1 + 1/r)/(2*np.pi)
    h2 = (kap**2*(K0 + K1/z) - 1/r**2)/(2*np.pi)
    n1, n2 = X/r, Y/r
    H11 = h2*n1*n1 + h1/r*(1 - n1*n1); H22 = h2*n2*n2 + h1/r*(1 - n2*n2); H12 = (h2 - h1/r)*n1*n2
    return [cG - H11/lam, -H12/lam, cG - H22/lam], cG

def Dfft(k, xi, h, scalar=False):
    lam = 1j*k*Om
    X1, X2 = np.meshgrid(xi, xi, indexing='ij'); s2 = X1**2 + X2**2
    br = 1/(lam + 1j*X1 + nu*s2) - 1/(lam + nu*s2)
    xN = np.pi/h; br = br*np.exp(-(np.sqrt(s2)/(0.6*xN))**8)   # smooth spectral filter: removes the Nyquist ringing of the |xi|^-3 tail
    if scalar:
        return np.fft.fftshift(np.fft.ifft2(br))/h**2
    s2 = np.where(s2 == 0, 1, s2)
    out = []
    for (P) in (1 - X1*X1/s2, -X1*X2/s2, 1 - X2*X2/s2):
        P = np.where((X1 == 0) & (X2 == 0), 0, P)
        out.append(np.fft.fftshift(np.fft.ifft2(P*br))/h**2)
    return out

def T1(L):
    r = np.geomspace(L - 1, 200, 4000)
    f = c1/(Om*r**3)*np.sqrt((1 + r)*(1 + 2*r))/np.sqrt(2)*2*np.pi*r
    return np.trapezoid(f, r)*(1 + 1/(k_glob*Om*(L - 1)))   # (1 + 1/(|lam| r)) allowance for the Oseen correction D

def functional(G, X, Y, h, L, k, wmode='W'):
    m = int((L - 1)/h) - 2; c = N//2
    sl = slice(c - m, c + m + 1)
    Xi, Yi = X[sl, sl], Y[sl, sl]; r = np.hypot(Xi, Yi)
    if wmode == 'W':
        w = k*np.sqrt((1 + r)*(1 + r - Xi))/np.sqrt(2)*h*h
    else:
        w = k*np.sqrt((1 + r)*(1 + 2*r))*h*h
    Gi = [g[sl, sl] for g in G]
    nmax = int(1.0/h)
    steps = np.unique(np.concatenate([np.round(np.geomspace(1, nmax, 22)).astype(int)]))
    dirs = [(1, 0), (-1, 0), (0, 1), (1, 1), (-1, 1)]
    best = (0, None); prof = {}
    t1 = T1(L)
    for (dx, dy) in dirs:
        for s in steps:
            dl = s*h*np.hypot(dx, dy)
            if dl > 1.0 + 1e-12: continue
            sh = slice(c - m + s*dx, c + m + 1 + s*dx), slice(c - m + s*dy, c + m + 1 + s*dy)
            acc = np.zeros_like(r)
            for j, g in enumerate(G):
                d = g[sh] - Gi[j]; acc += (2 if j == 1 else 1)*(d.real**2 + d.imag**2)
            E = np.sum(np.sqrt(acc)*w) + dl*t1
            val = E/dl**al
            prof[round(dl, 4)] = max(prof.get(round(dl, 4), 0), val)
            if val > best[0]: best = (val, (dl, dx, dy, E))
    return best, prof, t1

if __name__ == "__main__":
    print(f"Om={Om} N={N} alpha={al}")
    for k in ks:
        k_glob = k
        t0 = time.time(); L = Lbox(k); h, x, X, Y, xi = grids(L)
        ell = np.sqrt(nu/(k*Om))
        S, cG = GS(X, Y, k, h)
        # scalar check: calG^O = calG^S + FFT difference vs closed form
        dS = Dfft(k, xi, h, scalar=True); cGO = cG + dS
        q = np.sqrt(a_*a_ + 1j*k*Om/nu); r = np.hypot(X, Y)
        msk = (r > 5*h) & (r < L - 0.5)
        exact = np.exp(a_*X[msk])*kv(0, q*r[msk])/(2*np.pi*nu)
        err = np.abs(cGO[msk] - exact).max()/np.abs(exact).max()
        del dS, cGO, exact
        D = Dfft(k, xi, h)
        O = [S[j] + D[j] for j in range(3)]
        del D
        # far-field check on ring r ~ L-1
        ring = (np.abs(r - (L - 1)) < 2*h)
        gO = np.sqrt(sum((2 if j == 1 else 1)*np.abs(np.gradient(O[j], h, axis=0))**2 + (2 if j == 1 else 1)*np.abs(np.gradient(O[j], h, axis=1))**2 for j in range(3)))
        farratio = (k*gO[ring]).max()/(c1/(Om*(L - 1)**3))
        # S gradient mass check (W_b, whole box) vs 31
        gS = np.sqrt(sum((2 if j == 1 else 1)*np.abs(np.gradient(S[j], h, axis=0))**2 + (2 if j == 1 else 1)*np.abs(np.gradient(S[j], h, axis=1))**2 for j in range(3)))
        inn = r < min(6.0, L - 0.5)
        mS = np.sum(k*gS[inn]*np.sqrt((1 + r[inn])*(1 + 2*r[inn])))*h*h
        mO = np.sum(k*gO[inn]*np.sqrt((1 + r[inn])*(1 + 2*r[inn])))*h*h
        mOW = np.sum(k*gO[inn]*np.sqrt((1 + r[inn])*(1 + r[inn] - X[inn])))*h*h/np.sqrt(2)
        del gO, gS
        bO, pO, t1 = functional(O, X, Y, h, L, k)
        bS, pS, _ = functional(S, X, Y, h, L, k)
        bOb = functional(O, X, Y, h, L, k, wmode='Wb')[0] if k == 26 else (float('nan'), None)
        print(f"k={k:5d} L={L:.2f} h={h:.2e} ell/h={ell/h:.1f}  scalarFFTrelerr={err:.1e}  far|k∇G^O|/(c1/Om r^3) at r=L-1: {farratio:.3f}")
        print(f"   masses on r<{min(6.0, L-0.5):.1f}: int|k||∇G^S|W_b={mS:.1f}  int|k||∇G^O|W_b={mO:.1f}  int|k||∇G^O|W(z)/√2={mOW:.1f}   T1={t1:.1f}")
        print(f"   E_int O (W(z)/√2) = {bO[0]:.1f} at delta={bO[1][0]:.4f} dir=({bO[1][1]},{bO[1][2]})   |  S = {bS[0]:.1f} at delta={bS[1][0]:.4f}   |  O with W_b, no 1/√2 = {bOb[0]:.1f}")
        ds = sorted(pO); sel = [d for d in ds if d in (ds[0],) or abs(np.log10(d) % 0.5) < 0.12][:12]
        print("   profile O: " + " ".join(f"{d:.3g}:{pO[d]:.0f}" for d in ds[::3]))
        print(f"   time {time.time()-t0:.1f}s", flush=True)
        del S, O, X, Y
