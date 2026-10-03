"""369: Hermite-in-eta test on the REAL orbit's angular profiles (seconds).
usage: GAL_R=300 OMP_NUM_THREADS=1 python3 herm369.py ORBIT.npz [r1,r2,...]
For each radius r and harmonic k: omega_k(theta) from the orbit's arb element polys (float eval), then
 (a) Fourier tail |omega_km| vs m -> fitted c in exp(-c m^2/r)   (doc 365 model: c = nu theory, 0.0202 measured)
 (b) best fit with 8 low Fourier modes + n Hermite functions in eta = theta*sqrt(r/nu)*s, n = 10..60, s = 1, 0.75, 0.6
 Caveat: the orbit is itself truncated at M; at radii where its own tail is not small the profile carries truncation ringing,
 which a Hermite basis is NOT expected to fit -- read (b) only where (a) shows the tail < ~1e-8 of the peak."""
import sys, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.path.dirname(HERE)
sys.path.insert(0, SC); sys.path.insert(0, SC + '/gal'); sys.path.insert(0, SC + '/a232')
ORB = sys.argv[1]; RS = [float(v) for v in (sys.argv[2] if len(sys.argv) > 2 else '45,62,80,100,150,200,250').split(',')]
sys.argv = ['gs_sup', ORB]
import gs_sup as G
from numpy.polynomial.hermite_e import hermevander
K, M, c, Bs = G.K, G.M, G.c, G.Bs
nu = 2/65.
def fpoly(p): return np.array([float(v.mid()) for v in p])
def peval(p, x): return np.polyval(p[::-1], x)
th = np.linspace(-np.pi, np.pi, 4096, endpoint=False)
m = np.arange(-M, M + 1)
E = np.exp(1j*np.outer(th, m))
def fourier(m0): return np.array([np.ones_like(th)] + [f(q*th) for q in range(1, m0+1) for f in (np.cos, np.sin)]).T
def herm(eta, n):
    V = hermevander(eta, n-1)*np.exp(-eta**2/4)[:, None]; return V/np.linalg.norm(V, axis=0)
LAST = {}
def fit(B, f):
    cf, *_ = np.linalg.lstsq(B, f, rcond=None); res = B@cf - f; LAST['res'] = res; return np.abs(res).max()/np.abs(f).max()
print(f"orbit {ORB}: K={K} M={M} elements {len(Bs.elems)}  r-range [{float(Bs.elems[0][0]):.3g},{float(Bs.elems[-1][1]):.3g}]")
for r in RS:
    e = [i for i, (a, b) in enumerate(Bs.elems) if float(a) <= r <= float(b)]
    if not e: print(f"r={r}: outside mesh"); continue
    e = e[0]; a, b = float(Bs.elems[e][0]), float(Bs.elems[e][1]); am, bh = (a+b)/2, (b-a)/2; xi = (r-am)/bh
    pol = G.elem_polys(e); idx = [j for j, _ in pol]
    P = [fpoly(p) for _, p in pol]
    d1 = [np.polyder(p[::-1])[::-1]/bh if len(p) > 1 else np.zeros(1) for p in P]
    d2 = [np.polyder(q[::-1])[::-1]/bh if len(q) > 1 else np.zeros(1) for q in d1]
    psi = c[:, :, idx] @ np.array([peval(p, xi) for p in P])
    pr = c[:, :, idx] @ np.array([peval(p, xi) for p in d1])
    prr = c[:, :, idx] @ np.array([peval(p, xi) for p in d2])
    om = -(prr + pr/r - (m**2)[None, :]*psi/r**2)          # omega_km(r)
    eta1 = th*np.sqrt(r/nu)
    print(f"--- r={r}  (element {e} [{a:.3g},{b:.3g}])  wake width theta ~ {np.sqrt(nu/r):.4f}")
    for k in [int(v) for v in os.environ.get('HK','0,1,2,%d'%K).split(',')]:
        ok = om[K + k]; amp = np.abs(ok)
        if amp.max() < 1e-14: continue
        sel = (np.abs(m) >= 10) & (amp > 1e-300)
        cfit = -np.polyfit(m[sel].astype(float)**2, np.log(amp[sel]/amp.max()), 1)[0]*r
        tail = amp[np.abs(m) >= M - 4].max()/amp.max()
        f = np.real(E @ ok) if k == 0 else E @ ok
        out = []
        for s in [float(v) for v in os.environ.get('HS','1.0,0.75,0.6').split(',')]:
            for n in [int(v) for v in os.environ.get('HN','10,20,30,40,60').split(',')]:
                B = np.hstack([fourier(int(os.environ.get('HF','8'))), herm(eta1/s, n)]).astype(complex)
                out.append(f"s{s}/n{n}:{fit(B, f):.0e}")
        res = LAST['res']; ia = np.argmax(np.abs(res)); rm = np.fft.fft(res)/len(res); mm_ = np.fft.fftfreq(len(res), 1/len(res))
        top = np.argsort(-np.abs(rm))[:4]
        diag = f" | worst residual at theta={th[ia]:+.3f} (eta={eta1[ia]:+.1f}); residual's top m: " + ",".join(f"{int(mm_[t])}" for t in top)
        up = np.abs(th) > np.pi/2; iu = np.argmax(np.abs(f)*up)
        diag += f" | peak|w| downstream {np.abs(f[~up]).max():.3e}, upstream {np.abs(f[iu]):.3e} at theta={th[iu]:+.3f} (y={r*np.sin(th[iu]):+.2f})"
        print(f" k={k}: c_fit={cfit:.4f} (nu={nu:.4f})  tail|m>=M-4|/peak={tail:.1e}  F8+Hermite: " + " ".join(out) + diag)
