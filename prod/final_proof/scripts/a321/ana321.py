"""321: decompose the V2 fine-mesh solution d = y - yE into alpha*yE (E-sector rate error) + beta*e^{-i th s} (memory wave) by
local least squares over one carrier period; compare beta with the 321 h prediction."""
import os, sys, numpy as np
os.environ.setdefault('XIGRID', 'code'); os.environ.setdefault('NXI', '80')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import tail321 as T
KV = int(os.environ.get('KV', 1)); f = np.load(f'val321_k{KV}.npz'); s, y = f['s'], f['y']; th = T.th(KV); P = 2*np.pi/abs(th)
terms = [(T.aj(KV)+0j, -T.gam(KV)+0j, T.sig(KV))]
for sv in [float(a) for a in sys.argv[1:]]:
    m = np.abs(s-sv) <= P; ss = s[m]
    rI = np.array([T.rho_int(KV, v, 24) for v in ss[::max(1, len(ss)//6)]]); rIi = np.interp(ss, ss[::max(1, len(ss)//6)], rI)
    yE = T.aj(KV)*np.exp(-T.gam(KV)*ss-rIi); d = y[m]-yE
    Am = np.stack([yE, np.exp(-1j*th*ss), yE*(ss-sv), np.exp(-1j*th*ss)*(ss-sv)], 1); co, *_ = np.linalg.lstsq(Am, d, rcond=None)
    res = np.abs(d-Am@co).max(); h, _, _ = T.h_series(KV, R0+sv if (R0 := T.R0) else 0, terms)
    print(f"s={sv:6.0f}: alpha(yE rel. corr)={co[0]:.3e} |beta|={abs(co[1]):.4e} h_pred={abs(h):.4e} ratio={abs(co[1])/abs(h):.4f} "
          f"phase={np.angle(co[1]/h):+.4f}  fit resid {res:.1e}  |d|max {np.abs(d).max():.2e}")
# ---- global 2-constant matching fit on [S_A, S_B]: d = alpha*yE + beta*e^{-i th s} h(s) * (s/s_ref)^{kappaH/Dt} (LOG=1) ----
SA, SB = float(os.environ.get('SA', 200)), float(os.environ.get('SB', 850))
if SB > SA:
    sc = np.arange(SA, SB+1, 25.0); hc = np.array([T.h_series(KV, T.R0+v, terms)[0] for v in sc])
    m = (s >= SA) & (s <= SB); ss = s[m]; hh = np.interp(ss, sc, hc.real)+1j*np.interp(ss, sc, hc.imag)
    rI = np.array([T.rho_int(KV, v, 24) for v in sc]); rIi = np.interp(ss, sc, rI.real)+1j*np.interp(ss, sc, rI.imag)
    yE = T.aj(KV)*np.exp(-T.gam(KV)*ss-rIi); d = y[m]-yE
    xr = T.R0+748.0; kH = T.kappaH(KV, xr); Dt = T.gam(KV)-1j*T.th(KV)-T.C(KV, xr)*T.ell(KV, xr)
    for LOG in (0, 1):
        yT = np.exp(-1j*th*ss)*hh*((ss/T.S_REF)**(kH/Dt) if LOG else 1)
        Am = np.stack([yE, yT], 1); co, *_ = np.linalg.lstsq(Am, d, rcond=None); r = d-Am@co
        print(f"global fit [{SA:.0f},{SB:.0f}] LOG={LOG}: alpha={co[0]:.4e} beta-1={co[1]-1:.4e} max|resid|={np.abs(r).max():.2e} "
              f"(|d| max {np.abs(d).max():.2e}); resid at s>=600: {np.abs(r[ss >= 600]).max():.2e}; kappaH/Dt={kH/Dt:.4e}")
