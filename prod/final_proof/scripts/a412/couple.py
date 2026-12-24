"""S3 coupling round (items 1+2 of the finishing plan).
Given the current gal orbit (R = 100) and optionally the previous W solution:
  1. W inflow at x0 from gal;
  2. lateral psi data for W:  psi = U y + BS(omega_all) + H  (H = exterior-harmonic body part, fitted from gal);
  3. run W (w_s3.py) with that inflow/lateral data and gal's Omega;
  4. exterior traces on r = 100 (W's psi in the wake strip, BS representation elsewhere) -> g = closure rows -> npz for GAL_BC_G.
usage: python3 couple.py ORBIT.npz SIZE OUTDIR [WPREV.npz]"""
import os, sys, subprocess, numpy as np
here = os.path.dirname(os.path.abspath(__file__))
orb, size, out = sys.argv[1], sys.argv[2], sys.argv[3]; wprev = sys.argv[4] if len(sys.argv) > 4 else None
os.makedirs(out, exist_ok=True)
RP = float(os.environ.get('RP', '100')); os.environ['GAL_R'] = repr(RP) if RP != int(RP) else str(int(RP)); os.environ['ORB'] = orb; os.environ['SIZE'] = size; os.environ['GAL_BC_M0'] = 'DTN'
os.environ.pop('GAL_BC_G', None)
g = {'__file__': os.path.join(here, 'w_s1.py')}; exec(open(os.path.join(here, 'w_s1.py')).read().split('F = sample_chunked')[0], g)
gc, core, c, K, M, sample = g['gc'], g['core'], g['c'], g['K'], g['M'], g['sample']
Om = float(g['Om']); nu = 0.04
sys.path.insert(0, os.path.join(here, '..', 'gal')); import gal_bc as gb
X0W, EM, KW = float(os.environ.get('X0W', '40')), float(os.environ.get('EMW', 8.0)), int(os.environ.get('KW', 3))
WENV = dict(os.environ, X0=str(X0W), XE=os.environ.get('XEW', '40,60,83,114,156,215,295,406,559,769,1057,1454,2000'), EM=str(EM), KW=str(KW), OMEGA=repr(Om),
            ND=os.environ.get('ND', '16'), NDL=os.environ.get('NDL', '16'), NE=os.environ.get('NE', '32'))
# ---- W grid
gridf = os.path.join(out, 'wgrid.npz')
subprocess.run([sys.executable, os.path.join(here, 'w_s3.py')], env=dict(WENV, GRID_ONLY=gridf), check=True, capture_output=True)
G = np.load(gridf); xf, ef, yv, inflow, lat, Phi1 = G['xf'], G['ef'], G['yv'], G['inflow'], G['lat'], G['Phi1']
fin = np.isfinite(xf)
# ---- 1. inflow from gal
o = sample(xf[inflow], yv[inflow])
inf = dict(phi_in=np.real(o[0][0]) - yv[inflow], W_in=X0W * np.real(o[0][1]))
for k in range(1, KW + 1): inf['om%d' % k] = o[k][1]; inf['ps%d' % k] = o[k][0]
np.savez(os.path.join(out, 'inflow.npz'), **inf)
# ---- 1b (505). overlap/nudging zone: gal on every W node with x < XN (smooth handover instead of a hard inflow)
XN = float(os.environ.get('XN', 0))
if XN > 0:
    mN = fin & (np.where(fin, xf, 0) < XN)
    _ix = np.where(mN)[0]; nn_ = len(xf); _parts = [sample(xf[_ix[i:i + 400]], yv[_ix[i:i + 400]]) for i in range(0, len(_ix), 400)]   # 505: chunked (memory)
    oN = {k: tuple(np.concatenate([p[k][c] for p in _parts]) for c in range(len(_parts[0][k]))) for k in _parts[0]}
    nud = dict(mask=mN, W_g=np.zeros(nn_), phi_g=np.zeros(nn_))
    nud['W_g'][mN] = xf[mN] * np.real(oN[0][1]); nud['phi_g'][mN] = np.real(oN[0][0]) - yv[mN]
    for k in range(1, KW + 1):
        z = np.zeros(nn_, complex); z[mN] = oN[k][1]; nud['om%d' % k] = z
    np.savez(os.path.join(out, 'nudge.npz'), **nud)
    WENV['NUDGE'] = os.path.join(out, 'nudge.npz')
# ---- vorticity sources
NR, NT = int(os.environ.get('NR', 240)), int(os.environ.get('NT', 512))
xg, wg = np.polynomial.legendre.leggauss(NR); u = (1 + xg) / 2
rho = 1 + (RP - 1) * u ** 2; wr = wg / 2 * 2 * (RP - 1) * u
ps_ = [np.tensordot(c, core.basis.eval(rho, d), axes=([2], [1])) for d in range(4)]
_, _, z, _ = core._derive(ps_, rho); _, _, bz, _ = core.base_fields(rho)
th = 2 * np.pi * np.arange(NT) / NT; E = np.exp(1j * np.outer(g['mv'], th))
PX = (rho[:, None] * np.cos(th)).ravel(); PY = (rho[:, None] * np.sin(th)).ravel(); PdA = ((wr * rho)[:, None] * np.ones(NT) * 2 * np.pi / NT).ravel()
inW = (PX >= X0W) & (np.abs(PY) <= EM * np.sqrt(nu * np.maximum(PX, 1e-9)))
Pom = {k: np.einsum('mr,mt->rt', z[K + k] + (bz[K] if k == 0 else 0), E).ravel() for k in range(0, K + 1)}
if g.get('_LIFTF') is not None:                               # 442: lift vorticity at the source quadrature points
    _L = g['_LIFTF']; _pl = _L.fields(rho); _mL = np.arange(-_L.ML, _L.ML + 1).astype(float); _ri = 1 / rho
    _lz = -(_pl[2] + _pl[1] * _ri - _mL[None, :, None] ** 2 * _pl[0] * _ri ** 2)
    _EL = np.exp(1j * np.outer(_mL, th))
    for k in range(0, min(K, _L.KW) + 1):
        Pom[k] = Pom[k] + np.einsum('mr,mt->rt', _lz[_L.KW + k], _EL).ravel()
if wprev is not None:
    Wd = np.load(wprev)
    # W quadrature weights (as ga_from_w)
    exec(open(os.path.join(here, 'ga_from_w.py')).read().split('D = np.load')[0])
    s1, first, last, XE, LL, NEw = Wd['s1'], Wd['first'], Wd['last'], Wd['XE'], float(Wd['LL']), int(Wd['NE'])
    X0P = float(XE[0])   # WPREV's own origin (s = ln(x/X0P)); may differ from this run's X0W
    ns, ne = len(s1), NEw + 1; ws = np.zeros(ns)
    for d in range(len(XE)):
        idx = np.arange(first[d], last[d] + 1); N = len(idx) - 1; w = ccw(N)
        if d < len(XE) - 1: ws[idx] += w * (s1[idx[-1]] - s1[idx[0]]) / 2
        else:
            t = -np.cos(np.pi * np.arange(N + 1) / N)
            with np.errstate(divide='ignore'): jac = 2 * LL / (1 - t) ** 2
            jac[-1] = 0.0; ws[idx] += w * jac
    EMp = float(Wd['EM']) if 'EM' in Wd.files else EM; BMp = float(Wd['EMAP']) if 'EMAP' in Wd.files else 0.0
    if BMp > 0:
        tW = Wd['te']; we = ccw(NEw) * EMp * BMp * np.cosh(BMp * tW) / np.sinh(BMp)      # 476: stretched eta
    else: we = ccw(NEw) * EMp
    xfW = Wd['xf']; finW = np.isfinite(xfW)
    Xs = np.where(finW, xfW, 1.0).reshape(ns, ne)
    WdA = ((ws[:, None] * Xs) * (we[None, :] * np.sqrt(nu * Xs))).ravel()
    WdA = np.where(finW & (np.where(finW, xfW, np.inf) < 1e6), WdA, 0.0)
    # 901 (QFIX): spectral source quadrature.  (a) Gauss panels instead of the midpoint rule on the finite domains, k = 0 included;
    # (b) smooth partition of unity between the gal vorticity and W's on X0P < x < X0P+9 instead of a sharp cut at X0P; (c) phase in closed form.
    QFIX = os.environ.get('QFIX', '1') == '1'
    def pou(x):
        from scipy.special import erf
        return 0.5 * (1 + erf(np.asarray(x) - (X0P + 4.5)))                    # 1.8e-10 at both ends of the window
    if QFIX: WdA = np.where(xfW > 2000 * (1 + 1e-12), WdA, 0.0); assert abs(float(XE[-1]) - 2000) < 1e-9 and RP > np.hypot(X0P + 9, EM * np.sqrt(nu * (X0P + 9)))
    WX, WY = np.where(finW, xfW, 0.0), np.where(finW, Wd['ef'] * np.sqrt(nu * np.where(finW, xfW, 1.0)), 0.0)
    Wom = {0: np.where(finW, Wd['Wv'] / np.where(finW, xfW, 1), 0.0)}
    KWp = int(Wd['KW'])
    for k in range(1, KWp + 1): Wom[k] = Wd['a%d' % k] * np.exp(1j * k * Wd['Phi1'])
    # k >= 1: oscillatory (phase e^{ik Phi}); resample the smooth envelope a_k on a fine s-grid per finite domain and integrate the phase exactly
    UC0 = float(os.environ.get('UC0', 0.0245)); OmW = Om
    etaW = Wd['eta']; FX, FY, FW, FA = [], [], [], {k: [] for k in range(0 if QFIX else 1, KWp + 1)}
    for d in range(len(XE) - 1):
        if XE[d] >= 2000 - 1e-9: break
        idx = np.arange(first[d], last[d] + 1); Nn = len(idx) - 1; tn = -np.cos(np.pi * np.arange(Nn + 1) / Nn)
        xa, xb = XE[d], XE[d + 1]; NF = int(max(80, 12 * (xb - xa) / (2 * np.pi / (OmW / 0.95)) * KW))
        xg_ = np.linspace(xa, xb, NF + 1); xm = 0.5 * (xg_[1:] + xg_[:-1]); dxm = np.diff(xg_)
        if QFIX:
            xq_, wq_ = np.polynomial.legendre.leggauss(8); xg_ = np.linspace(xa, xb, int(np.ceil(NF / 8 * float(os.environ.get('QREF', 1)))) + 1); hx_ = np.diff(xg_)
            xm = ((xg_[1:] + xg_[:-1]) / 2)[:, None] + hx_[:, None] / 2 * xq_; dxm = (hx_[:, None] / 2 * wq_).ravel(); xm = xm.ravel(); dxm = dxm * pou(xm)
        tt = 2 * (np.log(xm / X0P) - s1[idx[0]]) / (s1[idx[-1]] - s1[idx[0]]) - 1
        wb = np.r_[0.5, np.ones(Nn - 1), 0.5] * (-1) ** np.arange(Nn + 1); dd = tt[:, None] - tn[None, :]; dd[abs(dd) < 1e-14] = 1e-14
        Bm = (wb / dd) / np.sum(wb / dd, axis=1, keepdims=True)          # (NF, Nn+1) barycentric
        zz = np.linspace(X0P, xb, 20001); f_ = -OmW / (1 - UC0 * np.sqrt(130.0 / zz))
        Phz = np.concatenate([[0], np.cumsum(0.5 * (f_[1:] + f_[:-1]) * np.diff(zz))]); Ph = np.interp(xm, zz, Phz)
        if QFIX:
            b_ = UC0 * np.sqrt(130.0); P_ = lambda z: z + 2 * b_ * np.sqrt(z) + 2 * b_ ** 2 * np.log(np.sqrt(z) - b_); Ph = -OmW * (P_(xm) - P_(X0P))   # integral of 1/(1 - b/sqrt z)
            FA[0].append((Bm @ np.asarray(Wd['Wv']).reshape(ns, ne)[idx] / xm[:, None]).ravel())
        for k in range(1, KWp + 1):
            Ak = Wd['a%d' % k].reshape(ns, ne)[idx]                         # (Nn+1, ne)
            FA[k].append(((Bm @ Ak) * np.exp(1j * k * Ph)[:, None]).ravel())
        FX.append(np.repeat(xm, ne)); FY.append((np.sqrt(nu * xm)[:, None] * etaW[None, :]).ravel())
        FW.append((dxm[:, None] * (we[None, :] * np.sqrt(nu * xm)[:, None])).ravel())
    FX, FY, FW = map(np.concatenate, (FX, FY, FW)); FA = {k: np.concatenate(FA[k]) for k in FA}
    print('fine street sources:', len(FX))
    keepP = ~(inW & (PX >= X0P)) if not QFIX else np.ones_like(inW)
    if QFIX: PdA = PdA * np.where(inW, 1 - pou(PX), 1.0)
    # gal sources kept where WPREV has no coverage (x < its origin)
else:
    keepP = np.ones_like(inW)
def BS_srcs(k):
    out_ = []
    if wprev is not None and k == 0:
        _o = (WdA > 0); out_.append((WX[_o], WY[_o], Wom[k][_o] * WdA[_o]))
    if wprev is not None and k in FA: out_.append((FX, FY, FA[k] * FW))
    return out_
def BS(k, tx, ty):
    """psi of omega_k (all sources) at targets: -(1/2pi) int omega log|x - x'| dA'"""
    res = np.zeros(len(tx), complex)
    if os.environ.get('HMODE') == 'trace':      # 508: exterior = BS of vorticity OUTSIDE r = RP + harmonic exterior extension of the gal trace
        srcs = []
        if wprev is not None and k == 0:
            _o = (WdA > 0) & (np.hypot(WX, WY) > RP); srcs.append((WX[_o], WY[_o], Wom[k][_o] * WdA[_o]))
        if wprev is not None and k in FA:
            _o = np.hypot(FX, FY) > RP; srcs.append((FX[_o], FY[_o], FA[k][_o] * FW[_o]))
    else:
        srcs = [(PX[keepP], PY[keepP], Pom[k][keepP] * PdA[keepP])]
        if wprev is not None and k == 0: srcs.append((WX[WdA > 0], WY[WdA > 0], Wom[k][WdA > 0] * WdA[WdA > 0]))
        if wprev is not None and k in FA: srcs.append((FX, FY, FA[k] * FW))
    for sx, sy, q in srcs:
        for i in range(0, len(tx), 64):
            d2 = (tx[i:i + 64, None] - sx[None, :]) ** 2 + (ty[i:i + 64, None] - sy[None, :]) ** 2
            res[i:i + 64] += -(np.log(np.maximum(d2, 1e-300)) / 2) @ q / (2 * np.pi)
    return res
# ---- harmonic part H_k from gal on two circles (fit c_m r^-|m| + d_m r^|m|; m = 0: c0 + G log r)
RH = (0.4 * RP, 0.75 * RP) if RP < 60 else (25.0, 45.0); NH = 256; thh = 2 * np.pi * np.arange(NH) / NH; MH = 12
if os.environ.get('RHS'): RH = tuple(float(v) for v in os.environ['RHS'].split(','))
HMODE = os.environ.get('HMODE', 'cd')   # 'cd': c_m r^-|m| + d_m r^|m| on two circles (legacy); 'c': exterior-only LSQ over all circles
MH = int(os.environ.get('MH', MH))
Hc = {}
for k in range(0, K + 1):
    hm = []
    for rh in RH:
        tx, ty = rh * np.cos(thh), rh * np.sin(thh)
        oo = sample(tx, ty)
        h = oo[k][0] - (ty if k == 0 else 0) - BS(k, tx, ty)
        hm.append(np.fft.fft(h) / NH)
    co = {}
    if HMODE == 'trace':     # gal's trace at r = RP in the closure convention (state + tabulated lift + base), minus BS of the outside vorticity
        _Tg = gb.trace_coeffs(core.basis, c, RP)[K + k]; _L = gb._lift_trace(K, M)
        if not np.isscalar(_L): _Tg = _Tg + _L[K + k]
        if k == 0: _Tg = _Tg + gb._base_trace(RP, M).T
        _txo, _tyo = RP * np.cos(thh), RP * np.sin(thh)
        # exact Fourier coefficients of BS_out on r = RP (all sources at rho > RP): no near-singular quadrature
        _b0 = np.zeros(NH, complex); _b1 = np.zeros(NH, complex)
        for sx, sy, q in BS_srcs(k):
            rho_ = np.hypot(sx, sy); phi_ = np.arctan2(sy, sx); ok = rho_ > RP; rho_, phi_, q_ = rho_[ok], phi_[ok], q[ok]
            _b0[0] += -np.sum(q_ * np.log(rho_)) / (2 * np.pi)
            for m in range(1, MH + 1):
                w_ = q_ * (RP / rho_) ** m
                cp = np.sum(w_ * np.exp(-1j * m * phi_)); cm = np.sum(w_ * np.exp(1j * m * phi_))
                _b0[m % NH] += cp / (2 * m) / (2 * np.pi); _b0[-m % NH] += cm / (2 * m) / (2 * np.pi)
                _b1[m % NH] += cp / (2 * RP) / (2 * np.pi); _b1[-m % NH] += cm / (2 * RP) / (2 * np.pi)
        _y0 = np.fft.fft(_tyo) / NH if k == 0 else 0 * _b0; _y1 = np.fft.fft(np.sin(thh)) / NH if k == 0 else 0 * _b0
        for m in range(-MH, MH + 1):
            h0 = _Tg[M + m, 0] - _b0[m % NH] - _y0[m % NH]
            if m == 0:
                h1 = _Tg[M, 1] - _b1[0] - _y1[0]; Gm = RP * h1; co[0] = (h0 - Gm * np.log(RP), Gm)
            else:
                co[m] = (h0 * RP ** abs(m), 0.0)
        Hc[k] = co; continue
    if HMODE == 'c':
        for m in range(-MH, MH + 1):
            av = np.array([h_[m % NH] for h_ in hm])
            if m == 0:
                A_ = np.c_[np.ones(len(RH)), np.log(RH)]; s_ = np.linalg.lstsq(A_, av, rcond=None)[0]; co[0] = (s_[0], s_[1])
            elif abs(m) <= int(os.environ.get('HD', 0)):     # low |m|: keep the r^|m| (uniform-stream / far-field) term
                A_ = np.c_[np.array(RH) ** -abs(m), np.array(RH) ** abs(m)]; s_ = np.linalg.lstsq(A_, av, rcond=None)[0]; co[m] = (s_[0], s_[1])
            else:
                A_ = np.array(RH) ** -abs(m); co[m] = (np.dot(A_, av) / np.dot(A_, A_), 0.0)
        Hc[k] = co; continue
    for m in range(-MH, MH + 1):
        a1, a2 = hm[0][m % NH], hm[1][m % NH]
        if m == 0:
            Gm = (a2 - a1) / np.log(RH[1] / RH[0]); co[0] = (a1 - Gm * np.log(RH[0]), Gm)
        else:
            A_ = np.array([[RH[0] ** -abs(m), RH[0] ** abs(m)], [RH[1] ** -abs(m), RH[1] ** abs(m)]])
            co[m] = np.linalg.solve(A_, [a1, a2])
    Hc[k] = co
dmax = max(abs(Hc[k][m][1]) * RP ** abs(m) for k in Hc for m in Hc[k] if m != 0)
print('H fit: max |d_m| 100^|m| (interior-type, should be ~0 once W supplies all vorticity) = %.3e' % dmax)
def H(k, tx, ty):
    r = np.hypot(tx, ty); t = np.arctan2(ty, tx); co = Hc[k]
    v = co[0][0] + co[0][1] * np.log(r)
    for m in co:
        if m != 0: v = v + co[m][0] * r ** -abs(m) * np.exp(1j * m * t)
    return v
def psi_ext(k, tx, ty):
    return BS(k, tx, ty) + H(k, tx, ty) + (ty if k == 0 else 0)
# ---- 2. lateral data
nLat = np.where(lat & fin)[0]
LATd = {}
nLat = nLat[xf[nLat] <= float(os.environ.get('XLF', 2000)) + 1e-9]
pl = psi_ext(0, xf[nLat], yv[nLat]); phiL = np.zeros(len(xf)); phiL[nLat] = np.real(pl) - yv[nLat]
# far lateral nodes (x > XLF, incl. infinity): constant extrapolation from the last node <= XLF (BS of the truncated wake is unreliable there)
XLF = float(os.environ.get('XLF', 2000))
for sgn in (1, -1):
    side = lat & (np.sign(ef) == sgn); far = side & ~(np.where(fin, xf, np.inf) <= XLF); near = np.where(side & fin & (xf <= XLF))[0]
    phiL[far] = phiL[near[np.argmax(xf[near])]]
LATd['phi'] = phiL
if os.environ.get('LATMODE', 'neu') == 'neu':
    dy_ = 1e-3; up_ = np.zeros(len(xf)); sel_ = nLat[np.sign(ef[nLat]) > 0]
    uu = (np.real(psi_ext(0, xf[sel_], yv[sel_] + dy_)) - np.real(psi_ext(0, xf[sel_], yv[sel_] - dy_))) / (2 * dy_)
    up_[sel_] = np.sqrt(nu * xf[sel_]) * (uu - 1.0)
    far = lat & (np.sign(ef) > 0) & ~np.isin(np.arange(len(xf)), sel_)      # beyond XLF / infinity: u -> 1
    up_[far] = 0.0
    LATd['phiy'] = up_
    print('lateral Neumann data: max |sqrt(nu x)(u-1)| = %.3e' % abs(up_).max())
for k in range(1, KW + 1):
    v = np.zeros(len(xf), complex); st = nLat[xf[nLat] <= 2000 + 1e-9]; v[st] = psi_ext(k, xf[st], yv[st]); LATd['ps%d' % k] = v
# 473: lateral nodes INSIDE the gal disc (r < RP): the exterior expansion H (r^{-|m|}, fitted at r = RP) diverges there;
# use gal's own field, which is the actual solution in r < RP.
if os.environ.get('LATGAL', '1') == '1':
    gg = {'__file__': os.path.join(here, 'w_s1.py')}; exec(open(os.path.join(here, 'w_s1.py')).read().split('F = sample_chunked')[0], gg)
    rL = np.hypot(np.where(fin, xf, 0), yv); ins = np.where(lat & fin & (rL < RP - 1e-9))[0]
    if len(ins):
        og = gg['sample_chunked'](xf[ins], yv[ins], 400)
        old1 = LATd['ps1'][ins].copy() if 'ps1' in LATd else None
        # 903: smooth hand-over in r instead of a jump at RP (the jump, ~6e-5 at k = 1, put a kink in W's lateral data and stalled its convergence)
        from scipy.special import erf as _erf
        be_ = 0.5 * (1 + _erf((rL[ins] - (RP - 2.8)) / 0.9)) if os.environ.get('LATBLEND', '1') == '1' else np.zeros(len(ins))   # weight of the exterior value
        _m = rL[ins] > RP - 6; print('lateral gal-ext, r > RP-6: phi %.1e' % abs(np.real(og[0][0])[_m] - yv[ins][_m] - LATd['phi'][ins][_m]).max(), ' '.join('ps%d %.1e' % (k, abs(og[k][0][_m] - LATd['ps%d' % k][ins][_m]).max()) for k in range(1, KW + 1)))
        LATd['phi'][ins] = (1 - be_) * (np.real(og[0][0]) - yv[ins]) + be_ * LATd['phi'][ins]
        if 'phiy' in LATd:
            pos = ins[np.sign(ef[ins]) > 0]; jp = np.isin(ins, pos)
            LATd['phiy'][pos] = (1 - be_[jp]) * np.sqrt(nu * xf[pos]) * (np.real(og[0][2])[jp] - 1.0) + be_[jp] * LATd['phiy'][pos]
        for k in range(1, KW + 1): LATd['ps%d' % k][ins] = (1 - be_) * og[k][0] + be_ * LATd['ps%d' % k][ins]
        print('lateral data: %d nodes inside r < %g replaced by gal values (k=1 change max %.3e)' % (len(ins), RP, abs(LATd['ps1'][ins] - old1).max() if old1 is not None else 0))
np.savez(os.path.join(out, 'lat.npz'), **LATd)
# ---- 3. run W
wout = os.path.join(out, 'w.npz')
wenv = dict(WENV, INFLOW=os.path.join(out, 'inflow.npz'), DUMP=wout)
if wprev is not None: wenv['LAT'] = os.path.join(out, 'lat.npz')
# 477: memory-lean staging. STAGE=prep: write the W environment and stop (frees the gal core before W runs);
# STAGE=post: skip the W run, reuse out/w.npz.  Default: old behaviour (W as a child of this process).
STAGE = os.environ.get('STAGE', '')
if STAGE == 'prep':
    import json; json.dump({k: v for k, v in wenv.items() if isinstance(v, str)}, open(os.path.join(out, 'wenv.json'), 'w')); print('prep done'); sys.exit(0)
if STAGE != 'post':
    r = subprocess.run([sys.executable, os.path.join(here, 'w_s3.py')], env=wenv,
                       capture_output=True, text=True)
    print('\n'.join([l for l in r.stdout.splitlines() if l.startswith(('outer', 'PROBE', 'deficit'))][-8:]));
    if r.returncode: print(r.stderr[-3000:]); sys.exit(1)
print('W done; rerun couple with WPREV to include W vorticity in BS/H.' if wprev is None else '')
# ---- 4. traces on r = 100 and g
Wd2 = np.load(wout)
TRR = float(os.environ.get('TRR', RP))   # trace radius (diagnostic: may differ from gal's R)
NTT = 4 * M + 4; tht = 2 * np.pi * np.arange(NTT) / NTT; dr = np.cos(np.pi * np.arange(9) / 8) * 0.5; rr = TRR + dr
_ONE = os.environ.get('HMODE') == 'trace'
if _ONE: dr = 0.5 * (np.cos(np.pi * np.arange(9) / 8) + 1.0); rr = TRR + dr   # one-sided [R, R+1]: the exterior form is valid only for r >= R
def w_psi(k, x, y, which='psi'):
    """psi_k from the W solution at (x, y) inside the strip (barycentric in s per domain, in eta)."""
    s1, first, last, XE, LL, NEw = Wd2['s1'], Wd2['first'], Wd2['last'], Wd2['XE'], float(Wd2['LL']), int(Wd2['NE'])
    ns, ne = len(s1), NEw + 1; eta = Wd2['eta']
    if which == 'om': F = Wd2['Wv'] if k == 0 else (Wd2['a%d' % k] if ('a%d' % k) in Wd2.files else None)
    else: F = (Wd2['phi'] if k == 0 else Wd2['ps%d' % k] if ('ps%d' % k) in Wd2.files else None)
    if F is None: return None
    out_ = np.zeros(len(x), complex)
    for i, (xx, yy) in enumerate(zip(x, y)):
        st = np.log(xx / X0W); d = min(max(np.searchsorted(XE, xx) - 1, 0), len(XE) - 1)
        idx = np.arange(first[d], last[d] + 1); sd = s1[idx]; Nn = len(idx) - 1
        tt = 2 * (st - sd[0]) / (sd[-1] - sd[0]) - 1; tn = -np.cos(np.pi * np.arange(Nn + 1) / Nn)
        w = np.r_[0.5, np.ones(Nn - 1), 0.5] * (-1) ** np.arange(Nn + 1); dd = tt - tn; dd[abs(dd) < 1e-13] = 1e-13
        col = (w / dd) @ F.reshape(ns, ne)[idx] / np.sum(w / dd)
        et = yy / np.sqrt(nu * xx); w2 = np.r_[0.5, np.ones(NEw - 1), 0.5] * (-1) ** np.arange(NEw + 1); BMw = float(Wd2['EMAP']) if 'EMAP' in Wd2.files else 0.0; EMw = float(Wd2['EM']) if 'EM' in Wd2.files else eta[-1]
        tq = (np.arcsinh(et * np.sinh(BMw) / EMw) / BMw) if BMw > 0 else et / EMw; tnode = (Wd2['te'] if 'te' in Wd2.files else eta / EMw)
        d2 = tq - tnode; d2[abs(d2) < 1e-13] = 1e-13
        out_[i] = np.sum(w2 * col / d2) / np.sum(w2 / d2)
    if which == 'om' and k == 0: return out_ / x
    if k == 0: return out_ + y
    # 903: exact phase.  It was np.interp between W nodes: piecewise linear, error ~1e-6 in psi_1 but ~1e-5 in d psi_1/dr, grid dependent.
    b2_ = float(os.environ.get('UC0', 0.0245)) * np.sqrt(130.0); PP_ = lambda z: z + 2 * b2_ * np.sqrt(z) + 2 * b2_ ** 2 * np.log(np.sqrt(z) - b2_)
    ph_ = np.exp(-1j * k * Om * (PP_(np.asarray(x)) - PP_(X0W)))
    if which == 'psi' and ('H%d' % k) in Wd2.files:          # 508: HSPLIT -- psi_k = e^{-ik Phi} H_k + psi^loc; H stored raw
        return out_ * ph_ + w_psi_raw(Wd2['H%d' % k], x, y)
    return out_ * ph_
def w_psi_raw(F, x, y):
    s1, first, last, XE, NEw = Wd2['s1'], Wd2['first'], Wd2['last'], Wd2['XE'], int(Wd2['NE']); ns, ne = len(s1), NEw + 1; eta = Wd2['eta']
    out_ = np.zeros(len(x), complex)
    for i, (xx, yy) in enumerate(zip(x, y)):
        st = np.log(xx / X0W); d = min(max(np.searchsorted(XE, xx) - 1, 0), len(XE) - 1)
        idx = np.arange(first[d], last[d] + 1); sd = s1[idx]; Nn = len(idx) - 1
        tt = 2 * (st - sd[0]) / (sd[-1] - sd[0]) - 1; tn = -np.cos(np.pi * np.arange(Nn + 1) / Nn)
        w = np.r_[0.5, np.ones(Nn - 1), 0.5] * (-1) ** np.arange(Nn + 1); dd = tt - tn; dd[abs(dd) < 1e-13] = 1e-13
        col = (w / dd) @ F.reshape(ns, ne)[idx] / np.sum(w / dd)
        et = yy / np.sqrt(nu * xx); w2 = np.r_[0.5, np.ones(NEw - 1), 0.5] * (-1) ** np.arange(NEw + 1); BMw = float(Wd2['EMAP']) if 'EMAP' in Wd2.files else 0.0; EMw = float(Wd2['EM']) if 'EM' in Wd2.files else eta[-1]
        tq = (np.arcsinh(et * np.sinh(BMw) / EMw) / BMw) if BMw > 0 else et / EMw; tnode = (Wd2['te'] if 'te' in Wd2.files else eta / EMw)
        d2 = tq - tnode; d2[abs(d2) < 1e-13] = 1e-13
        out_[i] = np.sum(w2 * col / d2) / np.sum(w2 / d2)
    return out_
cl = gb.closure_for(M, TRR, 50.0)
D = float(np.real(gb.drag_functional(core.basis, c, 0.04)[0][K]))
gA = np.zeros((2 * K + 1, 2 * M + 1), complex); gB = np.zeros_like(gA)
Tsave = {}
for k in range(0, min(K, int(os.environ.get('KPOST', K))) + 1):   # 901: KPOST limits the output harmonics (resolution tests)
    P = np.zeros((len(rr), NTT), complex); PO = np.zeros((len(rr), NTT), complex)
    for i, r_ in enumerate(rr):
        tx, ty = r_ * np.cos(tht), r_ * np.sin(tht)
        etaT = np.abs(ty) / np.sqrt(nu * tx.clip(1)); _p0, _p1 = [float(v) for v in os.environ.get('PSICHI', '7,7.95').split(',')]; strip = (tx >= X0W) & (etaT <= _p1)   # 901: psi blend moved out (was 4.5-7.5: near-singular log quadrature there)
        v = psi_ext(k, tx, ty)
        if k <= KW and strip.any():
            wv = w_psi(k, tx[strip], ty[strip])
            if wv is not None:
                z_ = np.clip((etaT[strip] - _p0) / (_p1 - _p0), 0, 1); chi = 1 - z_ ** 3 * (10 - 15 * z_ + 6 * z_ ** 2)   # C2 step 1 -> 0 on eta 4.5..7.5
                v[strip] = chi * wv + (1 - chi) * v[strip]
        P[i] = v
        wo = np.zeros(NTT, complex)
        if k <= KW and strip.any():
            e0_, e1_ = [float(v) for v in os.environ.get('OMCHI', '4.5,7.5').split(',')]     # 899: vorticity trace has its own cutoff; it is still ~1e-2 at eta = 4.5
            so_ = (tx >= X0W) & (etaT <= e1_); wv2 = w_psi(k, tx[so_], ty[so_], 'om')
            zo_ = np.clip((etaT[so_] - e0_) / (e1_ - e0_), 0, 1)
            if wv2 is not None: wo[so_] = (1 - zo_ ** 3 * (10 - 15 * zo_ + 6 * zo_ ** 2)) * wv2
        PO[i] = wo
    Pm = np.fft.fft(P, axis=1) / NTT                           # (9, NTT) Fourier in theta
    Pm = np.concatenate([Pm[:, -M:], Pm[:, :M + 1]], axis=1)   # m = -M..M
    # radial derivatives at r = 100 from the 9-point Chebyshev fit
    V = np.polynomial.chebyshev.chebfit((dr - 0.5) / 0.5 if _ONE else dr / 0.5, Pm, 8)
    T = np.zeros((4, 2 * M + 1), complex)
    for dd in range(4):
        T[dd] = np.polynomial.chebyshev.chebval(-1.0 if _ONE else 0.0, np.polynomial.chebyshev.chebder(V, dd) if dd else V) / 0.5 ** dd
    if os.environ.get('OMTRACE', '1') == '1':
        POm = np.fft.fft(PO, axis=1) / NTT; POm = np.concatenate([POm[:, -M:], POm[:, :M + 1]], axis=1)
        VO = np.polynomial.chebyshev.chebfit((dr - 0.5) / 0.5 if _ONE else dr / 0.5, POm, 8); _e = -1.0 if _ONE else 0.0
        om_ = np.polynomial.chebyshev.chebval(_e, VO); omr = np.polynomial.chebyshev.chebval(_e, np.polynomial.chebyshev.chebder(VO, 1)) / 0.5
        mm = np.arange(-M, M + 1); Rr = RP
        T[2] = -om_ - T[1] / Rr + mm ** 2 * T[0] / Rr ** 2
        T[3] = -omr - T[2] / Rr + T[1] / Rr ** 2 + mm ** 2 * T[1] / Rr ** 2 - 2 * mm ** 2 * T[0] / Rr ** 3
    A_, B_ = cl.rows(k, Om, T, D); gA[K + k] = A_; gB[K + k] = B_; Tsave[k] = T
    if os.environ.get('TRDUMP'):
        globals().setdefault('_TRD', {})['P%d' % k] = P[4]; _TRD['strip'] = strip; _TRD['th'] = tht
        _gt = sample(TRR * np.cos(tht), TRR * np.sin(tht)); _TRD['G%d' % k] = _gt[k][0]
        if k == min(K, 2): np.savez(os.environ['TRDUMP'], **_TRD)
    if k > 0: gA[K - k] = np.conj(A_[::-1]); gB[K - k] = np.conj(B_[::-1])
np.savez(os.path.join(out, 'g.npz'), gA=gA, gB=gB, K=K, M=M, Om=Om, D=D)
if os.environ.get('GOWN'):
    _Tg = gb.trace_coeffs(core.basis, c, RP); _T0 = gb._base_trace(RP, M); _gA = np.zeros_like(gA); _gB = np.zeros_like(gB)
    for k in range(-K, K + 1):
        _Tk = _Tg[K + k].T.copy() + (_T0 if k == 0 else 0); _gA[K + k], _gB[K + k] = cl.rows(k, Om, _Tk, D)
    np.savez(os.environ['GOWN'], gA=_gA, gB=_gB, K=K, M=M, Om=Om, D=D)
for k in range(3):
    sp_ = abs(gA[K + k]); print('k %d |gA| by |m| bands 0-8,9-16,17-32,33-48: %.2e %.2e %.2e %.2e' % (k, sp_[M:M + 9].max(), sp_[M + 9:M + 17].max(), sp_[M + 17:M + 33].max(), sp_[M + 33:].max()))
# consistency: g on gal's own traces (what gal currently satisfies) vs g_ext
Tg = gb.trace_coeffs(core.basis, c, RP); T0 = gb._base_trace(RP, M); cur = np.load(os.environ['GPREV']) if os.environ.get('GPREV') else None
for k in range(0, 4):
    Tk = Tg[K + k].T.copy() + (T0 if k == 0 else 0)
    print('k %d: max|g_A ext| %.4e  max|g_B ext| %.4e ; max|psi trace gal - ext| %.3e' % (k, abs(gA[K + k]).max(), abs(gB[K + k]).max(), abs(Tk[0] - Tsave[k][0]).max()))
    _dd = abs(Tk - Tsave[k]); _dd[:, M] = 0; print('   excl m=0: max diff d=0..3 %s at m %s' % (np.round(_dd.max(1), 5), _dd.argmax(1) - M)); print('   T diff by derivative d=0..3 (max over m): ' + ' '.join('%.2e' % abs(Tk[d] - Tsave[k][d]).max() for d in range(4)) + '  |Tg| ' + ' '.join('%.1e' % abs(Tk[d]).max() for d in range(4)))
print('Omega %.8f  D %.6f' % (Om, D))
