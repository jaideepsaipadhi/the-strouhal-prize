"""845: couple.py (HMODE c, production recipe) prep/post as jax functions of
   gal point values (P) and W states (y for traces, yp = WPREV for BS/H sources).  Affine; tangent/transpose by jax.
   Geometry and fixed weights are built once in numpy, mirroring couple.py line by line."""
import os, sys, json, numpy as np, jax, jax.numpy as jnp
from scipy.integrate import quad
jax.config.update('jax_enable_x64', True)
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(here, '..', 'gal'))
exec(open(os.path.join(here, 'ga_from_w.py')).read().split('D = np.load')[0])          # ccw
nu = 0.04
class Geo: pass
def setup(wenv_path, orb, wprev, wcur):
    e = json.load(open(wenv_path)); [os.environ.__setitem__(k, str(v)) for k, v in e.items()]
    os.environ['ORB'] = orb
    g = {'__file__': os.path.join(here, 'w_s1.py')}; exec(open(os.path.join(here, 'w_s1.py')).read().split('F = sample_chunked')[0], g)
    G = Geo(); G.g = g; G.core, G.c, G.K, G.M, G.sample, G.mv = g['core'], g['c'], g['K'], g['M'], g['sample'], g['mv']; G.Om = float(g['Om'])
    G.RP = float(os.environ.get('RP', 48)); G.X0W = float(os.environ.get('X0W', 36)); G.EM = float(os.environ.get('EMW', 8.0)); G.KW = int(os.environ.get('KW', 6))
    K, M, RP, X0W, EM, KW = G.K, G.M, G.RP, G.X0W, G.EM, G.KW
    G.wgrid = np.load(os.path.join(os.path.dirname(wcur), 'wgrid.npz')); xf, ef, yv = G.wgrid['xf'], G.wgrid['ef'], G.wgrid['yv']
    G.xf, G.ef, G.yv, G.fin = xf, ef, yv, np.isfinite(xf)
    # ---- gal vorticity source quadrature (couple.py 'vorticity sources')
    NR, NT = int(os.environ.get('NR', 240)), int(os.environ.get('NT', 512))
    xg, wg = np.polynomial.legendre.leggauss(NR); u = (1 + xg) / 2
    rho = 1 + (RP - 1) * u ** 2; wr = wg / 2 * 2 * (RP - 1) * u
    th = 2 * np.pi * np.arange(NT) / NT
    PX = (rho[:, None] * np.cos(th)).ravel(); PY = (rho[:, None] * np.sin(th)).ravel(); PdA = ((wr * rho)[:, None] * np.ones(NT) * 2 * np.pi / NT).ravel()
    inW = (PX >= X0W) & (np.abs(PY) <= EM * np.sqrt(nu * np.maximum(PX, 1e-9)))
    G.rho, G.thq, G.NT = rho, th, NT
    # ---- WPREV sources (geometry, weights); values are linear in yp
    Wd = np.load(wprev); G.Wd = Wd
    s1, first, last, XE, LL, NEw = Wd['s1'], Wd['first'], Wd['last'], Wd['XE'], float(Wd['LL']), int(Wd['NE'])
    X0P = float(XE[0]); ns, ne = len(s1), NEw + 1; ws = np.zeros(ns)
    for d in range(len(XE)):
        idx = np.arange(first[d], last[d] + 1); N = len(idx) - 1; w = ccw(N)
        if d < len(XE) - 1: ws[idx] += w * (s1[idx[-1]] - s1[idx[0]]) / 2
        else:
            t = -np.cos(np.pi * np.arange(N + 1) / N)
            with np.errstate(divide='ignore'): jac = 2 * LL / (1 - t) ** 2
            jac[-1] = 0.0; ws[idx] += w * jac
    EMp = float(Wd['EM']); BMp = float(Wd['EMAP']) if 'EMAP' in Wd.files else 0.0
    we = ccw(NEw) * EMp * BMp * np.cosh(BMp * Wd['te']) / np.sinh(BMp) if BMp > 0 else ccw(NEw) * EMp
    xfW = Wd['xf']; finW = np.isfinite(xfW); Xs = np.where(finW, xfW, 1.0).reshape(ns, ne)
    WdA = ((ws[:, None] * Xs) * (we[None, :] * np.sqrt(nu * Xs))).ravel()
    WdA = np.where(finW & (np.where(finW, xfW, np.inf) < 1e6), WdA, 0.0)
    WX, WY = np.where(finW, xfW, 0.0), np.where(finW, Wd['ef'] * np.sqrt(nu * np.where(finW, xfW, 1.0)), 0.0)
    G.wk0 = WdA > 0; G.WX0, G.WY0, G.WdA0 = WX[G.wk0], WY[G.wk0], WdA[G.wk0]; G.invx = np.where(finW, 1 / np.where(finW, xfW, 1), 0.0)[G.wk0]
    UC0 = float(os.environ.get('UC0', 0.0245)); KWp = int(Wd['KW']); G.KWp = KWp; etaW = Wd['eta']
    FX, FY, FW, Bms, Phs, idxs = [], [], [], [], [], []
    for d in range(len(XE) - 1):
        if XE[d] >= 2000 - 1e-9: break
        idx = np.arange(first[d], last[d] + 1); Nn = len(idx) - 1; tn = -np.cos(np.pi * np.arange(Nn + 1) / Nn)
        xa, xb = XE[d], XE[d + 1]; NF = int(max(80, 12 * (xb - xa) / (2 * np.pi / (G.Om / 0.95)) * KW))
        xg_ = np.linspace(xa, xb, NF + 1); xm = 0.5 * (xg_[1:] + xg_[:-1]); dxm = np.diff(xg_)
        tt = 2 * (np.log(xm / X0P) - s1[idx[0]]) / (s1[idx[-1]] - s1[idx[0]]) - 1
        wb = np.r_[0.5, np.ones(Nn - 1), 0.5] * (-1) ** np.arange(Nn + 1); dd = tt[:, None] - tn[None, :]; dd[abs(dd) < 1e-14] = 1e-14
        Bm = (wb / dd) / np.sum(wb / dd, axis=1, keepdims=True)
        zz = np.linspace(X0P, xb, 20001); f_ = -G.Om / (1 - UC0 * np.sqrt(130.0 / zz))
        Phz = np.concatenate([[0], np.cumsum(0.5 * (f_[1:] + f_[:-1]) * np.diff(zz))]); Ph = np.interp(xm, zz, Phz)
        Bms.append(Bm); Phs.append(Ph); idxs.append(idx)
        FX.append(np.repeat(xm, ne)); FY.append((np.sqrt(nu * xm)[:, None] * etaW[None, :]).ravel())
        FW.append((dxm[:, None] * (we[None, :] * np.sqrt(nu * xm)[:, None])).ravel())
    G.FX, G.FY, G.FW = map(np.concatenate, (FX, FY, FW)); G.Bms, G.Phs, G.idxs, G.nsW, G.neW = Bms, Phs, idxs, ns, ne
    keepP = ~(inW & (PX >= X0P))
    G.PX, G.PY, G.PdA = PX[keepP], PY[keepP], PdA[keepP]; G.keepP = keepP
    return G
def street_src(G, a_k, k):
    """FA[k]: fine street source strengths from WPREV envelope a_k (linear)."""
    out = []
    for Bm, Ph, idx in zip(G.Bms, G.Phs, G.idxs):
        Ak = a_k.reshape(G.nsW, G.neW)[idx]
        out.append(((Bm @ Ak) * jnp.exp(1j * k * Ph)[:, None]).ravel())
    return jnp.concatenate(out)
def bs(tx, ty, sx, sy, q, ch=int(os.environ.get("BSCH", 16))):
    """psi = -(1/2pi) sum q log|t - s|  (chunked over targets)."""
    nt = len(tx); pad = (-nt) % ch; tx_ = np.r_[tx, np.zeros(pad)].reshape(-1, ch); ty_ = np.r_[ty, np.zeros(pad)].reshape(-1, ch)
    sxj, syj = jnp.asarray(sx), jnp.asarray(sy)
    @jax.checkpoint
    def f(_, t):
        d2 = (t[0][:, None] - sxj[None, :]) ** 2 + (t[1][:, None] - syj[None, :]) ** 2
        return None, -(jnp.log(jnp.maximum(d2, 1e-300)) / 2) @ q / (2 * np.pi)
    _, r = jax.lax.scan(f, None, (jnp.asarray(tx_), jnp.asarray(ty_)))
    return r.ravel()[:nt]
# ---------------------------------------------------------------- point sets the exterior reads from gal
def points(G):
    RH = tuple(float(v) for v in os.environ.get('RHS', '42,45,48').split(',')); NH = 256; thh = 2 * np.pi * np.arange(NH) / NH
    G.RH, G.NH, G.thh = RH, NH, thh; G.MH = int(os.environ.get('MH', 12)); G.HD = int(os.environ.get('HD', 0))
    G.Hx = np.concatenate([rh * np.cos(thh) for rh in RH]); G.Hy = np.concatenate([rh * np.sin(thh) for rh in RH])
    lat = np.zeros(len(G.xf), bool); latE = np.abs(G.ef) == G.EM
    # lateral nodes: lat = latE & ~inflow (inflow = first s column)
    ns = len(G.xf) // (len(np.unique(G.ef)))
    sidx = np.repeat(np.arange(ns), len(G.xf) // ns); lat = latE & (sidx != 0)
    G.lat = lat
    nLat = np.where(lat & G.fin)[0]; G.XLF = float(os.environ.get('XLF', 2000)); nLat = nLat[G.xf[nLat] <= G.XLF + 1e-9]; G.nLat = nLat
    rL = np.hypot(np.where(G.fin, G.xf, 0), G.yv); G.ins = np.where(lat & G.fin & (rL < G.RP - 1e-9))[0]
    return G
def BSk(G, k, tx, ty, omq, yp):
    q = omq[k] * G.PdA
    r = bs(tx, ty, G.PX, G.PY, q)
    if k == 0: r = r + bs(tx, ty, G.WX0, G.WY0, (yp['Wv'][G.wk0] * G.invx) * G.WdA0)
    if 1 <= k <= G.KWp: r = r + bs(tx, ty, G.FX, G.FY, street_src(G, yp['a%d' % k], k) * G.FW)
    return r
def Hfit(G, k, psiH, omq, yp):
    """couple.py HMODE c: per m, LSQ on circles of h = psi_gal - (y if k=0) - BS."""
    NH = G.NH; h = psiH[k] - (G.Hy if k == 0 else 0) - BSk(G, k, G.Hx, G.Hy, omq, yp)
    hm = [jnp.fft.fft(h[i * NH:(i + 1) * NH]) / NH for i in range(len(G.RH))]
    co = {}
    RH = np.array(G.RH)
    for m in range(-G.MH, G.MH + 1):
        av = jnp.stack([h_[m % NH] for h_ in hm])
        if m == 0:
            A_ = np.c_[np.ones(len(RH)), np.log(RH)]; s_ = np.linalg.pinv(A_) @ av; co[0] = (s_[0], s_[1])
        elif abs(m) <= G.HD:
            A_ = np.c_[RH ** -abs(m), RH ** abs(m)]; s_ = np.linalg.pinv(A_) @ av; co[m] = (s_[0], s_[1])
        else:
            A_ = RH ** -abs(m); co[m] = (jnp.dot(A_, av) / np.dot(A_, A_), 0.0)
    return co
def Hval(co, tx, ty):
    r = np.hypot(tx, ty); t = np.arctan2(ty, tx); v = co[0][0] + co[0][1] * np.log(r)
    for m in co:
        if m != 0: v = v + co[m][0] * r ** -abs(m) * np.exp(1j * m * t)
    return v
def psi_ext(G, k, tx, ty, co, omq, yp):
    return BSk(G, k, tx, ty, omq, yp) + Hval(co[k], tx, ty) + (ty if k == 0 else 0)
def lat_data(G, P, yp):
    """LAT dict (phi, phiy, ps_k) as in couple.py section 2 (LATMODE neu, LATGAL 1)."""
    co = {k: Hfit(G, k, P['psiH'], P['omq'], yp) for k in range(0, G.K + 1)}
    xf, yv, ef, nLat = G.xf, G.yv, G.ef, G.nLat; n = len(xf)
    pl = psi_ext(G, 0, xf[nLat], yv[nLat], co, P['omq'], yp)
    phiL = jnp.zeros(n).at[nLat].set(jnp.real(pl) - yv[nLat])
    for sgn in (1, -1):
        side = G.lat & (np.sign(ef) == sgn); far = side & ~(np.where(G.fin, xf, np.inf) <= G.XLF); near = np.where(side & G.fin & (xf <= G.XLF))[0]
        phiL = phiL.at[np.where(far)[0]].set(phiL[near[np.argmax(xf[near])]])
    dy_ = 1e-3; sel_ = nLat[np.sign(ef[nLat]) > 0]
    uu = (jnp.real(psi_ext(G, 0, xf[sel_], yv[sel_] + dy_, co, P['omq'], yp)) - jnp.real(psi_ext(G, 0, xf[sel_], yv[sel_] - dy_, co, P['omq'], yp))) / (2 * dy_)
    up_ = jnp.zeros(n).at[sel_].set(np.sqrt(nu * xf[sel_]) * (uu - 1.0))
    L = {'phi': phiL, 'phiy': up_}
    st = nLat[xf[nLat] <= 2000 + 1e-9]
    for k in range(1, G.KW + 1): L['ps%d' % k] = jnp.zeros(n, complex).at[st].set(psi_ext(G, k, xf[st], yv[st], co, P['omq'], yp))
    ins = G.ins
    if len(ins):
        L['phi'] = L['phi'].at[ins].set(jnp.real(P['psiIn'][0]) - yv[ins])
        pos = ins[np.sign(ef[ins]) > 0]; jp = np.isin(ins, pos)
        L['phiy'] = L['phiy'].at[pos].set(np.sqrt(nu * xf[pos]) * (jnp.real(P['uIn'][0])[jp] - 1.0))
        for k in range(1, G.KW + 1): L['ps%d' % k] = L['ps%d' % k].at[ins].set(P['psiIn'][k])
    return L, co
def gal_points(G, sample_fn=None):
    """full (affine) point values from the production sampler, for the forward check."""
    s = sample_fn or G.sample
    def chunked(x, y, ch=400):
        out = None
        for i in range(0, len(x), ch):
            o = s(x[i:i + ch], y[i:i + ch]); out = o if out is None else {k: tuple(np.r_[a, b] for a, b in zip(out[k], o[k])) for k in o}
        return out
    P = {}
    oH = chunked(G.Hx, G.Hy); P['psiH'] = {k: jnp.asarray(oH[k][0]) for k in range(0, G.K + 1)}
    oq = chunked(G.PX, G.PY, 2000); P['omq'] = {k: jnp.asarray(oq[k][1]) for k in range(0, G.K + 1)}
    if len(G.ins):
        oi = chunked(G.xf[G.ins], G.yv[G.ins]); P['psiIn'] = {k: jnp.asarray(oi[k][0]) for k in range(0, G.KW + 1)}; P['uIn'] = {0: jnp.asarray(oi[0][2])}
    return P
# ---------------------------------------------------------------- post: traces on r = RP -> closure rows (couple.py section 4)
def _interp_rows(Wd2, X0W, x, y):
    """sparse interpolation: value(x_i,y_i) = sum_j W[i,j] F[j] (barycentric in s per domain, then eta)."""
    s1, first, last, XE, NEw = Wd2['s1'], Wd2['first'], Wd2['last'], Wd2['XE'], int(Wd2['NE']); ns, ne = len(s1), NEw + 1
    BMw = float(Wd2['EMAP']) if 'EMAP' in Wd2.files else 0.0; EMw = float(Wd2['EM'])
    tnode = Wd2['te'] if 'te' in Wd2.files else Wd2['eta'] / EMw
    rows, cols, vals = [], [], []
    for i, (xx, yy) in enumerate(zip(x, y)):
        st = np.log(xx / X0W); d = min(max(np.searchsorted(XE, xx) - 1, 0), len(XE) - 1)
        idx = np.arange(first[d], last[d] + 1); sd = s1[idx]; Nn = len(idx) - 1
        tt = 2 * (st - sd[0]) / (sd[-1] - sd[0]) - 1; tn = -np.cos(np.pi * np.arange(Nn + 1) / Nn)
        w = np.r_[0.5, np.ones(Nn - 1), 0.5] * (-1) ** np.arange(Nn + 1); dd = tt - tn; dd[abs(dd) < 1e-13] = 1e-13
        ws = (w / dd) / np.sum(w / dd)
        et = yy / np.sqrt(nu * xx); w2 = np.r_[0.5, np.ones(NEw - 1), 0.5] * (-1) ** np.arange(NEw + 1)
        tq = (np.arcsinh(et * np.sinh(BMw) / EMw) / BMw) if BMw > 0 else et / EMw
        d2 = tq - tnode; d2[abs(d2) < 1e-13] = 1e-13; we = (w2 / d2) / np.sum(w2 / d2)
        Wt = np.outer(ws, we).ravel(); jj = (idx[:, None] * ne + np.arange(ne)[None, :]).ravel()
        rows.append(np.full(len(jj), i)); cols.append(jj); vals.append(Wt)
    return np.concatenate(rows), np.concatenate(cols), np.concatenate(vals), len(x)
def _apply(Wsp, F):
    r, c, v, n = Wsp; return jnp.zeros(n, F.dtype).at[r].add(v * F[c])
def post_setup(G, wcur):
    Wd2 = np.load(wcur); G.Wd2 = Wd2; M, K, RP = G.M, G.K, G.RP
    TRR = RP; NTT = 4 * M + 4; tht = 2 * np.pi * np.arange(NTT) / NTT; dr = np.cos(np.pi * np.arange(9) / 8) * 0.5; rr = TRR + dr
    G.NTT, G.tht, G.dr, G.rr = NTT, tht, dr, rr
    G.tr = []
    xfw = Wd2['xf']; finw = np.isfinite(xfw); col = xfw[finw][::int(Wd2['NE']) + 1]; phcol = Wd2['Phi1'][finw][::int(Wd2['NE']) + 1]
    for r_ in rr:
        tx, ty = r_ * np.cos(tht), r_ * np.sin(tht)
        etaT = np.abs(ty) / np.sqrt(nu * tx.clip(1)); strip = (tx >= G.X0W) & (etaT <= 7.5)
        z_ = np.clip((etaT[strip] - 4.5) / 3.0, 0, 1); chi = 1 - z_ ** 3 * (10 - 15 * z_ + 6 * z_ ** 2)
        Wsp = _interp_rows(Wd2, G.X0W, tx[strip], ty[strip])
        ph1 = np.array([np.interp(xx, col, phcol) for xx in tx[strip]])
        G.tr.append(dict(tx=tx, ty=ty, strip=strip, chi=chi, Wsp=Wsp, ph1=ph1))
    import gal_bc as gb; G.gb = gb
    G.cl = gb.closure_for(M, TRR, 50.0)
    return G
def g_rows(G, co, P, yp, y, D):
    K, M, KW = G.K, G.M, G.KW; NTT = G.NTT
    gA = []; gB = []
    for k in range(0, K + 1):
        Pk, POk = [], []
        for t in G.tr:
            v = psi_ext(G, k, t['tx'], t['ty'], co, P['omq'], yp); s = t['strip']; wo = jnp.zeros(NTT, complex)
            if k <= KW and s.any():
                if k == 0: wv = _apply(t['Wsp'], y['phi'].astype(complex)) + t['ty'][s]; wv2 = _apply(t['Wsp'], y['Wv'].astype(complex)) / t['tx'][s]
                else:
                    ph = np.exp(1j * k * t['ph1']); wv = _apply(t['Wsp'], y['ps%d' % k]) * ph; wv2 = _apply(t['Wsp'], y['a%d' % k]) * ph
                v = v.at[np.where(s)[0]].set(t['chi'] * wv + (1 - t['chi']) * v[s]); wo = wo.at[np.where(s)[0]].set(t['chi'] * wv2)
            Pk.append(v); POk.append(wo)
        Pm = jnp.fft.fft(jnp.stack(Pk), axis=1) / NTT; Pm = jnp.concatenate([Pm[:, -M:], Pm[:, :M + 1]], axis=1)
        Cf = np.linalg.pinv(np.polynomial.chebyshev.chebvander(G.dr / 0.5, 8))          # chebfit as a fixed linear map
        V = Cf @ Pm
        T = []
        for dd in range(4):
            cv = np.polynomial.chebyshev.chebder(np.eye(9), dd) if dd else np.eye(9)
            ev = np.polynomial.chebyshev.chebvander(np.array([0.0]), cv.shape[0] - 1)[0] @ cv / 0.5 ** dd
            T.append(ev @ V)
        POm = jnp.fft.fft(jnp.stack(POk), axis=1) / NTT; POm = jnp.concatenate([POm[:, -M:], POm[:, :M + 1]], axis=1)
        VO = Cf @ POm; e0 = np.polynomial.chebyshev.chebvander(np.array([0.0]), 8)[0]; e1 = np.polynomial.chebyshev.chebvander(np.array([0.0]), 7)[0] @ np.polynomial.chebyshev.chebder(np.eye(9), 1) / 0.5
        om_, omr = e0 @ VO, e1 @ VO
        mm = np.arange(-M, M + 1); Rr = G.RP
        T[2] = -om_ - T[1] / Rr + mm ** 2 * T[0] / Rr ** 2
        T[3] = -omr - T[2] / Rr + T[1] / Rr ** 2 + mm ** 2 * T[1] / Rr ** 2 - 2 * mm ** 2 * T[0] / Rr ** 3
        A_, B_ = rows_lin(G, k, jnp.stack(T), D)
        gA.append(A_); gB.append(B_)
    return gA, gB
def rows_lin(G, k, T, D):
    """closure rows (A, B) = cl.rows(k, Om, T, D) via dense blocks (affine k=0 source)."""
    A, B = G.cl.dense_blocks(k, G.Om)
    a = sum(A[d] @ T[d] for d in range(4)); b = sum(B[d] @ T[d] for d in range(4))
    if k == 0: a = a - (2 * G.cl.R * G.cl.sin_hat + G.cl.R * G.cl.ssrc * D)
    return a, b
