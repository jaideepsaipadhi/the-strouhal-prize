"""741 HM1: residual measured in vorticity H^-1 (one power of the V' weights). 495: float residual estimator for the orbit (494 corrected to the stream-function pairing).
For v = curl(phi) divergence-free, <R, v> = sum_K int_K r_w (phi - P_h phi) + sum_Gamma int_Gamma nu [d_r w] (phi - P_h phi)
(Galerkin orthogonality), r_w = d_t w + u.grad w - nu Lap w the strong vorticity residual inside elements.
eta_K = (h_K/(pi p))^2 ||r_w||_{L2(K x period)},  eta_G = nu (h/(pi p))^{3/2} ||[d_r w]||_{L2(Gamma x period)}.
env ORB SIZE GAL_WAKELIFT_FINE RMAX NTH NTT NG"""
import os, sys, numpy as np
here = os.path.dirname(os.path.abspath(__file__))
g = {'__file__': os.path.join(here, 'w_s1.py')}
src = open(g['__file__']).read(); exec(src.split('def cheb')[0], g); a = src.index('import sys as _s'); b = src.index('def sample_chunked'); exec(src[a:b], g)
core, Om, K = g['core'], g['Om'], g['K']; nu = 0.04
RMAX = float(os.environ.get('RMAX', 40)); NTH = int(os.environ.get('NTH', 384)); NTT = int(os.environ.get('NTT', 4 * K + 4)); NG = int(os.environ.get('NG', 10))
RMIN = float(os.environ.get('RMIN', 0)); sel = [i for i, e in enumerate(core.basis.elems) if RMIN <= e[0] < RMAX]; els = [core.basis.elems[i] for i in sel]; p = [core.basis.p[i] for i in sel]
th = 2 * np.pi * np.arange(NTH) / NTH; tt = 2 * np.pi / Om * np.arange(NTT) / NTT
xg, wg = np.polynomial.legendre.leggauss(NG)
def fields_at(r):
    """per-k polar fields on the theta grid at radius r: (Om, u_r, u_th, Om_r, Om_th/r, Lap Om) ; Lap via FD in r inside element"""
    rr = np.full(NTH, r); o = g['sample'](rr * np.cos(th), rr * np.sin(th)); e = 1e-4 * max(1, r)
    op = g['sample']((r + e) * np.cos(th), (r + e) * np.sin(th)); om_ = g['sample']((r - e) * np.cos(th), (r - e) * np.sin(th))
    c, s = np.cos(th), np.sin(th); out = {}
    for k in o:
        P, Z, u, v, Zx, Zy = o[k]
        Zr = Zx * c + Zy * s; Zt = -Zx * s + Zy * c
        Zrp = op[k][4] * c + op[k][5] * s; Zrm = om_[k][4] * c + om_[k][5] * s
        Zrr = (Zrp - Zrm) / (2 * e)
        m = np.fft.fftfreq(NTH, 1 / NTH); Zhat = np.fft.fft(Z)
        Ztt = np.fft.ifft(-(m ** 2) * Zhat)
        lap = Zrr + Zr / r + Ztt / r ** 2
        out[k] = (Z, u * c + v * s, -u * s + v * c, Zr, Zt, lap)
    return out
def timeser(F, j):
    return sum((F[k][j][None, :] * np.exp(1j * k * Om * tt)[:, None]) for k in F).real
rows = []; tailK = []; tailM = []; tailT = []
_zone = getattr(core, 'zone', None); Mfull = core.M
def band_M(r): return (_zone.M_in if (_zone is not None and r < _zone.r_d) else Mfull)
kk_ = np.abs(np.fft.fftfreq(NTT, 1 / NTT)); mm_ = np.abs(np.fft.fftfreq(NTH, 1 / NTH))
for (a_, b_) , pK in zip(els, p):
    h = b_ - a_; rs = a_ + (xg + 1) / 2 * h; ws = wg * h / 2; acc = 0.0; parts = np.zeros(3)
    for r, w in zip(rs, ws):
        F = fields_at(r)
        Z = {k: F[k][0] for k in F}
        dZt = sum((1j * k * Om * F[k][0])[None, :] * np.exp(1j * k * Om * tt)[:, None] for k in F).real
        adv = timeser(F, 1) * timeser(F, 3) + timeser(F, 2) * timeser(F, 4)
        vis = nu * timeser(F, 5)
        res = dZt + adv - vis
        if os.environ.get('KMSPEC'):
            Rk = np.fft.fft(np.fft.fft(res, axis=0) / NTT, axis=1) / NTH; kk = np.abs(np.fft.fftfreq(NTT, 1 / NTT)); mm = np.abs(np.fft.fftfreq(NTH, 1 / NTH))
            for klo, khi in ((0, 2), (3, 10)):
                sel = (kk >= klo) & (kk <= khi)
                print('   r=%.2f k%d-%d res: |m|<=48 %.1e  |m|>48 %.1e' % (r, klo, khi, *[np.sqrt((abs(Rk[sel][:, (mm <= 48) if b else (mm > 48)]) ** 2).sum() * 2 * np.pi * r) for b in (True, False)]), flush=True)
        if os.environ.get('KSPEC'):
            Rk = np.fft.fft(res, axis=0) / NTT; Ek = np.sqrt((abs(Rk) ** 2).sum(1) * 2 * np.pi * r / NTH)
            Wk = np.fft.fft(timeser(F, 0), axis=0) / NTT; Ak = np.sqrt((abs(Wk) ** 2).sum(1) * 2 * np.pi * r / NTH)
            print('   r=%.2f  res by |k|: ' % r + ' '.join('%d:%.1e' % (k, Ek[k] * (1 if k == 0 else 2 ** .5)) for k in range(0, 9)) + '  | omega amp by k: ' + ' '.join('%d:%.1e' % (k, Ak[k]) for k in range(0, 9)), flush=True)
        if os.environ.get('MSPEC'):
            Rh = np.fft.fft(res, axis=1) / NTH; mm = np.abs(np.fft.fftfreq(NTH, 1 / NTH)); E = (abs(Rh) ** 2).mean(0)
            print('   r=%.2f  res L2(theta) by |m|: <=16 %.1e  17-48 %.1e  49-128 %.1e  >128 %.1e' % (r, *[np.sqrt(E[(mm >= lo) & (mm <= hi)].sum() * 2 * np.pi * r) for lo, hi in ((0, 16), (17, 48), (49, 128), (129, 999))]), flush=True)
        if os.environ.get('PROF'): R2 = (res ** 2).mean(0); j = R2.argmax(); wake = np.sqrt(R2[(np.abs(np.angle(np.exp(1j*th))) < 0.35)].mean()); off = np.sqrt(R2[(np.abs(np.angle(np.exp(1j*th))) > 1.0)].mean()); print('   r=%.2f  rms res wake-sector(|th|<0.35) %.2e  off-wake(|th|>1) %.2e  peak th=%.2f' % (r, wake, off, th[j]), flush=True)
        Rh = np.fft.fft(np.fft.fft(res, axis=0) / NTT, axis=1) / NTH          # (k, m) coefficients of r_w at this r
        Mb = band_M(r); inb = (kk_[:, None] <= K) & (mm_[None, :] <= Mb)
        P2 = np.abs(Rh) ** 2 * 2 * np.pi * r                               # |.|^2 per mode on the circle
        # in-band: Galerkin orthogonality ((h/pi p)^2); out of band: angular gain (r/m)^2 for |m| > Mb, none for |k| > K
        wq = np.where(mm_[None, :] > Mb, (r / np.maximum(mm_[None, :], 1)) ** 1, 1.0) * np.ones_like(P2)
        tailK.append(w * (P2 * (~inb) * wq ** 2).sum())
        mt = (mm_[None, :] > Mb) & (kk_[:, None] <= K); kt = (kk_[:, None] > K)
        if os.environ.get('PERK'):
            _Rt = np.fft.ifft(Rh * mt, axis=0) * NTT                       # back to time samples, m-tail modes only
            _Dk0 = globals().setdefault('_PT', {}); _Dk0['t'] = _Dk0.get('t', 0.0) + w * (np.abs(_Rt) ** 2 * 2 * np.pi * r * wq ** 2).sum(1)
            _Dk = globals().setdefault('_PK', {}); _Dk['m'] = _Dk.get('m', 0.0) + w * (P2 * mt * wq ** 2).sum(1); _Dk['k'] = _Dk.get('k', 0.0) + w * (P2 * kt * wq ** 2).sum(1)
        tailM.append(w * (P2 * mt * wq ** 2).sum()); tailT.append(w * (P2 * kt * wq ** 2).sum())
        if os.environ.get('KTW'):   # 509: V'-weights for the k-tail: (r/|m|)^2 for |m| >= 3 (rigorous, factor (1-4/m^2)^-1/2), separate bins m<=2
            wk = np.where(mm_[None, :] >= 3, (r / np.maximum(mm_[None, :], 1)) ** 1, 0.0)
            globals().setdefault('_KTW', [0.0, 0.0, 0.0])
            _W = np.where(mm_ == 0, (r - 1) / 2 ** .5, np.where(mm_ == 1, r * np.log(r) / 2, r ** 2 / 6 ** .5))[None, :] * (mm_[None, :] <= 2) * kt
            _L = globals().setdefault('_LOWm', []); _cols = np.where(mm_ <= 2)[0]; _L.append((r, w, mm_[_cols], (Rh * kt)[:, _cols]))
            _D = globals().setdefault('_AKMd', {}); _D['a'] = _D.get('a', 0.0) + w * np.abs(Rh) * 2 * np.pi * r * _W   # 509b pointwise Green bound
            _KTW[0] += w * (P2 * kt * wk ** 2).sum(); _KTW[1] += w * (P2 * kt * (mm_[None, :] <= 2)).sum(); _KTW[2] += w * (P2 * kt * (mm_[None, :] <= 2) * r ** 4).sum()
        if os.environ.get('TAILPROF'): print('   r=%.2f Mb=%d  m-tail %.1e  k-tail %.1e' % (r, Mb, np.sqrt((P2 * mt * wq ** 2).sum()), np.sqrt((P2 * kt * wq ** 2).sum())), flush=True)
        acc += w * (P2 * inb).sum()
        parts += w * r * (2 * np.pi / NTH) * np.array([(dZt ** 2).mean(0).sum(), (adv ** 2).mean(0).sum(), (vis ** 2).mean(0).sum()])
    nK = np.sqrt(acc); eta = (h / (np.pi * pK)) * nK
    if os.environ.get('CIEXACT'):   # 509e: C(p) = sup ||phi - v||/||phi''|| on [-1,1], v = C^2 Hermite(phi,phi',0) + bubbles; weighted by sqrt(b/a)
        _CP = {5: .19573, 6: .07703, 7: .03932, 8: .02306, 9: .01486, 10: .01029, 11: .00757, 12: .00586, 13: .00472, 14: .00393, 15: .00335, 16: .00290}
        eta = (h / (np.pi * pK)) * np.sqrt(b_ / a_) * nK   # H^-1: one power, spectral constant
    rows.append((a_, b_, pK, nK, eta, np.sqrt(parts)))
    print('elem [%6.2f,%6.2f] p=%2d  ||r_w||=%.2e  (|d_t w| %.1e |u.grad w| %.1e |nu Lap w| %.1e)  eta_K=%.2e' % (a_, b_, pK, nK, *np.sqrt(parts), eta), flush=True)
# interface terms
etaG = []
for (a_, b_), pK, (a2, b2), p2 in zip(els[:-1], p, els[1:], p[1:]):
    R = b_; rr = np.full(NTH, R)
    o = [g['sample']((R + e) * np.cos(th), (R + e) * np.sin(th)) for e in (-1e-7, 1e-7)]
    c, s = np.cos(th), np.sin(th)
    J = {k: (o[1][k][4] - o[0][k][4]) * c + (o[1][k][5] - o[0][k][5]) * s for k in o[0]}
    Jt = sum(J[k][None, :] * np.exp(1j * k * Om * tt)[:, None] for k in J).real
    nG = np.sqrt(R * (2 * np.pi / NTH) * (Jt ** 2).mean(0).sum()); hh = min(b_ - a_, b2 - a2)
    eG = nu * (hh / (np.pi * min(pK, p2))) ** 0.5 * nG; etaG.append(eG)
    print('node r=%6.2f  ||[d_r w]||_L2(Gamma)=%.2e  eta_G=%.2e' % (R, nG, eG), flush=True)
Y = np.sqrt(sum(rw[4] ** 2 for rw in rows) + sum(e ** 2 for e in etaG))
if os.environ.get('CIEXACT'): print('509e radial (C(p) exact, jumps vanish: e=e\'=0 at nodes): %.2e ; p used: %s' % (np.sqrt(sum(rw[4] ** 2 for rw in rows)), sorted(set(int(rw[2]) for rw in rows))))
Yt = np.sqrt(sum(tailK))
if os.environ.get('KTW'):   # 509c exact-ish dual: h(r) = int_r^60 G_m(r,s) g(s) s ds solves Delta_m h = g, h(R)=h'(R)=0; ||g||_{V'} <= ||h||
    rs = np.array([t[0] for t in _LOWm]); ws = np.array([t[1] for t in _LOWm]); ms = _LOWm[0][2]; G3 = np.stack([t[3] for t in _LOWm])   # (nr, k, mcol)
    tot = 0.0; perm = {}
    for jc, m in enumerate(ms):
        S, Rr = np.meshgrid(rs, rs)   # Rr[i,j]=r_i, S[i,j]=s_j
        Gm = np.where(S > Rr, (S * np.log(S / Rr)) if m == 0 else (S / (2 * m)) * ((S / Rr) ** m - (Rr / S) ** m), 0.0)
        H = np.einsum('ij,jk->ik', Gm * ws[None, :], G3[:, :, jc])
        if m >= 2:   # optimal homogeneous r^-m term on [1,inf): minimise ||H + c r^-m||, tail beyond 60 adds |c|^2 * 2pi * 60^(2-2m)/(2m-2)
            q = rs ** (-float(m)); Wt = 2 * np.pi * rs * ws; nq = (q * q * Wt).sum() + 2 * np.pi * RMAX ** (2 - 2 * m) / (2 * m - 2)
            c = -(q[:, None] * H * Wt[:, None]).sum(0) / nq; H = H + q[:, None] * c[None, :]
            tot += (np.abs(c) ** 2).sum() * 2 * np.pi * RMAX ** (2 - 2 * m) / (2 * m - 2); perm[int(m)] = perm.get(int(m), 0) + (np.abs(c) ** 2).sum() * 2 * np.pi * RMAX ** (2 - 2 * m) / (2 * m - 2)
        v = (np.abs(H) ** 2 * (2 * np.pi * rs * ws)[:, None]).sum(); tot += v; perm[int(m)] = perm.get(int(m), 0) + v
    # 509d: element-wise Legendre interpolation of g onto a fine grid, separable Green kernel, cumulative trapezoid (no node-kink error)
    from numpy.polynomial import legendre as Lg
    V = Lg.legvander(xg, NG - 1); Vi = np.linalg.inv(V); NF = 200; xf = np.linspace(-1, 1, NF); Vf = Lg.legvander(xf, NG - 1) @ Vi
    nE = len(rs) // NG; rf = []; gf = []
    for e in range(nE):
        a0, b0 = els[e]; rf.append(a0 + (xf + 1) / 2 * (b0 - a0)); gf.append(np.einsum('fn,nkc->fkc', Vf, G3[e * NG:(e + 1) * NG]))
    rf = np.concatenate(rf); gf = np.concatenate(gf); o_ = np.argsort(rf, kind='stable'); rf = rf[o_]; gf = gf[o_]
    def cumR(f):   # int_r^Rmax f ds along rf
        d = np.diff(rf)[:, None, None] * (f[1:] + f[:-1]) / 2; c = np.concatenate([np.zeros((1,) + f.shape[1:]), np.cumsum(d[::-1], 0)])[::-1]; return c
    dr = np.gradient(rf); tot2 = 0.0; per2 = {}
    for jc, m in enumerate(ms):
        g_ = gf[:, :, jc]; R_ = rf[:, None]
        if m == 0: H = cumR((rf[:, None] * np.log(rf)[:, None] * g_)[:, :, None])[:, :, 0] - np.log(R_) * cumR((rf[:, None] * g_)[:, :, None])[:, :, 0]
        else: H = R_ ** (-m) / (2 * m) * cumR((rf[:, None] ** (m + 1) * g_)[:, :, None])[:, :, 0] - R_ ** m / (2 * m) * cumR((rf[:, None] ** (1 - m) * g_)[:, :, None])[:, :, 0]
        Wt = 2 * np.pi * rf * dr; ex = 0.0
        if m >= 2:
            q = rf ** (-float(m)); tl = 2 * np.pi * RMAX ** (2 - 2 * m) / (2 * m - 2); c = -(q[:, None] * H * Wt[:, None]).sum(0) / ((q * q * Wt).sum() + tl); H = H + q[:, None] * c[None, :]; ex = (np.abs(c) ** 2).sum() * tl
        _u = np.r_[True, np.diff(rf) > 1e-12]; _ru = rf[_u]; _Hu = H[_u]; _Wu = 2 * np.pi * _ru * np.gradient(_ru); Hr = np.gradient(_Hu, _ru, axis=0); v = ((np.abs(Hr) ** 2 + (m / _ru[:, None]) ** 2 * np.abs(_Hu) ** 2) * _Wu[:, None]).sum(); tot2 += v; per2[int(m)] = per2.get(int(m), 0) + v
    print('509d low-m k-tail Green dual (element-interp): %.2e  by |m|: %s' % (np.sqrt(tot2), ' '.join('%d:%.1e' % (k, np.sqrt(v)) for k, v in sorted(per2.items()))))
    print('509c low-m k-tail Green dual bound: %.2e  by |m|: %s' % (np.sqrt(tot), ' '.join('%d:%.1e' % (k, np.sqrt(v)) for k, v in sorted(perm.items()))))
if os.environ.get('KTW'): print('509b low-m k-tail pointwise-Green bound: %.2e' % np.sqrt((_AKMd['a'] ** 2).sum() / (2 * np.pi)))
if os.environ.get('PERK'):
    pm = _PK['m']; kab = np.abs(kk_) if np.ndim(kk_) else kk_
    print('510 m-tail sup_t %.2e  mean_t(rms) %.2e' % (np.sqrt(_PT['t'].max()), np.sqrt(_PT['t'].mean())))
    print('510 m-tail per k-index:', ' '.join('%.1e' % np.sqrt(v) for v in pm), ' | l1_k(m-tail) %.2e  l2 %.2e' % (np.sqrt(pm).sum(), np.sqrt(pm.sum())))
if os.environ.get('KTW'): print('509 k-tail V-prime: |m|>=3 weighted %.2e ; |m|<=2 unweighted %.2e, r^2-weighted %.2e' % tuple(np.sqrt(v) for v in _KTW))
print('tail (|k|>K, |m|>M_e) part: %.2e [m-tail %.2e, k-tail %.2e] ; Y total ~ %.2e' % (Yt, np.sqrt(sum(tailM)), np.sqrt(sum(tailT)), Y + Yt))
print('Y estimate (r < %g, radial part only): %.2e' % (RMAX, Y))
