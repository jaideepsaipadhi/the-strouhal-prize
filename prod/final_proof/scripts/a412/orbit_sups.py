"""465: rigorous (up to float rounding) upper envelope of the time-sup strain s = |lambda_1 - lambda_2|/2 of Hess(psi)
for the computed orbit (base + gal + wake lift) on 1 <= r <= RB.
  Q := 4 r^6 s^2 = A^2 + 4 B^2,  A = r^3 psi_rr - r^2 psi_r - r psi_thth,  B = r^2 psi_rth - r psi_th.
On each radial cell (gal element boundaries U lift-table nodes) A, B are polynomials in r of degree <= p+1 (base, lift lower),
so Q has degree dQ = 2(p+1).  Nested sup:
  r:      Ehlich-Zeller, N+1 Chebyshev-Lobatto nodes:  sup_cell <= max_nodes / cos(dQ pi / (2N))
  th, t:  at each node, Q is a trig polynomial; sup <= max_grid + (h_th/2) sup|Q_th| + (h_t/2) sup|Q_t|,
          sup|Q_th| <= 2 SA SA_th + 8 SB SB_th  (absolute coefficient sums), same for t.
Writes envelope s_env[cell, th_bin] and radial sbar[cell] to $CACHEDIR/sups_<RB>.npz.  usage: orbit_sups.py RB [NTH NT NBIN]"""
import os, sys, numpy as np
RB = float(sys.argv[1]); NTH = int(sys.argv[2]) if len(sys.argv) > 2 else 4096; NT = int(sys.argv[3]) if len(sys.argv) > 3 else 256
NBIN = int(sys.argv[4]) if len(sys.argv) > 4 else 128
os.environ.setdefault('ORB', '/tmp/Lg6/orbit.npz'); os.environ.setdefault('SIZE', '6,10,128,10,G12:7,Z~40:48')
os.environ.setdefault('GAL_WAKELIFT_FINE', '/tmp/lift12p_fine.npz'); os.environ['GAL_R'] = '100'
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'gal')); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gal_core as gc, liftlib as ll
gc.set_re(50.0); size = os.environ['SIZE']; d = np.load(os.environ['ORB'], allow_pickle=True); c, Om = gc.unpack_x(d['x'], size)
core = gc._core_for(size); K, M = core.K, core.M; p = max(core.basis.p); LF = ll.Lift(os.environ['GAL_WAKELIFT_FINE'])
ML, KW = LF.ML, LF.KW; MT = max(M, ML); dQ = 2 * (p + 2) if os.environ.get('QTY', 'strain') in ('W', 'DTU') else 2 * (p + 1); NR = int(os.environ.get('NRF', 6)) * dQ; cr = 1 / np.cos(dQ * np.pi / (2 * NR))
br = sorted(set([e[0] for e in core.basis.elems] + [e[1] for e in core.basis.elems] + list(LF.rf)))
br = np.array([x for x in br if 1 <= x <= RB] + ([RB] if RB not in br else [])); br = np.unique(np.round(br, 12))
HMAX = float(os.environ.get('HMAX', 0.1))
def _sub(a, b):                                       # graded: width <= min(HMAX, 0.004 + 0.1 (r - 1)) (wall layer)
    xs = [a]
    while xs[-1] < b - 1e-12: xs.append(min(b, xs[-1] + min(HMAX, 0.004 + 0.1 * (xs[-1] - 1))))
    return np.array(xs)
br = np.unique(np.concatenate([_sub(br[i], br[i + 1]) for i in range(len(br) - 1)]))
mT = np.arange(-MT, MT + 1); kT = np.arange(-K, K + 1); hth, ht = 2 * np.pi / NTH, 2 * np.pi / NT
def coeffs(rr):
    P = [np.tensordot(c, core.basis.eval(rr, dd), axes=([2], [1])) for dd in range(3)]     # (2K+1, 2M+1, nr)
    Pt = [np.zeros((2 * K + 1, 2 * MT + 1, len(rr)), complex) for _ in range(3)]
    for dd in range(3): Pt[dd][:, MT - M:MT + M + 1] += P[dd]
    for mm, g in gc.base_modes(rr).items():
        for dd in range(3): Pt[dd][K, MT + mm] += g[dd]
    pl = LF.fields(rr)
    for dd in range(3): Pt[dd][K - KW:K + KW + 1, MT - ML:MT + ML + 1] += pl[dd]
    m = mT[None, :, None].astype(float)
    QTY = os.environ.get('QTY', 'strain'); kk = kT[:, None, None].astype(float)
    if QTY == 'strain':                                   # 4 r^6 s^2 = A^2 + 4 B^2
        return [rr**3 * Pt[2] - rr**2 * Pt[1] + m**2 * rr * Pt[0], 1j * m * (rr**2 * Pt[1] - rr * Pt[0])], [1., 4.]
    if QTY == 'W':                                        # r^6 |U - U_inf|^2 : phi = psi - y,  (r phi_r)^2 + phi_th^2, times r^4
        for dd, f in ((0, rr / 2j), (1, 1 / 2j + 0 * rr)):
            Pt[dd][K, MT + 1] -= f; Pt[dd][K, MT - 1] += f
        return [rr**3 * Pt[1], 1j * m * rr**2 * Pt[0]], [1., 1.]
    D = 1j * kk * Om                                      # time derivative of harmonic k
    if QTY == 'DTU':                                      # r^6 |d_t U|^2
        return [rr**3 * D * Pt[1], 1j * m * rr**2 * D * Pt[0]], [1., 1.]
    if QTY == 'DTGU':                                     # r^6 |grad d_t U|^2 (Hessian of d_t psi, Frobenius)
        return [rr**3 * D * Pt[2], 1j * m * (rr**2 * Pt[1] - rr * Pt[0]) * D, (rr**2 * Pt[1] - m**2 * rr * Pt[0]) * D], [1., 2., 1.]
def grid(Cf):                                          # (2K+1, 2MT+1) -> (NT, NTH) real field
    G = np.zeros((NT, NTH), complex); G[np.ix_(kT % NT, mT % NTH)] = Cf; return np.fft.ifft2(G).real * NT * NTH
ncell = len(br) - 1; senv = np.zeros((ncell, NBIN)); sbar = np.zeros(ncell); worst_corr = 0.
nodes = 0.5 * (1 - np.cos(np.pi * np.arange(NR + 1) / NR))
for ic in range(ncell):
    a, b = br[ic], br[ic + 1]; rr = a + (b - a) * nodes; rr[0], rr[-1] = a + 1e-13 * (b - a), b - 1e-13 * (b - a)   # stay in the cell's piece
    Cs, ws = coeffs(rr); binmax = np.zeros(NBIN); gmax = 0.
    for i in range(len(rr)):
        Ci = [C[:, :, i] for C in Cs]; mI, kI = 1j * mT[None, :], 1j * kT[:, None]
        gs = [grid(C) for C in Ci]; Q = sum(w * g**2 for w, g in zip(ws, gs))
        Qth_loc = np.abs(sum(2 * w * g * grid(mI * C) for w, g, C in zip(ws, gs, Ci))); Qt_loc = np.abs(sum(2 * w * g * grid(kI * C) for w, g, C in zip(ws, gs, Ci)))
        am = np.abs(mT)[None, :].astype(float); ak = np.abs(kT)[:, None].astype(float); S0 = lambda X: X.sum()
        Qthth = Qtt = Qtht = 0.
        for w, C in zip(ws, Ci):
            ab_ = np.abs(C); SA, mA, kA = S0(ab_), S0(am * ab_), S0(ak * ab_)
            Qthth += 2 * w * (mA**2 + SA * S0(am**2 * ab_)); Qtt += 2 * w * (kA**2 + SA * S0(ak**2 * ab_)); Qtht += 2 * w * (mA * kA + SA * S0(am * ak * ab_))
        dth, dt = hth / 2, ht / 2
        quad = 0.5 * (dth**2 * Qthth + 2 * dth * dt * Qtht + dt**2 * Qtt); corr_glob = quad
        Lq = (Q + dth * Qth_loc + dt * Qt_loc).max(0) + quad
        qr = Lq.reshape(NBIN, -1); qb = np.maximum(qr.max(1), np.roll(qr[:, 0], -1))
        binmax = np.maximum(binmax, np.minimum(qb, Q.max() + corr_glob) / rr[i]**6); gmax = max(gmax, (Q.max() + corr_glob) / rr[i]**6)
        worst_corr = max(worst_corr, corr_glob / max(Q.max(), 1e-300))
    kap = (b / a)**6 * (1 / np.cos(dQ * np.pi / (2 * NR)) - 1) / 2
    DIV = 4. if os.environ.get('QTY', 'strain') == 'strain' else 1.
    senv[ic] = np.sqrt((1 + kap) * binmax / DIV); sbar[ic] = np.sqrt((1 + kap) * gmax / DIV)
    if ic % 20 == 0: print('cell %d/%d [%.3f,%.3f] sbar %.4f  (rel corr so far %.3g)' % (ic, ncell, a, b, sbar[ic], worst_corr), flush=True)
np.savez(os.environ.get('CACHEDIR', '/tmp/certrun') + '/sups_%s_%g.npz' % (os.environ.get('QTY', 'strain'), RB), br=br, senv=senv, sbar=sbar, cr=cr, NBIN=NBIN)
print('RB=%g: rigorous s_max = %.4f at r in [%.3f,%.3f];  c_r=%.4f, worst relative (th,t) correction %.3g' % (RB, sbar.max(), br[sbar.argmax()], br[sbar.argmax()+1], cr, worst_corr))
