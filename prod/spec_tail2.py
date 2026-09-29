"""spec_tail2.py -- Group C round 2, item (A): sharper angular tail (Lemma Phi'), see C_ROUND2.md sec A.

Lemma W (weighted high-pass Poincare, PROVED in C_ROUND2.md):  psi in H^1(T), psi_hat_m = 0 for |m| <= M;
  a >= 0, c > 0 in C^1(T); e_J = sum_{|j|>J} |c_hat_j|; s = sup|c'/c|; h = sup a/c.  For every 0 <= J <= M with
  D_J := (M-J+1) sqrt(1 - (e_J/c_min)^2) - s > 0:      ||a psi|| <= (h/D_J) ||c psi'||.
Lemma Phi' (angular tail, phi-dependent strain majorant):  p = w qhat(xi,phi) with qhat >= r^2 |S| (all t), w = e^{-2xi}.
  K1(xi) = sup_phi(qhat^1/2 Th)/D_J(c),  K2(xi) = sup_phi sqrt(Th^2 (l_xi + c_map l_phi - 2)^2 + l_phi^2)/D_J(c),
  c = (qhat/Th)^1/2, l = ln qhat;   Re<Lv,v> >= nu (1 - theta) ||om||^2 (+B_R),  theta = sup K1^2/(nu (1 - sup K2)^2).
  C1c's Lemma Phi is the special case qhat = qhat(xi) and J = 0 (then sup(qhat^1/2 Th) = qhat^1/2 Th_max: the
  Th_max^2 ~ 4 loss that makes M* = 234).
Majorant construction (INDICATIVE between FD nodes, like C1c): l_n = ln(1.1 q_n) at FD nodes (xi_i, theta_j) mapped to
  spectral phi_n = phi*(xi_i, theta_j); cone envelope l = max_n [l_n - lx|xi-xi_n| - lp dist(phi, phi_n)] (Lipschitz
  lx, lp exactly), then Gaussian smoothing (sx, sp) + shift (lx sx + lp sp) sqrt(2/pi) (stays >= the cone and
  keeps |l_xi| <= lx, |l_phi| <= lp); smoothing makes c analytic in phi so e_J decays fast.
Usage: python3 spec_tail2.py        (~30-50 s CPU)
"""
import numpy as np
from numpy.polynomial import chebyshev as Ch
import spec_core
from spec_tail import strain_envelope, Mstar as Mstar_c1c, NU, R, L

DC = spec_core.DCHEB


def geo(xi, ph):
    d = Ch.chebval(2*xi/L - 1, DC); a = 1 - d
    a1 = -Ch.chebval(2*xi/L - 1, Ch.chebder(DC))*2/L
    Th = 1 - a[:, None]*np.cos(ph)[None]
    cm = a1[:, None]*np.sin(ph)[None]/Th
    return a, Th, cm


def fd_nodes(fn='orbit_Re50_64x32_R100_K3.npy', Nr=64, Nt=32, K=3, amap=0.75, nt=64):
    """per-node q = sup_t r^2|S| on the FD grid (same formulas as spec_tail.strain_envelope, not maxed over theta)."""
    X = np.load(fn); n = Nr*Nt
    xi = np.linspace(0, L, Nr); r = np.exp(xi); ph = 2*np.pi*np.arange(Nt)/Nt
    gp = 1 - amap*np.cos(ph); h = xi[1]-xi[0]; dp = ph[1]-ph[0]
    ps = [X[2*n*k:2*n*k+n].reshape(Nr, Nt) for k in range(K+1)]
    om = [X[2*n*k+n:2*n*(k+1)].reshape(Nr, Nt) for k in range(K+1)]
    dxi = lambda f: np.gradient(f, h, axis=0, edge_order=2)
    dth = lambda f: (np.roll(f, -1, 1)-np.roll(f, 1, 1))/(2*dp)/gp[None, :]
    Rr = r[:, None]; q = np.zeros((Nr, Nt)); wall = np.zeros(Nt)
    for t in np.linspace(0, 2*np.pi, nt, endpoint=False):
        Pf = ps[0].real + sum(2*(ps[k]*np.exp(1j*k*t)).real for k in range(1, K+1))
        W = om[0].real + sum(2*(om[k]*np.exp(1j*k*t)).real for k in range(1, K+1))
        ur = dth(Pf)/Rr; ut = -dxi(Pf)/Rr
        urr = dxi(ur)/Rr; urt = dth(ur)/Rr-ut/Rr; utr = dxi(ut)/Rr; utt = dth(ut)/Rr+ur/Rr
        S = np.sqrt(0.25*(urr-utt)**2 + (0.5*(urt+utr))**2)
        q = np.maximum(q, Rr**2*S); wall = np.maximum(wall, abs(W[0]))
    q[0] = np.maximum(q[0], 0.5*wall)
    th = ph - amap*np.sin(ph)
    return xi, th, q


def phistar(theta, a, it=60):
    p = np.array(theta, float)
    for _ in range(it): p = p - (p - a*np.sin(p) - theta)/(1 - a*np.cos(p))
    return p


def envelope(xin, thn, q, lx, lp, sx, sp, nx=160, nph=512, safety=1.1):
    """smooth log-majorant l(xi,phi) on a fine grid (xi in [0,L], phi uniform)."""
    a_n = 1 - Ch.chebval(2*xin/L - 1, DC)
    phn = np.array([phistar(thn, ai) for ai in a_n])                        # (Nr, Nt) spectral phi of each node
    ln = np.log(safety*np.maximum(q, 1e-12))
    ext = 4*sx
    xf = np.linspace(-ext, L+ext, nx + int(2*ext/(L/nx)))
    ph = 2*np.pi*np.arange(nph)/nph
    X, Pn, Ln = xin.repeat(q.shape[1]), phn.ravel(), ln.ravel()
    env = np.full((len(xf), nph), -np.inf)
    for i0 in range(0, len(Ln), 256):
        sl = slice(i0, i0+256)
        dph = np.abs(ph[None, :] - Pn[sl, None]); dph = np.minimum(dph, 2*np.pi - dph)     # (n, nph)
        for ix, x in enumerate(xf):
            v = (Ln[sl] - lx*np.abs(x - X[sl]))[:, None] - lp*dph
            env[ix] = np.maximum(env[ix], v.max(0))
    # Gaussian smoothing: phi periodic (FFT), xi (direct, zero-flux beyond the extended range)
    kp = np.fft.fftfreq(nph, 1.0/nph)
    env = np.real(np.fft.ifft(np.fft.fft(env, axis=1)*np.exp(-0.5*(sp*kp)**2)[None], axis=1))
    dx = xf[1]-xf[0]; kx = np.arange(-int(4*sx/dx)-1, int(4*sx/dx)+2)*dx; g = np.exp(-0.5*(kx/sx)**2); g /= g.sum()
    envp = np.pad(env, ((len(kx)//2, len(kx)//2), (0, 0)), mode='edge')
    env = np.stack([np.convolve(envp[:, j], g, mode='valid') for j in range(nph)], 1)
    env += (lx*sx + lp*sp)*np.sqrt(2/np.pi)
    keep = (xf >= 0) & (xf <= L)
    return xf[keep], ph, env[keep]


def lemmaW_D(c, M, Jmax=None):
    """best D_J over J for weight c (1-D array on uniform phi grid)."""
    n = len(c); ch = np.fft.fft(c)/n; ab = np.abs(ch); j = np.abs(np.fft.fftfreq(n, 1.0/n))
    cmin = c.min()
    cp = np.real(np.fft.ifft(1j*np.fft.fftfreq(n, 1.0/n)*np.fft.fft(c)))
    s = np.abs(cp/c).max()
    best = -np.inf
    for J in range(0, min(M, Jmax or M)+1):
        eJ = ab[j > J].sum()
        if eJ >= cmin: continue
        best = max(best, (M - J + 1)*np.sqrt(1 - (eJ/cmin)**2) - s)
    return best


def theta_phi(M, xf, ph, lg, nu=NU):
    a, Th, cm = geo(xf, ph)
    lph = np.gradient(lg, ph[1]-ph[0], axis=1); lxi = np.gradient(lg, xf[1]-xf[0], axis=0)
    K1 = np.zeros(len(xf)); K2 = np.zeros(len(xf))
    for i in range(len(xf)):
        qh = np.exp(lg[i]); c = np.sqrt(qh/Th[i])
        D = lemmaW_D(c, M, Jmax=80)
        if D <= 0: return np.inf, None
        K1[i] = (np.sqrt(qh)*Th[i]).max()/D
        K2[i] = np.sqrt(Th[i]**2*(lxi[i] + cm[i]*lph[i] - 2)**2 + lph[i]**2).max()/D
    if K2.max() >= 1: return np.inf, (K1, K2)
    return (K1**2).max()/(nu*(1 - K2.max())**2), (K1, K2)


def Mstar_new(xf, ph, lg, theta_max=0.5, Ms=range(8, 400)):
    lo, hi = 8, 400
    if theta_phi(hi, xf, ph, lg)[0] > theta_max: return None
    while hi - lo > 1:
        mid = (lo+hi)//2
        if theta_phi(mid, xf, ph, lg)[0] <= theta_max: hi = mid
        else: lo = mid
    return hi


if __name__ == '__main__':
    import time
    t0 = time.process_time()
    xin, thn, q = fd_nodes()
    xi1, q1, _ = strain_envelope()
    print('delta: spec_core.DCHEB (deg-4 fit of 0.25 e^{-0.3 xi}); FD strain data INDICATIVE (64x32 FD orbit)')
    M0, g0, th0 = Mstar_c1c(xi1, q1)
    print('C1c Lemma Phi (xi-only envelope, J=0) with this delta: M* = %d (gamma %.2f)' % (M0, g0))
    r = np.exp(xin)
    for rr in (1, 3, 10, 30, 100):
        i = abs(r-rr).argmin(); j = q[i].argmax()
        print('  r=%6.1f  max_theta q=%.3g at theta=%+.2f ; q at theta=pi: %.3g' % (r[i], q[i].max(), thn[j], q[i, np.argmin(abs(thn-np.pi))]))
    best = None
    for lx in (2.0,):
        for lp in (3.0, 5.0, 8.0):
            for sp in (0.1,):
                xf, ph, lg = envelope(xin, thn, q, lx, lp, sx=0.08, sp=sp)
                Ms = Mstar_new(xf, ph, lg)
                th, KK = theta_phi(Ms, xf, ph, lg) if Ms else (np.inf, None)
                print('  envelope lx=%.1f lp=%.1f sp=%.2f : M* = %s  (theta=%.3f, sup K2=%.3f)' %
                      (lx, lp, sp, Ms, th, KK[1].max() if KK else np.nan), flush=True)
                if Ms and (best is None or Ms < best[0]): best = (Ms, lx, lp, sp, xf, ph, lg)
    Ms, lx, lp, sp, xf, ph, lg = best
    th, (K1, K2) = theta_phi(Ms, xf, ph, lg)
    print('  (FD data: binding point r~100 OFF the wake, theta~1-2; FD q there is grid noise, see C_ROUND2.md A.2)')
    # ---------- MODEL majorant (INDICATIVE): FD data near body (r<=5) and inside the wake cone; q_off elsewhere
    q_off = 2.0; rr = np.exp(xin)[:, None]; tw = np.minimum(np.pi, (2 + 3*np.sqrt(2*NU*rr))/rr)
    dth = np.minimum(thn, 2*np.pi - thn)[None, :]
    qm = np.where((rr <= 5) | (dth <= tw), q, q_off)
    print('MODEL majorant: q = FD for r<=5 or |theta| <= (2+3 sqrt(2 nu r))/r (wake cone), q = %.1f elsewhere' % q_off)
    bestm = None
    for lpm_ in (3.0, 5.0, 8.0, 12.0):
        xf_, ph_, lg_ = envelope(xin, thn, qm, 2.0, lpm_, sx=0.08, sp=0.1)
        Mm = Mstar_new(xf_, ph_, lg_)
        thm, KKm = theta_phi(Mm, xf_, ph_, lg_) if Mm else (np.inf, None)
        print('  model lp=%.1f : M* = %s (theta %.3f, sup K2 %.3f)' % (lpm_, Mm, thm, KKm[1].max() if KKm else np.nan), flush=True)
        if Mm and (bestm is None or Mm < bestm[0]): bestm = (Mm, lpm_, xf_, ph_, lg_)
    Mm, lpm, xf_, ph_, lg_ = bestm
    thm, (K1m, K2m) = theta_phi(Mm, xf_, ph_, lg_); im = K1m.argmax()
    print('MODEL BEST M* = %d (lp %.1f), binding r = %.1f; C1c-type (xi-only, J=0) on the same model: M* = %d'
          % (Mm, lpm, np.exp(xf_[im]), Mstar_c1c(xin, qm.max(1))[0]))
    qxm = np.exp(lg_).max(1)
    print('MODEL Q_xi leading order: N >= (L/2) sqrt(2 sup qhat/nu) = %.0f ; with a sqrt(r) radial variable: N ~ %.0f'
          % (L/2*np.sqrt(2*qxm.max()/NU), 0.5*np.trapezoid(np.sqrt(2*qxm/NU), xf_)))
    i1 = K1.argmax()
    print('BEST M* = %d (lx %.1f lp %.1f sp %.2f): theta_phi = %.3f, binding xi = %.2f (r = %.1f), sup K2 = %.3f'
          % (Ms, lx, lp, sp, th, xf[i1], np.exp(xf[i1]), K2.max()))
    for M in (24, 32, 48, 64, 96):
        print('   M=%3d theta_phi=%.3f' % (M, theta_phi(M, xf, ph, lg)[0]))
    # coupling buffer with this delta
    d = Ch.chebval(2*np.linspace(0, L, 2001)/L - 1, DC); a = 1 - d
    rho = ((1 - np.sqrt(1 - a**2))/a).max()
    b3 = int(np.ceil(np.log(1e-3*(1 - rho)/2)/np.log(rho))) - 1
    print('coupling: rho_max = %.4f (delta_min %.4f), buffer b for s(b) <= 1e-3: %d ; M_fin = max(64, M*+b) = %d'
          % (rho, d.min(), b3, max(64, Ms + b3)))
    # Q_xi leading order (same Lemma W in xi with Legendre; C_ROUND2.md sec A.4)
    qx = np.exp(lg).max(1); lam_need = np.sqrt(2*qx.max()/NU)
    print('FD-data Q_xi (leading order, Lemma W-xi): need lambda_xi >= sqrt(2 sup qhat/nu) = %.0f -> N >= lambda L/2 = %.0f'
          % (lam_need, lam_need*L/2))
    print('cpu %.1fs' % (time.process_time() - t0))
