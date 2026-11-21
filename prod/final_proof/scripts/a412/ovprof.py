import os, sys, numpy as np
orb, size, wf = sys.argv[1], sys.argv[2], sys.argv[3]
os.environ.update(GAL_R='100', ORB=orb, SIZE=size)
g = {'__file__': os.path.abspath('w_s1.py')}; exec(open('w_s1.py').read().split('F = sample_chunked')[0], g)
src = open('couple.py').read(); a = src.index('def w_psi('); b = src.index('cl = gb.closure_for')
X0W = 60.; nu = 0.04; Wd2 = np.load(wf); exec(src[a:b], globals())
if os.environ.get('BARYPHI'):
    _wp = w_psi
    def w_psi(k, x, y, which='psi'):
        if k == 0: return _wp(k, x, y, which)
        Phs = Wd2['Phi1']; s1, first, last, XE = Wd2['s1'], Wd2['first'], Wd2['last'], Wd2['XE']; ne = int(Wd2['NE']) + 1
        amp = _wp(k, x, y, which) / np.exp(1j * k * np.array([np.interp(xx, Wd2['xf'][np.isfinite(Wd2['xf'])][::ne], Phs[np.isfinite(Wd2['xf'])][::ne]) for xx in x]))
        ph = []
        for xx in x:
            st = np.log(xx / X0W); d = min(max(np.searchsorted(XE, xx) - 1, 0), len(XE) - 1); idx = np.arange(first[d], last[d] + 1); sd = s1[idx]; Nn = len(idx) - 1
            tt = 2 * (st - sd[0]) / (sd[-1] - sd[0]) - 1; tn = -np.cos(np.pi * np.arange(Nn + 1) / Nn); w = np.r_[0.5, np.ones(Nn - 1), 0.5] * (-1) ** np.arange(Nn + 1); dd = tt - tn; dd[abs(dd) < 1e-13] = 1e-13
            ph.append((w / dd) @ Phs.reshape(-1, ne)[idx, 0] / np.sum(w / dd))
        return amp * np.exp(1j * k * np.array(ph))
x = float(os.environ.get('XX', 85)); eta = np.linspace(-7.8, 7.8, 313); y = eta * np.sqrt(nu * x); xs = np.full_like(y, x)
o = g['sample'](xs, y); LF = g['_LIFTF']; g['_LIFTF'] = None; o2 = g['sample'](xs, y); g['_LIFTF'] = LF
for k in (0, 1):
    d = o[k][1] - w_psi(k, xs, y, 'om'); lift = o[k][1] - o2[k][1]
    # angular wavenumber content of the difference along the line (r ~ x): FFT in y with spacing
    dy = y[1] - y[0]; F = np.abs(np.fft.fft(d)); kk = np.abs(np.fft.fftfreq(len(y), dy)) * 2 * np.pi; mm = kk * x
    ww_ = w_psi(k, xs, y, 'om'); print('k=%d outer: |gal tot| %s | W %s | gal-only %s' % (k, ' '.join('%.1e' % abs(o[k][1][np.argmin(abs(eta - e))]) for e in (5, 6, 7)), ' '.join('%.1e' % abs(ww_[np.argmin(abs(eta - e))]) for e in (5, 6, 7)), ' '.join('%.1e' % abs(o2[k][1][np.argmin(abs(eta - e))]) for e in (5, 6, 7))))
    print('k=%d: |d| profile (eta=-7..7 step 1):' % k, ' '.join('%.1e' % abs(d[np.argmin(abs(eta - e))]) for e in range(-7, 8)))
    print('     |lift| max %.2e, |gal part| max %.2e ; d-spectrum peak at equiv. m = %.0f; frac of |d|^2 above m=128: %.2f' % (abs(lift).max(), abs(o2[k][1]).max(), mm[F.argmax()], (F[mm > 128]**2).sum() / (F**2).sum()))
