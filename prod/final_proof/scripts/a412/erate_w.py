"""242 Lemma E rates with the W mean (deficit, V, grad Omega-bar) instead of the Oseenlet; plus A_1(x) from the W street (beta = 1/8)."""
import os, sys, numpy as np
here = os.path.dirname(os.path.abspath(__file__))
g = {'__file__': os.path.join(here, 'w_s2m.py')}
exec(open(os.path.join(here, 'w_s2m.py')).read().split('# probes: interpolate')[0], g)
B, Dx, Dy, eps_, ix, phi, Wv, nu, Om = [g[k] for k in ('B', 'Dx', 'Dy', 'eps', 'ix', 'phi', 'Wv', 'nu', 'Om')]
xf, ef, ns, ne, a = g['xf'], g['ef'], g['ns'], g['ne'], g['a']
u0 = 1 + eps_ * (B @ phi); v0 = -(Dx @ phi); om0 = ix * Wv; w0x, w0y = Dx @ om0, Dy @ om0
X = xf.reshape(ns, ne)[:, 0]; etaW = ef.reshape(ns, ne)[0]; o = np.argsort(etaW)
sys.argv = ['erate', str(Om), '1.446', '401']; os.environ['NU'] = str(nu); os.environ['BETA'] = '0.125'
e = {'__name__': 'erate_mod'}; exec(open(os.path.join(here, '..', 'a242', 'erate_env.py')).read(), e)
eta, n, h, D1, D2, I, mu = e['eta'], e['n'], e['h'], e['D1'], e['D2'], e['I'], e['mu']
def col(fld, i): return np.interp(eta, etaW[o], fld.reshape(ns, ne)[i][o], left=0.0, right=0.0)
for xt in (100, 130, 150, 170, 200, 250, 300):
    i = np.argmin(abs(np.where(np.isfinite(X), X, 1e30) - xt)); x = X[i]
    dfc = col(1 - u0, i); V = col(v0, i); dyO = col(w0y, i); dxO = col(w0x, i)
    k = 1; lam = (1 - np.sqrt(1 + 4j * nu * k * Om)) / (2 * nu); al = abs(lam.imag); w = np.sqrt(nu * x)
    c = 1 - dfc - 2 * nu * lam
    A = np.diag(lam * dfc / c) + (1 / x) * (np.diag(1 / c) @ D2 + np.diag(eta / 2) @ D1 + I) - np.diag(V / (c * w)) @ D1
    Dd = np.abs(eta[:, None] - eta[None, :]) * w; sg = np.sign(eta[:, None] - eta[None, :]); E = np.exp(-al * Dd)
    Kv = -0.5j * E * w * h / (x * np.sqrt(nu)); Ku = -0.5 * sg * E * w * h / (x * np.sqrt(nu))
    M = x * np.sqrt(nu) * (dyO[:, None] * Kv + dxO[:, None] * Ku)
    A = A - np.diag(1 / c) @ M
    m1 = mu(A, 0); kap = -lam.real
    # A_1 from W (beta = 1/8, eta-quadrature on the W column)
    om1 = (a[1] * np.exp(1j * g['Phi'][1])).reshape(ns, ne)[i]
    A1 = x * np.sqrt(nu) * np.sqrt(np.trapezoid(abs(om1[o]) ** 2 * np.exp(etaW[o] ** 2 / 8), etaW[o]))
    print('x=%6.1f  deficit(0)=%.3f  mu1=%.3e  gamma1=%.3e  A1(W)=%.3f' % (x, dfc[n // 2], m1, kap - m1, A1))
