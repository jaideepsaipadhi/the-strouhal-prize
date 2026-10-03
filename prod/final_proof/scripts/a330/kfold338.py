"""338: absorb the kappa-fold term of route B (336) as an exact pairing with the explicit base profile (FLOAT Galerkin, planning; NOT certified).
kappa-fold: m w with m = e c/(1 - e c), w = Lk (rows314 NK).  Route-B form: K(s) := sup_k |<L(m w), w>_w^sym| / Q(w), at e = e0 e^{-s/2}
(full value, not per unit e: m is nonlinear in e).  c(s) = 336 profile (A_eff(h_{1+xi}-G) + measured Oseen modes, x_v 29.9).
Same basis/weight/grid as routeb336 (exec of its setup).  usage: python3 kfold338.py [NH] [NB]  -> kfold338_NH_NB.json
"""
import os, sys, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, 'routeb336.py')).read().split('res = dict(')[0]
g = {'__name__': 'rb', '__file__': os.path.join(HERE, 'routeb336.py')}; exec(compile(src, 'routeb336.py', 'exec'), g)
K, W, T, ip, Lop, coeffs, e0, eta, Xm = (g[k] for k in ('K', 'W', 'T', 'ip', 'Lop', 'coeffs', 'e0', 'eta', 'Xm'))
LW = Lop(W)
def kf(s):
    c, _, _ = coeffs(s); e = e0*math.exp(-s/2); q = 1 - e*c
    assert q.min() > 0
    mm = e*c/q
    Bm = ip(Lop(mm[None]*W), W); S = T.T@((Bm + Bm.T)/2)@T; ev = np.linalg.eigvalsh(S)
    return float(np.abs(ev).max()), float(ev.min()), float(ev.max()), float(np.abs(mm).max()), float(e*np.abs(c).max())
res = dict(NH=g['NH'], NB=g['NB'], h=g['hh'], emax=g['EM'], grid={})
print('338 kappa-fold FLOAT Galerkin | NH %d NB %d | g_num %.5f' % (g['NH'], g['NB'], g['g_num']))
for s in [0.0, 0.05, 0.0953, 0.15, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0]:
    a, lo, hi, msup, ec = kf(s); res['grid'][repr(s)] = dict(K=a, eig_lo=lo, eig_hi=hi, msup=msup, ecsup=ec)
    print('  s %.4f: K = sup|<L(mw),w>|/Q = %.6f (eig %.6f .. %.6f) | sup|m| %.5f, e sup|c| %.5f' % (s, a, lo, hi, msup, ec))
json.dump(res, open(os.path.join(HERE, 'kfold338_%d_%d.json' % (g['NH'], g['NB'])), 'w'), indent=1)
# adversarial off-basis check at s = 0
c, _, _ = coeffs(0.0); mm = e0*c/(1 - e0*c); ae = np.abs(eta); ff = None
G1 = g['Gn'](1, eta); ffn = lambda f: f - np.sum(eta*f)/np.sum(eta*G1)*G1; hh = g['hh']; wt = g['wt']
worst = (0, ''); rng = np.random.default_rng(338)
def ratio(k):
    w = Lop(k); Q = -float(np.sum(Lop(w)*w*wt)*hh); return abs(float(np.sum(Lop(mm*w)*w*wt)*hh))/Q
for c0 in np.arange(0.5, 14, 0.75):
    for l in (0.4, 1.0, 2.5):
        if l >= c0: continue   # sign(eta)*bump straddling 0 is discontinuous (not in D(L)): FD artefact, excluded
        t = (ae - c0)/l; worst = max(worst, (ratio(ffn(np.where(np.abs(t) < 1, (1 - t*t)**4, 0.0)*np.sign(eta))), 'bump %.2f/%.1f' % (c0, l)))
for j in range(200): worst = max(worst, (ratio(ffn(sum(rng.normal()*g['Gn'](nn, eta)*rng.uniform(0.2, 1) for nn in range(3, 30, 2)))), 'rand %d' % j))
for kk in (0.5, 1, 2, 3, 5, 8):
    for sc in (4, 16, 64): worst = max(worst, (ratio(ffn(np.sin(kk*eta)*np.exp(-eta**2/sc))), 'sin %g/%d' % (kk, sc)))
print('ADV s=0: max |<L(mw),w>|/Q = %.6f [%s] vs Galerkin K(0) %.6f -> %s' % (*worst, res['grid']['0.0']['K'], 'ok' if worst[0] <= res['grid']['0.0']['K']*1.001 else 'VIOLATION'))
