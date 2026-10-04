"""am_floquet.py (137): Floquet multipliers of the Re=65 orbit in the 16,10,M=48 Galerkin space (IND, float).
Monodromy = one-period map of gal_dns (SBDF3, D frozen at the orbit drag) linearised by forward FD; Arnoldi
(no restart, m steps) on the real state vector. Base point = saturated checkpoint ck_s3.npz (return defect 7e-7).
Usage: python3 am_floquet.py [m=20] [dt=0.01] [eps=1e-6]  -> am_floquet.log / am_floquet.npz"""
import sys, os, json, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'gal'))
import numpy as np
import gal_dns
m_kry = int(sys.argv[1]) if len(sys.argv) > 1 else 20
dt = float(sys.argv[2]) if len(sys.argv) > 2 else 0.01
eps = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-6
z = np.load('/root/cyl/dnsval/ck_s3.npz', allow_pickle=False)
meta = json.loads(str(z['meta'])); T = meta['T']; D = meta['D']
B = gal_dns.make_basis('16,10', lift=False)
d = gal_dns.DNS(B, 48, Re=65.0, dt=dt, order=3)
nsteps = int(round(T / dt)); dt_eff = T / nsteps
if abs(dt_eff - dt) > 1e-14:
    d.factor(dt_eff, 3)
c0 = z['hc'][0]
shape = c0.shape
def flow(c):
    hc, hN = [c], [d.explicit_split(c)]
    for _ in range(nsteps):
        hcp = hc + [hc[-1]] * (3 - len(hc)); hNp = hN + [hN[-1]] * (3 - len(hN))
        cn = d.step(hcp, hNp, D)
        hc = ([cn] + hc)[:3]; hN = ([d.explicit_split(cn)] + hN)[:3]
    return hc[0]
def tovec(c): return np.concatenate([c.real.ravel(), c.imag.ravel()])
def toc(v): h = v.size // 2; return (v[:h] + 1j * v[h:]).reshape(shape)
t0 = time.time()
# settle c0 onto the discrete orbit of THIS map (dt, D frozen, priming): a few periods
for _ in range(3):
    c1 = flow(c0); print('settle defect |P(c)-c|/|c| = %.3e' % (np.linalg.norm(c1 - c0) / np.linalg.norm(c0)), flush=True); c0 = c1
P0 = flow(c0); x0 = tovec(c0); p0 = tovec(P0)
print('base defect %.3e  period %.6f  steps %d  t/map %.1fs' % (np.linalg.norm(p0 - x0) / np.linalg.norm(x0), T, nsteps, (time.time() - t0) / 4), flush=True)
nx = np.linalg.norm(x0)
def mv(v):
    h = eps * nx / np.linalg.norm(v)
    return (tovec(flow(toc(x0 + h * v))) - p0) / h
rng = np.random.default_rng(0)
# start vector: random + the orbit's own fluctuation (excites the amplitude mode)
q = rng.standard_normal(x0.size) * np.abs(x0).mean() + (x0 - tovec(z['samples'][:-1].mean(0)))
Q = np.zeros((x0.size, m_kry + 1)); H = np.zeros((m_kry + 1, m_kry))
Q[:, 0] = q / np.linalg.norm(q)
for j in range(m_kry):
    w = mv(Q[:, j])
    for _ in range(2):
        hh = Q[:, :j + 1].T @ w; w -= Q[:, :j + 1] @ hh; H[:j + 1, j] += hh
    H[j + 1, j] = np.linalg.norm(w); Q[:, j + 1] = w / H[j + 1, j]
    ev, Y = np.linalg.eig(H[:j + 1, :j + 1])
    o = np.argsort(-np.abs(ev)); ev, Y = ev[o], Y[:, o]
    res = np.abs(H[j + 1, j] * Y[-1, :])
    print('[%2d %.0fs] ' % (j + 1, time.time() - t0) + '  '.join('%.4f%+.4fi(r%.0e)' % (e.real, e.imag, r) for e, r in zip(ev[:8], res[:8])), flush=True)
    np.savez(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'am_floquet.npz'), H=H[:j + 2, :j + 1], Q=Q[:, :j + 2], T=T, x0=x0)
lam = np.log(ev.astype(complex)) / T
print('FINAL multipliers mu, residual, exponent lambda = ln(mu)/T (Im mod Omega):')
for e, r, l in zip(ev[:10], res[:10], lam[:10]):
    print('  mu=%.5f%+.5fi |mu|=%.5f  res=%.1e  lambda=%.5f%+.5fi' % (e.real, e.imag, abs(e), r, l.real, l.imag))
