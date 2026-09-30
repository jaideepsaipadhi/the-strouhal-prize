"""strongres.py -- 185 item (a): a BASIS-INDEPENDENT residual measure for a Galerkin orbit.
The strong velocity-form residual F = Omega d_tau u + (curl-form advection) + nu curl zeta  (mod gradients) of the finite
coefficient field x is computed with the FULL (untruncated) products (Kout = 2K, Mout = 2M), so for a finite x it is the exact
continuum residual (up to quadrature/rounding and the r = R closure).  Reported: L2(tau,theta,r) norm (upper bound for ||P F||),
split into the in-space part (|k|<=K,|m|<=M) and the truncation tails (|k|>K or |m|>M), per radial shell.
usage: python3 strongres.py x.npz SIZE [Ktrunc Mtrunc]   (optional: first truncate x to (Ktrunc, Mtrunc) - resolution study)"""
import sys, os, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'gal'))
import numpy as np, gal_core as gc, gal_fourier as gf
f, size = sys.argv[1], sys.argv[2]
d = np.load(f, allow_pickle=True); x = d['x']; gc.set_re(65)
c, Om = gc.unpack_x(x, size); core = gc._core_for(size); K, M = core.K, core.M
if len(sys.argv) > 4:
    Kt, Mt = int(sys.argv[3]), int(sys.argv[4]); c = gf.resize(gf.resize(c, Kt, Mt), K, M)   # zero modes beyond (Kt, Mt)
K2, M2 = 2*K, 2*M
rq, wq = core.rq, core.wq
tot = {'in': 0.0, 'tail_k': 0.0, 'tail_m': 0.0}; shells = {}
edges = [1, 2, 5, 10, 20, 40, 70, 100.0001]
kv = gf.kvec(K2)[:, None, None]; mv2 = gf.mvec(M2)[None, :, None]
for s in range(0, len(rq), 64):
    r, w = rq[s:s+64], wq[s:s+64]
    ur, ut, z, z1 = core.fields(c, r); br, bt, bz, bz1 = core.base_fields(r)
    P = lambda a: gf.resize(a, K2, M2)
    ur, ut, z, z1, br, bt, bz, bz1 = map(P, (ur, ut, z, z1, br, bt, bz, bz1))
    Ur, Ut, Z, Z1 = ur+br, ut+bt, z+bz, z1+bz1
    ri = (1/r)[None, None, :]
    Fr = 1j*Om*kv*ur + core.nu*1j*mv2*Z*ri - gf.product(Z, Ut, K2, M2)
    Ft = 1j*Om*kv*ut - core.nu*Z1 + gf.product(Z, Ur, K2, M2)
    W = (2*np.pi*w*r)[None, None, :]
    e = (np.abs(Fr)**2 + np.abs(Ft)**2)*W*2*np.pi          # Parseval in (tau, theta): sum |c|^2 * (2pi)^2 / (2pi) per tau-average
    kk = np.abs(gf.kvec(K2)); mm = np.abs(gf.mvec(M2))
    inK = (kk <= K)[:, None, None]; inM = (mm <= M)[None, :, None]
    tot['in'] += e[inK & inM].sum() if False else (e*(inK & inM)).sum()
    tot['tail_k'] += (e*(~inK)).sum(); tot['tail_m'] += (e*(inK & ~inM)).sum()
    for a_, b_ in zip(edges[:-1], edges[1:]):
        sel = (r >= a_) & (r < b_)
        shells.setdefault(f'{a_:g}-{b_:g}', [0.0, 0.0])
        shells[f'{a_:g}-{b_:g}'][0] += (e[..., sel]*(inK & inM)).sum(); shells[f'{a_:g}-{b_:g}'][1] += (e[..., sel]*~(inK & inM)).sum()
tag = f"{size}" + (f" truncated to K={sys.argv[3]},M={sys.argv[4]}" if len(sys.argv) > 4 else "")
print(f"{tag}:  ||F||_L2 in-space = {np.sqrt(tot['in']):.4e}   tail(|k|>K) = {np.sqrt(tot['tail_k']):.4e}   tail(|m|>M) = {np.sqrt(tot['tail_m']):.4e}")
print("   shells (in, tail):", {k: (f'{np.sqrt(v[0]):.2e}', f'{np.sqrt(v[1]):.2e}') for k, v in shells.items()})
