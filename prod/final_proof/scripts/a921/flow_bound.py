"""921: second upper bound of the residual of the orbit, harmonic by harmonic.

usage: flow_bound.py K1,K2,.. [N]       env DIR ; REACH: the products are paired mode by mode up to REACH x R_k (harmonic 1: up to r = 5600), beyond that with 2 C0^(-1/2) |f_k|
Input: dumps of the first program for r < R_k (against_first/dump_orbit.py), products outside from outside.py (second program), fk.npz (norms of the products)."""
import os, sys, time
import numpy as np
import modal as M, upper, outside
from outside import flow2

DIR = os.environ.get('DIR', '/tmp/w921')
KS = [int(v) for v in sys.argv[1].split(',')]
N = int(sys.argv[2]) if len(sys.argv) > 2 else 1000
REACH = float(os.environ.get('REACH', '1.6'))
C = 2 / M.C0 ** .5
F = flow2.orbit()
fk = np.load(DIR + '/fk.npz') if os.path.exists(DIR + '/fk.npz') else None
for k in KS:
    t0 = time.time()
    g, a = np.load('%s/F_g%d.npy' % (DIR, k), mmap_mode='r'), np.load('%s/F_aux%d.npz' % (DIR, k))
    m = 16
    E = len(g) // m
    kn = a['kn'][:E + 1]
    outer, tout, crude, Ro = None, 0., 0., np.exp(kn[-1])
    if k:
        mesh = np.load(DIR + '/F_aux1.npz')['kn']
        mesh = mesh[mesh <= np.log(2600.4)]
        if k == 1:
            ko = np.linspace(kn[-1], np.log(5599.), 61)         # here the splines of flow2 end
        else:
            Ro = min(REACH * np.exp(kn[-1]), np.exp(mesh[-1]))
            ko = mesh[(mesh >= kn[-1] - 1e-9) & (mesh <= np.log(Ro) + 1e-9)]
            ko[0] = kn[-1]
        P = outside.Products(F, m=m, q=8, ns=14)
        G, T = np.empty((len(ko) - 1, m, N + 1), complex), 0.
        for e in range(len(ko) - 1):
            G[e], last, rest = P.loads(ko[e], ko[e + 1], outside.angles(np.exp(ko[e])), [k], N)[k]
            T += rest
        outer, tout, Ro = (ko, G, last[1]), C * T ** .5, np.exp(ko[-1])
        crude = C * outside.beyond(F, k, max(Ro, 2600.)) if k <= 3 else 0.
        if k > 1:
            crude += C * fk['A'][fk['kn'][:-1] > np.log(Ro) - 1e-6, k - 1].sum() ** .5
    r = upper.run(g, kn, a['ax'], k, m, N, outer=outer)
    low = r['A2'] - r['tail2'] + r['C2']
    b = (low + (r['tail2'] ** .5 + tout) ** 2) ** .5 + crude
    only = (r['An'][:E].sum() + r['Cn'][:E].sum()) ** .5
    print('HARMONIC %d: bound %.4e   (modes up to %d: %.4e, modes above: %.1e inside, %.1e outside ; products beyond r = %.4g: %.1e)   %.0f s' % (k, b, N, low ** .5, r['tail2'] ** .5, tout, Ro, crude, time.time() - t0), flush=True)
    np.savez('%s/bound_%d_%d.npz' % (DIR, k, N), b=b, byn=r['byn'], kn=r['kn'], An=r['An'], Cn=r['Cn'], Tn=r['Tn'], tout=tout, crude=crude)
