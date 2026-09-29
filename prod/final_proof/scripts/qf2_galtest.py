#!/usr/bin/env python3
"""93 (QF v2) -- small Galerkin test with scripts/gal (READ-ONLY use of gal_basis): L2(r dr) projection error of model radial
profiles (wall layer delta_k = sqrt(2 nu/(k Om)); near-wake profile x (r-1)^2 so both terms satisfy the built-in psi = psi_r = 0 at r = 1) on the doc80 layout at p scaled x{0.5, 0.75, 1}.
Validates qf2_model's Chebyshev-tail normalisation (element tails vs actual C2-basis projection error). FLOAT, IND.
Run: OMP_NUM_THREADS=1 python3 scripts/qf2_galtest.py > scripts/qf2_galtest.log"""
import sys, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, 'gal'))
from gal_basis import RadialBasis
nu, Om = 2/65, 0.438
def prof(k):
    d = np.sqrt(2*nu/(k*Om))
    return lambda r: (r-1)**2*np.exp(-(r-1)/d)/d**2 + 0.4**(k-1)*(r-1)**2*np.exp(-(r-3)**2/(2*0.5**2))*np.cos(k*0.515*r)
for sc in (0.5, 1.0):
    B = RadialBasis.from_layout('doc80', scale=sc)
    rq, wq = B.quad(npts_per_elem=int(B.deg)+40); Phi = B.eval(rq, 0)
    sw = np.sqrt(wq*rq); A = Phi*sw[:, None]; Q, R = np.linalg.qr(A)   # weighted LSQ by QR (normal equations lose ~cond(M)^1/2)
    for k in (1, 4, 8, 16, 25):
        f = prof(k)(rq); fs = f*sw
        e = (fs - Q @ (Q.T @ fs))/sw; err = np.sqrt((wq*rq*e*e).sum()); nf = np.sqrt((wq*rq*f*f).sum())
        # per-element split of the error
        el = np.searchsorted(B.nodes, rq, side='right') - 1
        pe = np.bincount(np.clip(el, 0, len(B.nodes)-2), weights=wq*rq*e*e)
        print(f"scale={sc:4.2f} n={B.n:5d} k={k:2d}: rel L2 proj err={err/nf:.2e} (abs {err:.2e}); worst elem #{pe.argmax()+1} [{B.nodes[pe.argmax()]:.3f}]", flush=True)
