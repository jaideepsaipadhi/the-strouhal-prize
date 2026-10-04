#!/usr/bin/env python3
"""139 (qsr): validate qsr_core's transport/Stokes blocks against gal_jac.block (time-mean, k) on a small size.
Run: python3 scripts/qsr_check.py > scripts/qsr_check.log  (<1 min)."""
import sys, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, 'gal')); sys.path.insert(0, HERE)
import gal_core as gc, gal_jac as gj, gal_newton as gn
from qsr_core import Model, MeanFlow, nu
mf = MeanFlow(); Mq, Lt, k = 3, 2, 7
md = Model('16,10', Lt, Mq, mf, dmax=Mq)   # gal_jac's core only carries mean modes |d| <= Mq
B = md.B; K = 0
core = gc.Core(B, 0, Mq, nu=nu, base=True, use_bc_rows=False)
Tm = gn.radial_transfer(mf.core.basis, B)
c = np.zeros((1, 2*Mq+1, B.n), complex); c[0] = (mf.c0[0, mf.M-Mq:mf.M+Mq+1] @ Tm.T)
# gal_jac block with K=0 core cannot take k != 0 (kvec); compare transport (k=0) and Stokes separately
Jb = gj.block(core, c, mf.Om, 0, 0).toarray()
core0 = gc.Core(B, 0, Mq, nu=nu, base=False, use_bc_rows=False)
Js = gj.block(core0, np.zeros_like(c), mf.Om, 0, 0).toarray()
loc = np.array(md.cidx + md.tidx); n = B.n; nm = 2*Mq+1
idx = np.concatenate([m*n + loc for m in range(nm)])
Tref = (Jb - Js)[np.ix_(idx, idx)]; Sref = Js[np.ix_(idx, idx)]
T = md.dense_T(); S = np.zeros_like(T)
for m in range(nm): S[m*md.nl:(m+1)*md.nl, m*md.nl:(m+1)*md.nl] = nu*md.Vis[m]
print(f"transport rel diff (mean modes |d| <= Mq both) = {np.abs(T-Tref).max()/np.abs(Tref).max():.2e}")
print(f"Stokes(k=0) rel diff = {np.abs(S-Sref).max()/np.abs(Sref).max():.2e};  Vis herm/Ga err = {md.hermerr:.1e}")
