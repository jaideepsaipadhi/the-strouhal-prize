"""361: dense core Jacobian (gal Galerkin, coarse sd orbit) + its trace-row border maps. numpy => IND."""
import os, sys, json, time, numpy as np
sys.path.insert(0, '/root/cyl/prod/final_proof/scripts/gal')
f = sys.argv[1]; Z = np.load(f, allow_pickle=True); meta = json.loads(str(Z['meta'])); x = Z['x']; size = meta['size_spec']
import gal_bc as gb, gal_core as gc, gal_jac as gj, gal_fourier as gf
gc.set_re(meta['Re']); gb.set_dtn_anchor(meta['dtn_anchor'])
n = len(x); t0 = time.time(); v = np.zeros(n); v[0] = 1; gj.jac_action(x, v, size); print('one matvec', time.time()-t0, 'n', n, flush=True)
if len(sys.argv) > 2 and sys.argv[2] == 'time': sys.exit()
J = np.empty((n, n))
for i in range(n):
    v[:] = 0; v[i] = 1; J[:, i] = gj.jac_action(x, v, size)
    if i % 500 == 0: print(i, time.time()-t0, flush=True)
C, c, Om = gj._ctx(x, size); b = C.basis; K, M, nj = C.K, C.M, C.n
# trace-row / trace-dof positions in the packed layout: tag the (k,m,j) array with its j index
tag = np.zeros((2*K+1, 2*M+1, nj), complex); tag[:] = np.arange(nj)[None, None, :]+1
kk = np.zeros_like(tag); kk[:] = np.arange(-K, K+1)[:, None, None]
pj = gf.pack(tag, -1).ravel().real; pk = gf.pack(kk+0j, -1).ravel().real
ti = b.trace_idx; rows = {q: np.where(np.isin(np.round(pj)-1, [ti[q]]))[0] for q in (0, 1)}
np.savez(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'corejac361_'+os.path.basename(f)), J=J, pj=pj, pk=pk, tr0=rows[0], tr1=rows[1], K=K, M=M, nj=nj, Om=Om)
print('done', time.time()-t0, {q: len(r) for q, r in rows.items()})
