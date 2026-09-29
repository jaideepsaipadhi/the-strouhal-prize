"""b8_dtn_mode.py -- 146 Sec.4: localise the bottom singular pair of the packed k = 0 block (FLOAT diagnostic).
  GAL_DTN=symbol python3 b8_dtn_mode.py X.npz SIZE   ->  sigma_min (inverse iteration), m-profile and trace-dof share of v and u."""
import sys, os, json, time
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here); sys.path.insert(0, os.path.join(here, 'gal'))
import numpy as np, scipy.linalg as sla
import gal_core as gc, gal_bc as bc, gal_newton as gn, b8_block as BB
xf, dst = sys.argv[1], sys.argv[2]
z = np.load(xf, allow_pickle=True); meta = json.loads(str(z['meta']))
src = ','.join(str(meta['size'][k]) for k in ('elems', 'p', 'M', 'K')); gc.set_re(float(meta.get('Re', 65.0)))
x = gn.prolong_gal(np.asarray(z['x'], float), src, dst)
core = gc._core_for(dst); c, Om = gc.unpack_x(x, dst); M, nj = core.M, core.n
mode = bc.resolve_dtn(M)
if mode == 'exact': bc.set_dtn_anchor(bc.dtn_anchor(Om))
L0, _, _ = BB.packed_block(core, c, Om, 0, drag_border=False)
lu = sla.lu_factor(L0); rng = np.random.default_rng(0); v = rng.standard_normal(L0.shape[0])
for it in range(30):
    y = sla.lu_solve(lu, v); v = sla.lu_solve(lu, y, trans=1); v /= np.linalg.norm(v)
u = L0 @ v; smin = np.linalg.norm(u); u /= smin
ti = np.asarray(core.basis.trace_idx)
def prof(w):
    W = (w.reshape(M, nj)**2); pm = W.sum(1); tr = W[:, ti].sum()
    top = np.argsort(pm)[::-1][:5] + 1
    return dict(m_top=top.tolist(), m_share=[float(pm[t - 1]) for t in top], trace_share=float(tr),
                m_mean=float((np.arange(1, M + 1)*pm).sum()))
print(json.dumps(dict(size=dst, dtn=mode, sigma_min=float(smin), right=prof(v), left=prof(u))), flush=True)
