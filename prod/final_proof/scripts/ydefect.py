"""ydefect.py -- 184 item 1: truncation defect of a converged Galerkin orbit, direction by direction.
Evaluates the TRUE Galerkin residual of x (size SRC) prolonged to refined sizes (radial p/E, angular M, time K), no PC, no solve.
Output per size: packed |R| and gal_core diagnostics bands.  Memory ~ residual evaluation only.
usage: GAL_RE=65 python3 ydefect.py ckpt.npz SRC DST1 [DST2 ...]"""
import sys, os, json, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'gal'))
import numpy as np, gal_core as gc, gal_newton as gn, gal_bc as gb
ck, src, dsts = sys.argv[1], sys.argv[2], sys.argv[3:]
d = np.load(ck, allow_pickle=True); x = d['x']
meta = json.loads(str(d['meta'])) if 'meta' in d else {}
gc.set_re(float(os.environ.get('GAL_RE', meta.get('Re', 65))))
if meta.get('dtn_anchor') is not None: gb.set_dtn_anchor(meta['dtn_anchor'])
for dst in [src] + dsts:
    t0 = time.time()
    xd = x if dst == src else gn.prolong_gal(x, src, dst)
    P = gn.load_galerkin_problem(dst); R = P.residual(xd)
    diag = P.diagnostics(xd) if hasattr(P, 'diagnostics') and P.diagnostics else None
    print(f"{dst:22s} packed|R| = {np.linalg.norm(R):.4e}   [{time.time()-t0:.0f}s]", flush=True)
    if diag is not None: print("   diag:", {k: (float(v) if np.isscalar(v) else None) for k, v in (diag.items() if isinstance(diag, dict) else [])}, flush=True)
