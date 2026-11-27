import sys, numpy as np, gal_newton as gn, gal_core as gc
for f,s in [(a.split('@')[0],a.split('@')[1]) for a in sys.argv[1:]]:
    x,m=gn.load_checkpoint(f) if f.endswith('.npz') else None
    r=gc.residual(x,s); print(f,s,'|R| %.3e'%np.linalg.norm(r),flush=True)
