# ||L^-1||_inf of the linear operator (lam = 0, Y = 0) vs n_eta, and which block row carries it.
import os, sys, numpy as np, runpy
src = open('street328.py').read(); src = src[:src.index("# ---------------- s = 0 diagnostic")]
ns = {'__name__': 'x'}; exec(src, ns)
G = ns['system'](ns['NC']); A = ns['lin'](G); Ai = np.linalg.inv(A); n = ns['NC']; r = np.sum(np.abs(Ai), axis=1); i = int(np.argmax(r))
print(f"NETA={ns['NETA']} n={n}: ||L^-1||_inf={r.max():.4g} at block {ns['blocks'][i//n]} s={G['s'][i%n]:.1f}; per-block max: " +
      " ".join(f"{b[0]},{b[1]}:{r[j*n:(j+1)*n].max():.0f}" for j, b in enumerate(ns['blocks']) if b[0] == 1))
