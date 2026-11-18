import numpy as np, sys
exec(open('numrange.py').read().split('# diagnostics')[0])
ev, V = np.linalg.eigh(S)
print("eig sym(M) (standard):", np.round(ev[:6],6), '...', np.round(ev[-4:],12))
print("# eigenvalues < -1e-8:", (ev < -1e-8).sum(), "of", len(ev))
# rank-one / low-rank structure?
neg = V[:, ev < -1e-8]; print("neg eigvecs leading coeffs (first vec):", np.round(neg[:6, 0], 4))
