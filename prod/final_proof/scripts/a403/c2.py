import numpy as np
exec(open('numrange.py').read().split('# diagnostics')[0])
K = Tm.T @ M; Ks = (K + K.T)/2      # <M phi, T phi>
ev = eigh(Ks, np.diag(lam), eigvals_only=True)
print("C2 = sup |<M phi, T phi>| / <Lam phi,phi> :", max(abs(ev[0]), abs(ev[-1])), " (max", ev[-1], "min", ev[0], ")")
