# per-mode BS block size: max row-sum of N_k^{(m,a)} (true) at K_c 4, n 48, n_eta 4
import os, sys, numpy as np
os.environ.update(KC='4', NC='48', NETA='4', NXI='80'); sys.argv=['x']
src = open('street325.py').read().split('# ---------------- s = 0 diagnostic')[0]
exec(src); G = system(48)
for k in range(1, 5):
    ms = modes(k)
    for (i_, j_), B in sorted(G['NL'][k].items()):
        print(f"k={k} m={ms[i_]} a={ms[j_]}  ||N||_inf={np.abs(B).sum(1).max():.4e}")
