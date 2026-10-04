"""k0q_direct.py -- 170: direct FFT value of ||S_A div(1_win G_ij)|| on k0b_ops' box (window-truncated), to compare
with the Lemma R+ bound from k0q_lemma.py (bound must dominate).  FLOAT, IND.   python k0q_direct.py R1 Xin hx hy"""
import sys, json, numpy as np
import k0b_ops as O, k0q_fields as F
R1, Xin, hx, hy = map(float, sys.argv[1:5])
b = O.Box(R1, Xin, max(1.2*R1, 5*np.sqrt(4*O.nu*Xin)), hx, hy, P=3)
out = dict(R1=R1, Xin=Xin)
for ij in ('dd', 'dl', 'll'):
    g = np.nan_to_num(F.G(b.X, b.Y, ij)); g = np.where(b.win, g, 0.0)
    T = np.array([g[0, 0], g[0, 1], g[1, 1]])
    v, vb = b.outmap(O.fft(T)); out[ij] = float(np.sqrt(np.sum(abs(v)**2) + np.sum(abs(vb)**2))*np.sqrt(hx*hy))
print(json.dumps(out), flush=True)
