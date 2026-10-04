import numpy as np
from common323 import *
k=1
Yf = lambda z: 0.2*np.exp(-g1*z)*Wf(R0+z)
dYf = lambda z: Yf(z)*(-g1+1/(4*(R0+z)))
for n in [64,128,256]:
    so = old_solve(k, n); s = so['s']; B = so['B']
    rd = B@Yf(s); rd[0]=0
    sel = s<8000
    e, r = true_residual(k, Yf, dYf, S=8000.0, h=1.0, srows=s[sel]); rt = r[np.searchsorted(e, s[sel])]; rt[0]=0
    d = np.abs(rd[sel]-rt); i=np.argmax(d)
    print(n, "max|disc-true| at nodes", f"{d.max():.2e} at s={s[sel][i]:.2f}", " |true|max", f"{np.abs(rt).max():.2e}")
    print("   per region:", [f"{d[(s[sel]>=a)&(s[sel]<b)].max():.1e}" for a,b in [(0,5),(5,50),(50,400),(400,8000)]])
