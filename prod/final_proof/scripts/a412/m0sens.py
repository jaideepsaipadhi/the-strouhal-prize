import numpy as np
from m0lib import *
f='/tmp/c48S.bin'; S0=M0(f); YS=np.load('/tmp/phallS.npy'); piv=np.fromfile('/tmp/cv48Sd1.bin',np.int64,161)[0]
oo=np.argsort(rq); last=oo[-16:]; xl=rq[last]; al,bl=xl.min(),xl.max(); cl=(al+bl)/2; hl=(bl-al)/2+1e-9; Vl=np.polynomial.legendre.legvander((xl-cl)/hl,15)
uRf=lambda y: np.real(-np.polynomial.legendre.Legendre(np.linalg.solve(Vl,(S0.Bd[0]@y)[last,0])).deriv()((48-cl)/hl)/hl)
uR=np.array([uRf(y) for y in YS]); E=np.fromfile('/tmp/ngaS.bin')[1:].reshape(-1,2)[:,0]
for sc in (1.0,1.02,1.05):
  T=S0.run(list(YS),sc*uR,YS[0]); print('uR x%.2f: psi0(R) max rel err %.2e'%(sc,abs(T[:,piv].real-E).max()/abs(E).max()),flush=True)
