import numpy as np,subprocess,os
from m0lib import *
f='/tmp/c48S.bin'; S0=M0(f); YS=np.load('/tmp/phallS.npy')
oo=np.argsort(rq); last=oo[-16:]; xl=rq[last]; al,bl=xl.min(),xl.max(); cl=(al+bl)/2; hl=(bl-al)/2+1e-9; Vl=np.polynomial.legendre.legvander((xl-cl)/hl,15)
uRf=lambda y: np.real(-np.polynomial.legendre.Legendre(np.linalg.solve(Vl,(S0.Bd[0]@y)[last,0])).deriv()((48-cl)/hl)/hl)
uR=np.array([uRf(y) for y in YS])
T=S0.run(list(YS),uR,YS[0]); write_table('/tmp/m01d.bin',T)
print('fit check t=0: m0 coef vs exact', np.linalg.norm(T[1]-YS[1][:,0])/np.linalg.norm(YS[1][:,0]))
E='/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412/integ9c'
subprocess.run([E,f,'/tmp/fx3.bin'],env=dict(os.environ,M0FIX='/tmp/m01d.bin',ABC='/tmp/nqS.bin',CVEC='/tmp/cv48Sd1.bin',OSEEN='48'),capture_output=True)
