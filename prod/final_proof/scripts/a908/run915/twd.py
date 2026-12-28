import os,sys,time;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909')
from cell3 import *
rk,thg,A=setup(3,E_('RA',1),E_('RB',1));j=int(np.argmin(abs(np.log(rk/float(sys.argv[1])))));n=int(sys.argv[2]);A.reset();o=np.linalg.cholesky
def ch(M):
    try: return o(M)
    except np.linalg.LinAlgError: print('Woodbury matrix',M.shape,'eigenvalues',np.linalg.eigvalsh(M)[:6],'pens (Tf,T1,T2,Tp)',[(np.max(a) if np.ndim(a) else a) for a in list(A.pen.values())[-1]],flush=True);raise
np.linalg.cholesky=ch
try: A.strip(rk[j],rk[j+1],thg[j][n:n+2])
except Exception as x: print(str(x)[:200])
print('fcap (needed/cap)',A.fcap,'eC %.1e kap %.1e eQ %.1e'%(A.eC,A.kap,A.eQ),'boxes',A.nbox,A.nch,'price',A.price)
