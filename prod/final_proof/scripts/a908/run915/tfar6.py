import os,sys,time;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909')
from cell3 import *
rk,thg,A=setup(3,E_('RA',1),E_('RB',1));j=int(np.argmin(abs(np.log(rk/float(sys.argv[1])))));print('strip',j,rk[j],rk[j+1],'cells',len(thg[j])-1)
for n in range(len(thg[j])-1):
    if len(sys.argv)>2 and n not in [int(v) for v in sys.argv[2].split(',')]: continue
    A.reset();t=time.time()
    try: A.strip(rk[j],rk[j+1],thg[j][n:n+2]);e=''
    except Exception as x: e=str(x)[:150]
    print('cell %d th %.4g..%.4g: |R| %.1e kappa %.1e price %s C %.1e quad %.1e eF %s cin %.1e boxes %s %s %.1fs %s'%(n,thg[j][n],thg[j][n+1],A.sR,A.kap,' '.join('%.1e'%v for v in A.price[:2]),A.eC,A.eQ," ".join("%.1e"%v for v in A.eF),A.cin,A.nbox,A.nch,time.time()-t,e),flush=True)
