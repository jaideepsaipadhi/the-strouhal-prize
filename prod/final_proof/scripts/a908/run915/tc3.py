# one strip: cell3 against cell2 (with many quadrature points)
import os,sys,time;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909')
from cell3 import *
rk=radial(1,1050,1.);thg=angular(rk,1.)
for R in [float(v) for v in sys.argv[1].split(',')]:
    j=int(np.argmin(abs(rk-R)));th=thg[j][:3] if len(sys.argv)<3 else thg[j][int(sys.argv[2]):int(sys.argv[2])+3];A=Cells3(3);t=time.time();a=A.strip(rk[j],rk[j+1],th);ta=time.time()-t;B=Cells(3,int(os.environ.get('NG2','11')));B.fix=A.pen;t=time.time();b=B.strip(rk[j],rk[j+1],th);tb=time.time()-t
    for p,q in zip(a,b):
        d=1/np.sqrt(abs(np.diag(q)));D=(p-q)*d[:,None]*d;w=np.linalg.eigvalsh(D);wq=np.linalg.eigvalsh(q*d[:,None]*d);print('r=%.2f H=%d size %d: difference (cell3-cell2) scaled eigenvalues %.1e .. %.1e ; of cell2: %.1e .. %.1e'%(rk[j],A.H,len(p),w[0],w[-1],wq[0],wq[-1]))
    print('   sup|1-CY| at the points %.1e , |Y| %.1e , kappa %.1e ; time %.1fs (cell2: %.1fs) ; parts %s ; boxes %s points %d'%(A.rho,A.cin,A.kap,ta,tb,' '.join('%.1f'%v for v in A.tm),A.nbox,A.npt),flush=True)
