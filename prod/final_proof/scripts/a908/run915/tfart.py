import os,sys,time;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909')
from cell3t import *
import form
t=time.time();rk,thg,A=setup(3,1050,9.5e8);A.fun=None;A.nf=A.nfun=A.nslot=0;print('strips',len(rk)-1,'cells',sum(len(t_)-1 for t_ in thg[:len(rk)-1]),'%.0fs'%(time.time()-t),flush=True)
for R in [float(v) for v in sys.argv[1].split(',')]:
    j=int(np.argmin(abs(np.log(rk/R))));q=int(sys.argv[2]);th=thg[j][q:q+3];A.tm[:]=0;A.reset();t=time.time();a=A.strip(rk[j],rk[j+1],th);ta=time.time()-t
    form.KG=form.KP=0.;B=Cells(3,int(os.environ.get('NG2','11')));B.fix=A.pen;b=B.strip(rk[j],rk[j+1],th);form.KG,form.KP=KG,KP
    for p,q_ in zip(a,b): d=1/np.sqrt(abs(np.diag(q_)));D=(p-q_)*d[:,None]*d;w=np.linalg.eigvalsh(D);wq=np.linalg.eigvalsh(q_*d[:,None]*d);print('r=%.4g h1=%.3f th=%.2e H=%d: difference (cell3-cell2) %.1e .. %.1e ; of cell2: %.1e .. %.1e'%(rk[j],np.log(rk[j+1]/rk[j]),th[0],A.H,w[0],w[-1],wq[0],wq[-1]))
    print('   |R| at the points %.1e , sup %.1e ; kappa %.1e ; price/reserve %s ; interpolation of C %.1e ; boxes %s NC,ny %s tail %.2f ; quadrature %.1e ; %.1fs (%s)'%(A.rho,A.sR,A.kap,' '.join('%.1e'%v for v in A.price[:4]),A.eC,A.nbox,A.nch,A.tmin,A.eQ,ta,' '.join('%.1f'%v for v in A.tm)),flush=True)
