# strips with all error terms (RIG=1) against cell2
import os,sys,time;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909');os.environ['GEOC']='/tmp/w915/geoC.npz'
from cell3 import *
import cell3
rk,thg,A=setup(3,1,1050);print('constants: K(d,24)',np.round(KD,2))
for R in [float(v) for v in sys.argv[1].split(',')]:
    j=int(np.argmin(abs(rk-R)));q=int(sys.argv[2]) if len(sys.argv)>2 else 0;th=thg[j][q:q+3];A.tm[:]=0;A.reset();t=time.time();a=A.strip(rk[j],rk[j+1],th);ta=time.time()-t
    form.KG=form.KP=0.;B=Cells(3,int(os.environ.get('NG2','11')));B.fix=A.pen;b=B.strip(rk[j],rk[j+1],th);form.KG,form.KP=KG,KP
    for p,q_ in zip(a,b):
        d=1/np.sqrt(abs(np.diag(q_)));D=(p-q_)*d[:,None]*d;w=np.linalg.eigvalsh(D);wq=np.linalg.eigvalsh(q_*d[:,None]*d);print('r=%.2f H=%d: difference (cell3-cell2) %.1e .. %.1e ; of cell2: %.1e .. %.1e'%(rk[j],A.H,w[0],w[-1],wq[0],wq[-1]))
    print('   |R| at the points %.1e , sup %.1e ; kappa %.1e ; price/reserve %s ; interpolation of C %.1e ; boxes %s NC,ny %s tail %.2f ; quadrature %.1e ; %.1fs (%s)'%(A.rho,A.sR,A.kap,' '.join('%.1e'%v for v in A.price[:4]),A.eC,A.nbox,A.nch,A.tmin,A.eQ,ta,' '.join('%.1f'%v for v in A.tm)),flush=True)
