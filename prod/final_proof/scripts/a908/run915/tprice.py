# price of the flow error by strip (largest over the cells) for the degrees NFS and the present KB
import os,sys,time;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909');os.environ['GEOC']='/tmp/w915/geoC.npz'
from cell3 import *
rk,thg,A=setup(3,E_('RA',1),E_('RB',48));np.set_printoptions(precision=1,linewidth=200);lo,hi=[float(v) for v in sys.argv[1].split(',')]
for j in range(len(rk)-1):
    if not lo<=rk[j]<hi: continue
    ra,rb=rk[j],rk[j+1];x0,x1=np.log(ra),np.log(rb);h1=x1-x0;th=thg[j];nc=len(th)-1;pw=np.array([-1.,-1,0,0,0,1,1]);eb=epsbound(x0,x1,0.);ep=z30((eb[0],eb[1],0.,eb[2]));ep2=None;sc_=np.r_[np.full(3,1/np.sqrt(ETA*nu/rb**2)),np.full(2,1/np.sqrt(C0)),1.];o=[]
    for nf in NFS:
        g=leggauss(nf)[0];rF=np.exp(x0+h1*(g+1)/2);BF=base(rF,np.concatenate([th[n]+(th[n+1]-th[n])*(g+1)/2 for n in range(nc)])).reshape(7,KB+1,nf,nc,nf)*(rF[None]**pw[:,None])[:,None,:,None,None];c=A.coef(BF);e,v=A.FE(x0,x1,th,c);q=[]
        for n in range(nc):
            dg=diagonal(form_err(v[n],e[n],ra,ep,1e-3*1e-3,ep2,Tf=1e-3,h=(h1,th[n+1]-th[n]),gf=gq(QF)**2,kq=1e-4),sc_);q.append([dg[:3].max()/(ETA*nu/rb**2),dg[3:5].max()/C0])
        q=np.array(q);o.append('NF %d: %.1e %.1e (cell %d), above PRM: %d of %d'%(nf,*q.max(0),q[:,1].argmax(),(q.max(1)>PRM).sum(),nc))
    print('r=%.2f '%ra,' ; '.join(o),flush=True)
