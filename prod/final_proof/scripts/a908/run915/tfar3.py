import os,sys,time,resource;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909')
from cell3 import *
import form
np.set_printoptions(precision=1,linewidth=200)
R=float(sys.argv[1]);RB=R*1.3;rk=np.unique(snap(radial(*snap([1050,9.5e8]),1.)));thg=angular(rk,1.);j=int(np.argmin(abs(np.log(rk/R))))
os.environ['RB']=str(rk[j+1]*1.0001);A=Cells3(3);print('memory %.2f GB'%(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6));ra,rb=rk[j],rk[j+1];th=thg[j][3:6]
_fv=form_val
import cell3 as _m,__main__
x0,x1=np.log(ra),np.log(rb);h1=x1-x0;nf=10;pw=np.array([-1.,-1,0,0,0,1,1]);g=leggauss(nf)[0];rF=np.exp(x0+h1*(g+1)/2);nc=2;BF=base(rF,np.concatenate([th[n]+(th[n+1]-th[n])*(g+1)/2 for n in range(nc)])).reshape(7,KB+1,nf,nc,nf)*(rF[None]**pw[:,None])[:,None,:,None,None];c=A.coef(BF);e,v=A.FE(x0,x1,th,c);print('fields',v[0],'err',e[0])
wt=np.r_[1.,np.full(c.shape[2]-1,2**.5)];p=np.arange(nf);two=True;cr=1.875/np.log(100.) if rb>1e7 else None
for R_ in RHB:
    ec=epsbound(x0,x1,h1/2*.5*(R_-1/R_));f1=np.einsum('fcij,c,i->f',abs(c[0]),wt,R_**p);f2=np.einsum('fcij,c,j->f',abs(c[0]),wt,R_**p)
    print('R',R_,'eps',np.array(ec),'\n     fields rho',f1,'\n     fields theta',f2);V=form_val(f1,ec[-1],z30((ec[0],ec[1],0.,ec[2])),z30((ec[3],ec[4],0.,ec[5])),Tf=0,h=(h1,th[1]-th[0]),gf=gq(QF)**2,cr=cr);print('  diag V',np.diag(V))
