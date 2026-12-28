import os,sys,time;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909')
from cell3 import *
import form,formerr,flowerr
np.set_printoptions(precision=2,linewidth=220)
rk,thg,A=setup(3,E_('RA',1),E_('RB',1))
for R in [float(v) for v in sys.argv[1].split(',')]:
    j=int(np.argmin(abs(np.log(rk/R))));ra,rb=rk[j],rk[j+1];th=thg[j];x0,x1=np.log(ra),np.log(rb);h1=x1-x0;nc=len(th)-1;pw=np.array([-1.,-1,0,0,0,1,1]);nf=14;g=leggauss(nf)[0];rF=np.exp(x0+h1*(g+1)/2)
    BF=base(rF,np.concatenate([th[n]+(th[n+1]-th[n])*(g+1)/2 for n in range(nc)])).reshape(7,KB+1,nf,nc,nf)*(rF[None]**pw[:,None])[:,None,:,None,None];c=A.coef(BF);ef,vf=A.FE(x0,x1,th,c);osc=np.sqrt((abs(c[:,:,1:]).sum((3,4))**2).sum(2))*2**.5+ef;c[:,:,1:]=0;e,v=A.FE0(x0,x1,th,c[:,:,:]);
    eb=epsbound(x0,x1,0.);ep=z30((eb[0],eb[1],0.,eb[2]));ep2=z30((eb[3],eb[4],0.,eb[5]));cap=np.r_[np.full(3,ETA*nu/rb**2),np.full(2,min(C0,1e9)),1.]
    print('r=%.4g..%.4g : osc amplitudes (max over the cells) '%(ra,rb),osc.max(0),' full e',ef.max(0),'steady e',e.max(0))
    for n in (0,nc//4,nc//2,nc-1):
        dg=th[n+1]-th[n];E=form_err(v[n],osc[n],ra,ep,1e-3*C0,ep2,comm=True,cr=None);sc=np.r_[1/np.sqrt(cap[:3]),1/np.sqrt(np.array([ETA*nu/rb**2/(gq(SD:=4)**2*h1*h1),ETA*nu/rb**2/(gq(4)**2*dg*dg)])),1.];c2=1/sc**2;print('      cell %d eps0 %.2e :'%(n,ep2[0]),' weighted sums (steady: eta nu/r^2, viscous cap)',(E@sc/sc/c2)[:5],'  (osc: C0) ',(E[3:5,:5]@(1/np.sqrt(cap[:5]))/(1/np.sqrt(cap[3:5]))/cap[3:5]))
