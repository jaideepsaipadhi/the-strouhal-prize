import os,sys,time;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909')
from cell3 import *
import form,formerr
np.set_printoptions(precision=1,linewidth=200)
rk,thg,A=setup(3,E_('RA',1),E_('RB',1));j=int(np.argmin(abs(np.log(rk/float(sys.argv[1])))));n0=int(sys.argv[2]);ra,rb=rk[j],rk[j+1];th=thg[j][n0:n0+2];x0,x1=np.log(ra),np.log(rb);h1=x1-x0;h2=th[1]-th[0];nc=1;pw=np.array([-1.,-1,0,0,0,1,1]);eb=epsbound(x0,x1,0.);ep=z30((eb[0],eb[1],0.,eb[2]));ep2=z30((eb[3],eb[4],0.,eb[5]));cr=1.875/np.log(form.CHI[1]/form.CHI[0]) if rb>1e7 else None
for nf in (10,14,18):
    g=leggauss(nf)[0];rF=np.exp(x0+h1*(g+1)/2);BF=base(rF,np.concatenate([th[n]+(th[n+1]-th[n])*(g+1)/2 for n in range(nc)])).reshape(7,KB+1,nf,nc,nf)*(rF[None]**pw[:,None])[:,None,:,None,None];BF[:,1:]=0;c=A.coef(BF);e,v=A.FE0(x0,x1,th,c);er,ei=A.FE0.raw;e,v=e[0],v[0];Tf=1.5*(ep2[3]);gf=gq(QF)**2;g1=gq(4)**2
    cap=np.r_[np.full(3,ETA*nu/rb**2),ETA*nu/rb**2/(g1*h1*h1),ETA*nu/rb**2/(g1*h2*h2),1.];print('NF',nf,'v',v,'\n   e',e,' points',er[0],'\n   e/v',e/v,'  e r',e[:2]*ra,' h2 %.2e eps0 %.2e'%(h2,ep2[0]),'cap',cap)
    kw=dict(Tf=Tf,h=(h1,h2),gf=gf,kq=1e-4,cr=cr,sn=min(1.,th[1]),comm=False)
    for nm,k in (('all',{}),('no chi',dict(cr=None)),('no ep2',dict(ep2=None,cr=None)),('Tf=0',dict(Tf=0.))):
        q=dict(kw,ep2=ep2);q.update(k);E=form_err(v,e,ra,ep,1e-3*Tf,**q);s_=1/np.sqrt(cap);print('   %-7s'%nm,'relative to the caps: ',(E@s_/s_/cap)[:5])
    for i in range(7): e_=e*0;e_[i]=e[i];E=form_err(v,e_,ra,ep,1e-3*Tf,ep2,**kw);print('   only field',i,(E@s_/s_/cap)[:5])
