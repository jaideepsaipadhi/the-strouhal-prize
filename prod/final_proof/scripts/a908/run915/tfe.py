# test of formerr.py: form(true) - [form(polynomials) with the reserved parts removed] + price must be >= 0 ; size of the price
import os,sys;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909')
import numpy as np
import form
from form import *
from formerr import *
rng=np.random.default_rng(1);m=Modes(14);KG_,KP_=form.KG,form.KP
E0=dict(zip((1.1,2.,5.,20.,30.,80.,200.,700.),([3e-8,2e-8,2e-6,3e-7,3e-7,2e-5,1e-5],[8e-8,8e-8,7e-7,1e-6,2e-6,2e-5,3e-5],[1e-8,3e-8,9e-8,2e-7,8e-7,6e-6,4e-5],[1e-7,1e-7,2e-6,2e-6,5e-6,1e-3,1e-3],[6e-7,5e-7,7e-5,3e-5,8e-5,1e-2,8e-3],[1e-7,1e-7,2e-5,1e-5,1e-5,5e-3,3e-3],[3e-9,2e-9,8e-7,4e-7,3e-7,3e-4,2e-4],[9e-10,4e-10,2e-7,7e-8,6e-8,8e-5,4e-5])))
for R in E0:
    th=np.linspace(.05,1.,5);B=base([R],th)[:,:,0];r=np.full(5,R);pw=np.array([1/R,1/R,1,1,1,R,R])[:,None,None];B0=B*pw;e=np.array(E0[R])
    dB=(rng.normal(size=B.shape)+1j*rng.normal(size=B.shape));dB[:,0]=dB[:,0].real;amp=lambda X:(abs(X[:,0])+2*abs(X[:,1:]).sum(1));dB*=(e[:,None]/amp(dB))[:,None];form.KG=form.KP=0.;C1,PM=cform(m,r,th,B+dB/pw,maps=True);form.KG,form.KP=KG_,KP_;C2,PM2=cform(m,r,th,B,maps=True);v=amp(B0).max(1)*1.1
    ev=[abs(a).max() for a in eps(r,th)];ev2=[abs(a).max() for a in eps2(r,th)] if AL and R>RAL else None;KF=.002*eps(r,th)[0].min()/.05 if R<120 or R>400 else 0.
    E=form_err(v,e,R,ev,KF,ev2);w=nu/R**2;s=np.r_[np.ones(3)/np.sqrt(ETA*w),np.ones(2)/np.sqrt(C0),1/np.sqrt(E[5,5]+1e-12)];dg=diagonal(E,s);n6=6*m.N;P=PM2[0].reshape(5,m.N,n6);D=(C1-C2).reshape(5,n6,n6)+KF*np.matmul(P.transpose(0,2,1),P);D[:,np.arange(n6),np.arange(n6)]+=np.repeat(dg,m.N);w_=np.linalg.eigvalsh(D)
    print('r=%g: smallest eigenvalue of (change + price), relative to the price: %.2f ; price / reserve: second derivatives %.1e , first %.1e ; psi %.1e'%(R,(w_[:,0]).min()/dg.max(),dg[:3].max()/(ETA*w),dg[3:5].max()/C0,dg[5]))
