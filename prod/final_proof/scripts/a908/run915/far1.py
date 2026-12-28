# far field of the steady part of solution i: least-squares fits of the total stream function by the nine tangents in windows of r
import os,sys;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909');sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a908')
import numpy as np
from flow9 import Spl,inv,fwd
from wakeorb import _tangent_objects,_Part,wake,fields,switch
f=sys.argv[1];i=int(sys.argv[2]);z=np.load(f);c=z['c'][i:i+1,:,:,:1].astype(float);S=Spl(c,z['rk'],int(z['nxi']),int(z['PD']),[0]);W=dict(np.load('/tmp/w914/ws27.npz'));O=[_Part(o,0,99) for o in _tangent_objects(W)];par=z['par'][i]
np.set_printoptions(precision=2,linewidth=220)
CR=float(os.environ.get("CR","3e9"));xi=np.linspace(.01,.99,60)
def data(r):
    rho=np.log(r);th=fwd(rho,np.tile(xi,(len(r),1)))[0];R=np.broadcast_to(r[:,None],th.shape);sp=S.polar(rho,th,val=True)[5][0,0];T=np.stack([fields(o,R,th)[0] for o in O]);k=switch(R,CR,3.)[0];return th,R,sp,T,k,sp+k*np.tensordot(par,T,1)
print('par',par)
for lo,hi in ((1e6,2e6),(1e7,2e7),(1e8,2e8),(3e8,6e8),(1e9,2e9),(3e9,6e9),(6e9,1.2e10),(1.2e10,2.4e10),(2.4e10,5e10),(5e10,8e10),(8e10,1.5e11)):
    r=np.exp(np.linspace(np.log(lo),np.log(hi),7));th,R,sp,T,k,tot=data(r);A=T.reshape(9,-1).T;b=tot.ravel();o=[]
    for m in (1,3,5,7,9):
        sc=np.linalg.norm(A[:,:m],axis=0);q,_,_,sv=np.linalg.lstsq(A[:,:m]/sc,b,rcond=1e-13);o.append('%d: %.1e'%(m,np.linalg.norm(A[:,:m]@(q/sc)-b)/np.linalg.norm(b)))
    print('%.1e-%.1e: |total| %.2e |spline| %.2e |sum of explicit| %.2e |single terms| %s ; residual of the fit with the first m: %s ; fitted (9)'%(lo,hi,abs(tot).max(),abs(sp).max(),abs(tot-sp).max(),np.abs(par[:,None]*A.T).max(1),' '.join(o)),q/sc)
print('profiles')
for r0 in (1e7,1e8,1e9,1e10,1e11):
    th,R,sp,T,k,tot=data(np.array([r0]));print('r=%.1e  theta*sqrt(r): '%r0,(th[0]*np.sqrt(r0))[::3]);print('   theta  ',th[0][::3]);print('   total  ',tot[0][::3]);print('   T0*par0',(par[0]*T[0,0])[::3]);print('   spline ',sp[0][::3])
