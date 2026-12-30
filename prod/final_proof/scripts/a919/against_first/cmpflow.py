# comparison of the new values with the old evaluators (check only)
import sys,os,time
os.environ.update(KB='17',FLOW9=','.join('/tmp/w914/%s.npz'%f for f in ('y6f','i_b4','i_f5','d4','e4','t4','u4','c3','g1')),WAKE9='/tmp/w914/ws27.npz')
sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a919')
import numpy as np
from flow2 import *
F=orbit();t=time.time()
# own derivatives on small rectangles
def fields(F,r0,r1,t0,t1,n=12):
    g=gauss(n)[0];R=np.exp((np.log(r0)+np.log(r1))/2+g*np.log(r1/r0)/2);T=(t0+t1)/2+g*(t1-t0)/2;V=F.values(R,T);D=interp_matrices(g,np.array([-.5,.1,.7]),range(5));hr,ht=np.log(r1/r0)/2,(t1-t0)/2
    d=lambda i,j:np.einsum('ab,cbd,ed->cae',D[i],V,D[j])/hr**i/ht**j
    r=np.exp((np.log(r0)+np.log(r1))/2+np.array([-.5,.1,.7])*hr);th=(t0+t1)/2+np.array([-.5,.1,.7])*ht;return r,th,d
sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909')
from flow9 import base9
import flow9;print(flow9.__file__)
for r0,r1,t0,t1 in [(1,1.05,.5,.6),(1.4,1.5,2.,2.1),(3,3.2,.2,.3),(10,10.8,.1,.16),(47,49,.01,.06),(120,123,.0,.02),(400,410,.0,.01),(1000,1050,3.1,3.1415),(9000,9500,0.001,.004),(1e5,1.1e5,.0002,.001)]:
    r,th,d=fields(F,r0,r1,t0,t1);R=r[None,:,None];s=np.sin(th)[None,None];c=np.cos(th)[None,None];u=np.r_[1.,np.zeros(34)][:,None,None]
    pr=(d(1,0)+u*R*s)/R;pt=(d(0,1)+u*R*c)/R;prr=(d(2,0)-d(1,0))/R**2;lap=(d(2,0)+d(0,2))/R**2;Wr=-(d(3,0)+d(1,2)-2*(d(2,0)+d(0,2)))/R**3;Wt=-(d(2,1)+d(0,3))/R**3
    B=base9(r,np.tile(th,(3,1)));o=np.zeros((7,35,3,3));o[:,0]=B[:,0].real
    for k in range(1,18): o[:,2*k-1]=B[:,k].real*2**.5;o[:,2*k]=-B[:,k].imag*2**.5
    print('%8g %6.3f  max differences: Psi_r %.1e Psi_t/r %.1e Psi_rr %.1e W %.1e W_r %.1e W_t/r %.1e   (sizes %.1e %.1e %.1e)'%(r0,t0,abs(pr-o[0]).max(),abs(pt-o[1]).max(),abs(prr-o[2]).max(),abs(lap-(o[2]+o[4])).max(),abs(Wr-o[5]).max(),abs(Wt-o[6]).max(),abs(o[2]).max(),abs(o[5]).max(),abs(o[6]).max()))
print(time.time()-t)
