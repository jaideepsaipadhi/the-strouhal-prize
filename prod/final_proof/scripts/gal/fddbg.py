import os; os.environ.update(GAL_R='48',GAL_BC_M0='DTN')
import numpy as np,gal_core as gc,gal_jac as GJ
S=gc.size_str('6,10,176,10,G8:2:24:3,Z8.0:96');x=np.load('/tmp/R48M176d/orbit.npz')['x']
C,c,Om=GJ._ctx(x,S);K,M,n=C.K,C.M,C.n;NT=2*M+1;kk=5;nu=C.nu;mv=np.arange(-M,M+1)
rq,wq=C.rq,C.wq
rng=np.random.default_rng(0);a=np.zeros((NT,n),complex);a[M-3:M+4,10:150]=rng.standard_normal((7,140))
dc=np.zeros((2*K+1,NT,n),complex);dc[K+kk]=a
ex=GJ.jac_array(C,np.zeros_like(c),Om,dc,real=False,bc_rows=False,base=False)[K+kk]
# my m-space version (no base)
E=[C.basis.eval(rq,d) for d in range(4)];p=[a@e.T for e in E]   # (NT,nq)
m=mv[:,None];ri=1/rq[None,:]
ur=1j*m*p[0]*ri;ut=-p[1];z=-(p[2]+p[1]*ri-m**2*p[0]*ri**2);z1=-(p[3]+p[2]*ri-p[1]*ri**2-m**2*p[1]*ri**2+2*m**2*p[0]*ri**3)
Fr=1j*kk*Om*ur+nu*1j*m*z*ri;Ft=1j*kk*Om*ut-nu*z1
Wt=2*np.pi*wq*rq
Ar,At=C.test_fields(rq)   # (NT,nq,n)
mine=np.einsum('mq,mqj->mj',Fr*Wt,Ar.conj())+np.einsum('mq,mqj->mj',Ft*Wt,At.conj())
mine2=np.einsum('mq,qj->mj',Fr*Wt*(-1j*m)*ri,E[0])+np.einsum('mq,qj->mj',Ft*Wt*(-1),E[1])
for nm,v in [('tests exact',mine),('tests no-pa',mine2)]: print(nm,'%.3e'%(np.linalg.norm(v-ex)/np.linalg.norm(ex)))
print('rows split |ex| by col group', [round(float(np.linalg.norm(ex[:,g])),3) for g in [slice(0,4),slice(4,61),slice(61,67),slice(67,177)]])
print('diff no-pa by col group', [round(float(np.linalg.norm((mine2-ex)[:,g])),3) for g in [slice(0,4),slice(4,61),slice(61,67),slice(67,177)]])
