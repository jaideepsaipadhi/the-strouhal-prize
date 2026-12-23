"""env SPEC,B894,GAL_BC_G: interpolate the K=26 orbit of the old grid onto the new one -> OUT/orbit_init.npz; pad the closure data"""
from common import *
FR=os.environ.get('FROM','/tmp/b894/orbit_K26.npz');q=np.load(FR);C0=gc._core_for(os.environ.get('SPECF',SPEC0)%1);C=gc._core_for(SPEC%1);d=C.M-C0.M;w=np.sqrt(np.asarray(C.wq))[:,None];rr=np.asarray(C.rq);R=[1.,48.]
f=lambda C_:np.concatenate([np.asarray(C_.basis.eval(rr,k))*w for k in range(3)]+[1e3*np.asarray(C_.basis.eval(np.array(R),k)) for k in range(4)])
A,B=f(C),f(C0);s=np.linalg.norm(A,axis=0);s[s==0]=1;I=np.linalg.lstsq(A/s,B,rcond=1e-13)[0]/s[:,None];c0=q['c'];KK=(c0.shape[0]-1)//2;c=np.zeros((c0.shape[0],2*C.M+1,C.n),complex);c[:,d:d+2*C0.M+1]=np.einsum('ij,kmj->kmi',I,c0)
v0=np.einsum('kmj,rj->kmr',c0[KK:KK+2],np.asarray(C0.basis.eval(rr,2)));v1=np.einsum('kmj,rj->kmr',c[KK:KK+2,d:d+2*C0.M+1],np.asarray(C.basis.eval(rr,2)));print('n %d -> %d, elements %d -> %d, interpolation error in psi_rr (rel) %.1e'%(C0.n,C.n,len(C0.basis.elems),len(C.basis.elems),np.linalg.norm(v1-v0)/np.linalg.norm(v0)))
np.savez(OUT+'/orbit_init.npz',c=c,Om=q['Om']);open(OUT+'/VTEST','w').write('1')
