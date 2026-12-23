"""usage: fine0.py p M Min K : embed the K=26 orbit in a finer gal space, residual there, its L2 norm (Stokes-dual) and H2 size of the plain Stokes correction nu^-1 S^-1 r, by harmonic / band."""
import os,sys,numpy as np
p,MF,MI,K=map(int,sys.argv[1:5]);SC=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NEW=bool(os.environ.get('NEWG'))
GE,BM,KO_=[int(v) for v in os.environ.get('NEWG','6,176,26').split(',')] if NEW else (6,176,26);z=np.load(os.environ.get('GSRC',SC+'/../data/session_1127/g48_M176.npz'));gf_='/tmp/g48_M%d.npz'%MF;d=MF-int(z['M']);np.savez(gf_,**{**{k:z[k] for k in z.files},'gA':np.pad(z['gA'],((0,0),(d,d))),'gB':np.pad(z['gB'],((0,0),(d,d))),'M':MF});os.environ['GAL_BC_G']=gf_
from common import *
import scipy.linalg as sla
d=MF-BM;q=np.load(OUT+('/orbit_K%d.npz'%KO_));c0=padK(q['c'],K);Om=float(q['Om']);C0=gc._core_for(SPEC%1);S=(str(GE)+',%d,%d,%d,'+os.environ.get('GR','G8:2')+',Z8.0:%d' if NEW else '6,%d,%d,%d,G8:2:24:3,Z8.0:%d')%(p,MF,K,MI);C=gc._core_for(S);print('n',C0.n,'->',C.n,'elements equal',len(C0.basis.elems)==len(C.basis.elems) and np.allclose(C0.basis.elems,C.basis.elems),flush=True)
rr=np.asarray(C.rq);A=np.concatenate([np.asarray(C.basis.eval(rr,d))/(1+(p*3.)**d) for d in range(3)]);B=np.concatenate([np.asarray(C0.basis.eval(rr,d))/(1+(p*3.)**d) for d in range(3)]);sc_=np.linalg.norm(A,axis=0)
PD0=set(np.nonzero(np.any(C0.pa!=0,0)|np.any(C0.pb!=0,0))[0]);I=np.linalg.lstsq(A/sc_,B,rcond=1e-13)[0]/sc_[:,None];print('embedding error %.1e'%(np.linalg.norm(A@I-B)/np.linalg.norm(B)),flush=True)
c=np.zeros((2*K+1,2*MF+1,C.n),complex);c[:,d:d+2*BM+1]=np.einsum('ij,kmj->kmi',I,c0);c=gf.P_S(gf.make_real(c),-1);gc.set_phase_ref(S,c);x=gc.pack_x(c,Om,S)
t=time.time();R,ph=gc.unpack_x(gc.residual(x,S),S);print('residual %.0fs'%(time.time()-t),flush=True)
ti=list(C.basis.trace_idx[:2]);print('closure rows |R|: %.2e'%np.linalg.norm(R[:,:,ti]))
act=C.zone.act if C.zone is not None else np.ones((2*MF+1,C.n),bool)
if act.ndim==1: act=np.ones((2*MF+1,C.n),bool)&act
rq,wq=rr,np.asarray(C.wq);n=C.n;G=np.zeros((MF+1,n,n))
for a in range(0,len(rq),16):
    r=rq[a:a+16];W=(2*np.pi*wq[a:a+16]*r)[:,None];Ar,At=C.test_fields(r)
    for m in range(MF+1): G[m]+=((Ar[MF+m].conj()*W).T@Ar[MF+m]+(At[MF+m].conj()*W).T@At[MF+m]).real
L2=np.zeros((K+1,2*MF+1));E=np.zeros((K+1,2*MF+1,n),complex)
for m in range(-MF,MF+1):
    J=np.nonzero(act[MF+m])[0];J=np.array([j for j in J if j not in ti]);g=G[abs(m)][np.ix_(J,J)];g=.5*(g+g.T);dd=1/np.sqrt(np.diag(g));w,Q=np.linalg.eigh(g*np.outer(dd,dd));ok=w>1e-13*w[-1]
    rh=R[K:,MF+m][:,J]*dd;y=(rh@Q)[:,ok];L2[:,MF+m]=(abs(y)**2/w[ok]).sum(1);E[:,MF+m][:,J]=((y/w[ok])@Q[:,ok].T)*dd/.04
fk=np.repeat([1.]+[2.]*K,1);T=(L2*fk[:,None]);am=abs(np.arange(-MF,MF+1))
print('|F|_L2 (projected on the fine space, trace rows excluded) = %.3e'%np.sqrt(T.sum()));print(' by k:',' '.join('%.1e'%np.sqrt(v) for v in T.sum(1)[:14]));print(' |m|<=96 %.2e  97-176 %.2e  >176 %.2e'%tuple(np.sqrt(T[:,(am>=a)&(am<=b)].sum()) for a,b in ((0,96),(97,176),(177,999))))
print(' m-bands:',' '.join('%d-%d:%.1e'%(a,a+15,np.sqrt(T[:,(am>=a)&(am<a+16)].sum())) for a in range(0,MF+1,16)));print('plain Stokes correction |vort-level H2 part| = %.3e'%(np.sqrt(T.sum())/.04));np.savez(OUT+'/fine_p%d_M%d_K%d.npz'%(p,MF,K),R=R[K:],E=E,I=I,L2=L2)
