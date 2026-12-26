"""908: true residual functionals rho_i of the global certificates on all no-slip test fields inside r<48 (g6 radial space, |m|<=272, |k|<=16), about the polished orbit.   env g6 ; ORB
 usage: certres2.py i0 i1 | final"""
import sys;FINAL=sys.argv[1]=='final';sys.path.insert(0,'../a894');sys.path.insert(0,'.')
import numpy as np,os
CL=np.load('/tmp/w908/cert_list.npz',allow_pickle=True);files=[str(f) for f in CL['files']];n=len(files);eta,C0,nu=.3,.002,.04;OD='/tmp/w908/gc'
if not FINAL:
    from common import *
    import gmode;gmode.NG=40;from gmode import Modes
    import scipy.linalg as sl
    Md=Modes(os.environ.get('MODES','glob35'));K=16;zz=np.load(os.environ['ORB']);cb=padK(zz['c'],K);Om=float(zz['Om']);C=gc._core_for(SPEC%K);C1=gc._core_for(SPEC0%1);M=C.M;rq,wq=np.asarray(C.rq),np.asarray(C.wq);mv=np.arange(-M,M+1)[:,None]
    bc_=np.array([np.asarray(C.basis.eval(np.array([r0]),d))[0] for r0 in (1.,float(C.basis.nodes[-1])) for d in (0,1)]);N0=sl.null_space(bc_,rcond=1e-12);B=[np.asarray(C.basis.eval(rq,d)).T for d in range(3)];ir=1/rq;W=2*np.pi*rq*wq;V=[N0.T@B[0],N0.T@B[1]];n0=N0.shape[1];HI=[]
    for m in range(M+1):
        X=[N0.T@v for v in (m*(B[1]*ir-B[0]*ir**2),B[2],(m*m*B[0]*ir-B[1])*ir,m*(B[1]-B[0]*ir)*ir)];GH=sum((v*W)@v.T for v in X);GL=sum((v*W)@v.T for v in (N0.T@(m*B[0]*ir),N0.T@B[1]));h=[]
        for c0 in (0.,C0): w_,Q=np.linalg.eigh(eta*nu*GH+c0*GL);g=w_>1e-11*w_.max();h.append(((Q[:,g]/np.sqrt(w_[g])).T))
        HI.append(h)
    kv=1j*gf.kvec(K)[:,None,None];CH=24
    def fields(core,c,r): b=core.basis;return core._derive([np.einsum('kmj,qj->kmq',c,np.asarray(b.eval(r,d)),optimize=True) for d in range(4)],r)
    pad=lambda a,Mi:np.pad(a,((0,0),(M-Mi,M-Mi),(0,0)));C13=gc._core_for(SPEC0%13);BFx=[]
    for i in range(int(sys.argv[1]),min(n,int(sys.argv[2]))):
        if os.path.exists(OD+'/w_%02d.npy'%i): continue
        z=np.load(files[i]);k1=(z['c'].shape[0]-1)//2;x=np.zeros((2*K+1,)+z['c'].shape[1:],complex);x[K-k1:K+k1+1]=z['c'];fz=np.zeros((2*K+1,2*M+1,len(rq)),complex);fd=fz.copy()
        for k in range(Md.KH+1):
            a,b=Md.fourier(i,k,rq,M);fz[K+k],fd[K+k]=a,b
            if k: fz[K-k],fd[K-k]=np.conj(a[::-1]),np.conj(b[::-1])
        rows=np.zeros((K+1,2*M+1,n0),complex);dO=float(z['dOm']);m=mv[None]
        for s in range(0,len(rq),CH):
            r=rq[s:s+CH];w=W[s:s+CH];ri=1/r;ur,ut,zt,_=fields(C,cb,r);p0u,p0t=ur.copy(),ut.copy();br,bt,bz,_=C.base_fields(r);ur=ur+br;ut=ut+bt;zt=zt+bz
            du,dt_,dz,dz1=[pad(a,C1.M) for a in fields(C1,x,r)];P=lambda a,b:gf.product(a,b,K,M,real=True)
            Fr=Om*kv*du+nu*1j*m*dz*ri-P(zt,dt_)-P(dz,ut)+dO*kv*p0u-nu*1j*m*fz[:,:,s:s+CH]*ri;Ft=Om*kv*dt_-nu*dz1+P(zt,du)+P(dz,ur)+dO*kv*p0t+nu*fd[:,:,s:s+CH]
            rows+=np.einsum('kmq,jq->kmj',Fr[K:]*np.conj(1j*m),V[0][:,s:s+CH]*ri*w,optimize=True)-np.einsum('kmq,jq->kmj',Ft[K:],V[1][:,s:s+CH]*w,optimize=True)
        o=np.concatenate([(HI[abs(mm)][1 if k else 0]@rows[k,M+mm])*(1. if k==0 else 2**.5) for k in range(K+1) for mm in range(-M,M+1)]);np.save(OD+'/w_%02d.npy'%i,o.astype(np.complex64));print('x_%02d: |rho|_* = %.4f'%(i,np.linalg.norm(o)),flush=True)
else:
    be=np.sqrt(CL['beta']);w=np.array([np.load(OD+'/w_%02d.npy'%i) for i in range(n)]);Gr=(w@w.conj().T).real*be[:,None]*be;print('beta '+' '.join('%.2f'%b for b in be**2));print('|rho_i|_* '+' '.join('%.3f'%v for v in np.sqrt(np.diag((w@w.conj().T).real))));print('R^2 (test fields in r<48) = %.4f'%np.linalg.eigvalsh(Gr)[-1])
