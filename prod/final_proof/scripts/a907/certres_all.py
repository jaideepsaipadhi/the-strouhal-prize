"""907: true residual functionals rho_i of all certificates against the best orbit (g6, K=16, M=272) and all test fields of the g6 radial space; keeps the vectors, so that R^2 = |sum beta_i rho_i^2| is an operator norm.
 norm |z|_*^2 = eta nu|grad z|^2 + C0 sum_{k!=0}|z_k|^2.   env g6.   usage: certres_all.py TAG i0 i1 (writes w_XX.npy) ; certres_all.py TAG final"""
import sys;TAG=sys.argv[1];FINAL=sys.argv[2]=='final';sys.path.insert(0,'../a894')
import numpy as np,os
MZ=np.load('/tmp/w907/c2d_%s.npz'%TAG);eta,C0,lam=float(MZ['eta']),float(MZ['C0']),MZ['lam'];OD='/tmp/w907/all_%s'%TAG;I=[i for i in range(len(lam)) if lam[i]<eta];nu=.04
if not FINAL:
    from common import *
    import scipy.linalg as sl
    K=16;zz=np.load(OUT+'/orbit_K16.npz');cb=padK(zz['c'],K);Om=float(zz['Om']);C=gc._core_for(SPEC%K);C1=gc._core_for(SPEC0%1);M=C.M;rq,wq=np.asarray(C.rq),np.asarray(C.wq);mv=np.arange(-M,M+1)[:,None]
    bc_=np.array([np.asarray(C.basis.eval(np.array([r0]),d))[0] for r0 in (1.,float(C.basis.nodes[-1])) for d in (0,1)]);N0=sl.null_space(bc_,rcond=1e-12);B=[np.asarray(C.basis.eval(rq,d)).T for d in range(3)];ir=1/rq;W=2*np.pi*rq*wq;V=[N0.T@B[0],N0.T@B[1]];n0=N0.shape[1];HI=[]
    for m in range(M+1):
        X=[N0.T@v for v in (m*(B[1]*ir-B[0]*ir**2),B[2],(m*m*B[0]*ir-B[1])*ir,m*(B[1]-B[0]*ir)*ir)];GH=sum((v*W)@v.T for v in X);GL=sum((v*W)@v.T for v in (N0.T@(m*B[0]*ir),N0.T@B[1]));h=[]
        for c0 in (0.,C0): w_,Q=np.linalg.eigh(eta*nu*GH+c0*GL);g=w_>1e-11*w_.max();h.append(((Q[:,g]/np.sqrt(w_[g])).T))
        HI.append(h)
    kv=1j*gf.kvec(K)[:,None,None]
    def fields(core,c,r): b=core.basis;return core._derive([np.einsum('kmj,qj->kmq',c,np.asarray(b.eval(r,d)),optimize=True) for d in range(4)],r)
    pad=lambda a,Mi:np.pad(a,((0,0),(M-Mi,M-Mi),(0,0)))
    for i in I[int(sys.argv[2]):int(sys.argv[3])]:
        if os.path.exists(OD+'/w_%02d.npy'%i): continue
        z=np.load(OD+'/x_%02d.npz'%i);k1=(z['c'].shape[0]-1)//2;x=np.zeros((2*K+1,)+z['c'].shape[1:],complex);x[K-k1:K+k1+1]=z['c'];phi=np.zeros_like(x)
        for k in range(z['phi'].shape[0]):
            phi[K+k]=z['phi'][k]
            if k: phi[K-k]=np.conj(z['phi'][k][::-1])
        rows=np.zeros((K+1,2*M+1,n0),complex);dO=float(z['dOm']);m=mv[None]
        for s in range(0,len(rq),24):
            r=rq[s:s+24];w=W[s:s+24];ri=1/r;ur,ut,zt,_=fields(C,cb,r);p0u,p0t=ur.copy(),ut.copy();br,bt,bz,_=C.base_fields(r);ur=ur+br;ut=ut+bt;zt=zt+bz
            du,dt_,dz,dz1=[pad(a,C1.M) for a in fields(C1,x,r)];fu,ft,fz,fz1=[pad(a,C1.M) for a in fields(C1,phi,r)];P=lambda a,b:gf.product(a,b,K,M,real=True)
            Fr=Om*kv*du+nu*1j*m*dz*ri-P(zt,dt_)-P(dz,ut)+dO*kv*p0u-nu*1j*m*fz*ri;Ft=Om*kv*dt_-nu*dz1+P(zt,du)+P(dz,ur)+dO*kv*p0t+nu*fz1
            rows+=np.einsum('kmq,jq->kmj',Fr[K:]*np.conj(1j*m),V[0][:,s:s+24]*ri*w,optimize=True)-np.einsum('kmq,jq->kmj',Ft[K:],V[1][:,s:s+24]*w,optimize=True)
        o=[]
        for k in range(K+1):
            for mm in range(-M,M+1): o.append((HI[abs(mm)][1 if k else 0]@rows[k,M+mm])*(1. if k==0 else 2**.5))
        o=np.concatenate(o);np.save(OD+'/w_%02d.npy'%i,o.astype(np.complex64));print('x_%02d: |rho|_* = %.4f  (|e|_* = %.3f)'%(i,np.linalg.norm(o),eta**-.5),flush=True)
else:
    from common import *
    be=np.sqrt(eta-lam[I]);w=np.array([np.load(OD+'/w_%02d.npy'%i) for i in I]);Gr=(w@w.conj().T).real*be[:,None]*be;R2=np.linalg.eigvalsh(Gr)[-1]
    C1=gc._core_for(SPEC0%1);rq,wq=np.asarray(C1.rq),np.asarray(C1.wq);B=[np.asarray(C1.basis.eval(rq,d)).T for d in range(2)];mv=np.arange(-C1.M,C1.M+1)[None,:,None];Wq=np.sqrt(2*np.pi*wq*rq);vv=[]
    for i in I: c=np.load(OD+'/x_%02d.npz'%i)['c'];vv.append(np.concatenate([(mv*np.einsum('kmj,jq->kmq',c,B[0],optimize=True)/rq*Wq).ravel(),(np.einsum('kmj,jq->kmq',c,B[1],optimize=True)*Wq).ravel()]).astype(np.complex64))
    vv=np.array(vv);Gx=(vv@vv.conj().T).real;Z2=np.linalg.eigvalsh(Gx*be[:,None]*be)[-1]
    print('directions %d ; beta_i '%len(I)+' '.join('%.2f'%b for b in be**2));print('|rho_i|_* '+' '.join('%.4f'%v for v in np.sqrt(np.diag((w@w.conj().T).real))));print('|x_i|_L2 '+' '.join('%.0f'%v for v in np.sqrt(np.diag(Gx))))
    lo=np.sqrt(np.linalg.eigvalsh(Gx)[-1])*eta**.5;print('true C is at least %.0f  (forcing the worst combination of the e_i: |sum c_i x_i|_L2 / |sum c_i e_i|_*, and |e_i|_* <= eta^-1/2)'%lo)
    R=R2**.5;ze=Z2**.5;print('R^2 = %.5f (needs < 1) ; zeta (L2) = %.1f'%(R2,ze))
    f=lambda j:((j+2*ze*R)+np.sqrt((j+2*ze*R)**2+4*(1-R2)*ze**2))/(2*(1-R2));print('bound |z|_* <= C|L* z| : C = %.1f with j=1/sqrt(C0)=%.1f ; without the residuals %.1f'%(f(C0**-.5),C0**-.5,(C0**-.5+np.sqrt(1/C0+4*Z2))/2))
