"""907: true residual of a forward certificate, measured independently: base flow = best orbit (g6, K=16, M=272), test functions = all no-slip divergence-free fields of the g6 radial space, |m|<=272, |k|<=16.
 rho(v) = <L x - e, v>;  |rho|_{V'}  by the exact Riesz solve per (k,m), V_k = nu|grad|^2 + kap_k|.|^2 (k=0: nu|grad|^2).   Prints |rho|/|e|.   env = g6.   usage: certres.py files..."""
import sys;sys.path.insert(0,'../a894')
from common import *
import scipy.linalg as sl,glob
K=16;zz=np.load(OUT+'/orbit_K16.npz');cb=padK(zz['c'],K);Om=float(zz['Om']);C=gc._core_for(SPEC%K);C1=gc._core_for(SPEC0%1);M=C.M;nu=.04;P2=2*np.pi;rq,wq=np.asarray(C.rq),np.asarray(C.wq);mv=np.arange(-M,M+1)[:,None]
bc_=np.array([np.asarray(C.basis.eval(np.array([r0]),d))[0] for r0 in (1.,float(C.basis.nodes[-1])) for d in (0,1)]);N0=sl.null_space(bc_,rcond=1e-12);B=[np.asarray(C.basis.eval(rq,d)).T for d in range(3)];ir=1/rq;W=P2*rq*wq
GH=[];GL=[]
for m in range(M+1):
    ur=m*B[0]*ir;ut=B[1];dr=m*(B[1]*ir-B[0]*ir**2);X=[N0.T@v for v in (dr,B[2],(m*ur-ut)*ir,(m*ut-ur)*ir)];GH.append(sum((v*W)@v.T for v in X));GL.append(sum((v*W)@v.T for v in (N0.T@ur,N0.T@ut)))
kv=1j*gf.kvec(K)[:,None,None]
def widen(c,k1):                                          # (2k1+1, 353, n1) -> K=16 band kept separately
    o=np.zeros((2*K+1,)+c.shape[1:],complex);q=min(K,k1);o[K-q:K+q+1]=c[k1-q:k1+q+1];return o
def fields(core,c,r):
    b=core.basis;ps=[np.einsum('kmj,qj->kmq',c,np.asarray(b.eval(r,d)),optimize=True) for d in range(4)];return core._derive(ps,r)
pad=lambda a,Mi:np.pad(a,((0,0),(M-Mi,M-Mi),(0,0)))
def residual(f):
    z=np.load(f);k=int(z['k']);kap=float(z['kap']);x=widen(z['c'],(z['c'].shape[0]-1)//2);phi=np.zeros_like(x);phi[K+k]=z['phi']
    if k: phi[K-k]=np.conj(z['phi'][::-1])
    tot=np.zeros((K+1,M+1));n0=N0.shape[1];rows=np.zeros((K+1,2*M+1,n0),complex);en=0.;V=[N0.T@B[0],N0.T@B[1]]
    for s in range(0,len(rq),24):
        r=rq[s:s+24];w=W[s:s+24];ri=1/r
        ur,ut,zt,_=fields(C,cb,r);p0u,p0t=ur.copy(),ut.copy();br,bt,bz,_=C.base_fields(r);ur=ur+br;ut=ut+bt;zt=zt+bz
        du,dt_,dz,dz1=[pad(a,C1.M) for a in fields(C1,x,r)];fu,ft,fz,fz1=[pad(a,C1.M) for a in fields(C1,phi,r)]
        P=lambda a,b:gf.product(a,b,K,M,real=True);m=mv[None]
        Fr=Om*kv*du+nu*1j*m*dz*ri-P(zt,dt_)-P(dz,ut)+float(z['dOm'])*kv*p0u;Ft=Om*kv*dt_-nu*dz1+P(zt,du)+P(dz,ur)+float(z['dOm'])*kv*p0t
        er=nu*1j*m*fz*ri+kap*fu;et=-nu*fz1+kap*ft;Rr,Rt=(Fr-er)[K:],(Ft-et)[K:]
        a0,a1=V[0][:,s:s+24]*ri*w,V[1][:,s:s+24]*w                       # v = (i m f/r, -f')
        rows+=np.einsum('kmq,jq->kmj',Rr*np.conj(1j*m),a0,optimize=True)-np.einsum('kmq,jq->kmj',Rt,a1,optimize=True)
        en+=((abs(fz)**2)*w).sum()*nu+kap*((abs(fu)**2+abs(ft)**2)*w).sum()                                    # |phi|_V^2 (= nu|vorticity|^2 + kap|phi|^2, no slip)
    for kk in range(K+1):
        kp=.3*nu*(kk*Om)**2/1.05**2
        for m in range(M+1):
            G=nu*GH[m]+kp*GL[m];w_,Q=np.linalg.eigh(G);g=w_>1e-11*w_.max()
            for mm in ((M+m,M-m) if m else (M,)): t=Q[:,g].T@rows[kk,mm];tot[kk,m]+=(abs(t)**2/w_[g]).sum()*(2 if kk else 1)
    r_=np.sqrt(tot.sum()/en);print('mode k=%d #%d: |rho|_V\' / |e|_V\' = %.4f   (dOm %.1e) ; by harmonic '%(k,int(z['j']),r_,float(z['dOm']))+' '.join('%.4f'%np.sqrt(t/en) for t in tot.sum(1)[:9])+' ; |m|>176: %.4f'%np.sqrt(tot[:,177:].sum()/en),flush=True);return r_
for f in sys.argv[1:]: residual(f)
