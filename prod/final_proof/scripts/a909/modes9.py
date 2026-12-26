"""909: the negative directions of the form Q of form.py as explicit fields (quintic splines in ln r and the wake-adapted angle, harmonics |k| <= K coupled, net swirl included).
 Block elimination of Q from the cylinder outwards (inertia = number of negative directions in the spline space, a LOWER bound for the true number), then Lanczos for Q^{-1} V, V = nu |grad z|^2:
 the negative eigenvalues lam of Q z = lam V z are the isolated part of the spectrum of Q^{-1} V below 0.
 usage: modes9.py K nxi hs RM TAG NSTEP          env g6 + ORB BASE, parameters of form.py       output /tmp/w909/modes_TAG.npz"""
import os,sys,time;HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE)
import numpy as np,scipy.linalg as sl
import form
from form import *
import osg2
from osg2 import Outer,PD,NQ
from scipy.linalg.blas import dsbmv
LM=float(os.environ.get('LMAX','1e-9'));log=lambda *a:print(*a,flush=True);K,nxi,hs,RM,TAG,NST=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]),sys.argv[5],int(sys.argv[6])
def knots():
    X=[1,1.5,2.5,4,10,20,48,100,200,400,600];Hh=[.09,.1,.18,.3,.5,.7,.9,1.1,1.6,2.8,4.];r=[1.]
    while r[-1]<RM: r.append(r[-1]+hs*(np.interp(r[-1],X,Hh) if r[-1]<420 else .12*r[-1]))
    r=np.array(r);r[-1]=RM;return r
rk=knots();ne=len(rk)-1;G=Outer(rk,[ne]*(K+1),nxi=nxi,c0=2.8,Om=1.,log=log);nx=G.nx;H=2*K+1;nb=nx*H;m=Modes(K+int(os.environ.get("KEX","4")));hk=m.k[:H];_,_,tx_,txx_,tr_,trx_,trr_=G.geo(G.rho,G.xi);NL=G.NR
assert m.N>=H
def element(e):
    """element matrices of one radial interval: (nxi, 36 H, 36 H), ordering (i radial, j angular, time)"""
    s=slice(e*NQ,(e+1)*NQ);r=G.r[s,0];th=G.th[s];Bf=base(r,th).reshape(7,KB+1,-1);rr=np.repeat(r,th.shape[1]);C=cform(m,rr,th.ravel(),Bf)[:,:,:H][:,:,:,:,:H];ns=th.shape[1]
    t=1/tx_[s];tr,txx,trx,trr=tr_[s],txx_[s],trx_[s],trr_[s];z=0*t;o=z+1
    A=np.array([[z,z,(-tr**2*t**3*txx+(2*tr*t*trx-trr)*t),o,-2*tr*t,tr**2*t**2],[z,z,(-t**2*trx+tr*t**3*txx),z,t,-tr*t**2],[z,z,-t**3*txx,z,z,t*t],[z,o,-tr*t,z,z,z],[z,z,t,z,z,z],[o,z,z,z,z,z]])          # (6,6,NQ,ns)
    w=G.dA[s]/G.r[s]**2*2;q=(PD+1)**2;bt=G.B[:,e];dd=((0,0),(1,0),(0,1),(2,0),(1,1),(0,2));out=np.zeros((nxi,q*H,q*H));C=C.reshape(NQ,nxi,NQ,6,H,6,H);A=A.reshape(6,6,NQ,nxi,NQ)
    for n in range(nxi):
        D=np.stack([np.einsum('qi,sj->qsij',bt[a],G.C[c,n],optimize=True) for a,c in dd],0).reshape(6,NQ*NQ,q);Bs=np.einsum('fgp,gpv->pfv',A[:,:,:,n].reshape(6,6,-1),D,optimize=True)
        c=C[:,n].reshape(NQ*NQ,6,H,6,H)*w.reshape(NQ,nxi,NQ)[:,n].reshape(-1)[:,None,None,None,None]
        Y=np.einsum('pfagb,pgv->pfabv',c,Bs,optimize=True);M_=(Bs.reshape(-1,q).T@Y.reshape(NQ*NQ*6,-1)).reshape(q,H,H,q).transpose(0,1,3,2).reshape(q*H,q*H);out[n]=M_
    return out
jm=[G.je if k%2==0 else G.jo for k in hk];CI=[]
for n in range(nxi):
    o=np.empty((PD+1,PD+1,H),int)
    for a in range(H):
        for j in range(PD+1): v=jm[a][n+j];o[:,j,a]=np.where(v>=0,np.arange(PD+1)*nb+v*H+a,-1)
    CI.append(o.ravel())
od=[a for a in range(H) if hk[a]%2==1];nc=len(od);Esw=np.zeros((nb,nc))
for q,a in enumerate(od): Esw[a::H,q]=1.
def ldl(P):
    P=.5*(P+P.T);d=1/np.sqrt(abs(np.diag(P)));lam,V=np.linalg.eigh(P*d[:,None]*d);return d[:,None]*V,lam            # P^{-1} = V lam^{-1} V^T
def factor():
    W=(PD+1)*nb;S=np.zeros((W,W));fac=[];neg=0;t0=time.time();nr=[];cf=None
    I0=[np.outer(ix>=0,ix>=0).ravel() for ix in CI];II=np.concatenate([(ix[:,None]*W+ix[None]).ravel()[g] for ix,g in zip(CI,I0)])
    for e in range(ne):
        E=element(e);S+=np.bincount(II,np.concatenate([E[n].ravel()[I0[n]] for n in range(nxi)]),W*W).reshape(W,W)
        for q in range(1 if e<ne-1 else PD+1):
            l=e+q
            S1=S
            if 2<=l<NL-2:
                V,lam=ldl(S[:nb,:nb]);neg+=int((lam<0).sum());nr.append((l,int((lam<0).sum())));Z=V.T@S[:nb,nb:];S[nb:,nb:]-=Z.T@(Z/lam[:,None]);fac.append((l,V.astype(np.float32),lam.astype(np.float32),S[:nb,nb:].astype(np.float32)))
            if l==NL-2 and nc:                                  # psi = c(t), psi_rho = 0 on the last circle (odd harmonics): coefficients of the last two lines equal to a constant
                Pc=Esw.T@(S[:nb,:nb]+S[:nb,nb:2*nb]+S[nb:2*nb,:nb]+S[nb:2*nb,nb:2*nb])@Esw;V,lam=ldl(Pc);neg+=int((lam<0).sum());cf=(V,lam)
            S[:-nb,:-nb]=S[nb:,nb:].copy();S[-nb:]=0;S[:,-nb:]=0
        if e%60==59: log('  r=%.1f negative so far %d (%.0fs)'%(rk[e+1],neg,time.time()-t0))
    return fac,cf,neg,nr
def solve(fac,cf,b):
    """coefficients X (NR, nb) of the field with Q X = b on the space {psi = psi_rho = 0 on the wall ; psi = c(t), psi_rho = 0 on the last circle}"""
    x=np.zeros((NL+PD+2,nb));b=np.concatenate([b.astype(float),np.zeros((PD+2,nb))]);y=[]
    for l,V,lam,O in fac: t=V@((V.T@b[l])/lam);y.append(t);b[l+1:l+PD+1]-=(O.T@t).reshape(PD,nb)
    if nc: V,lam=cf;x[NL-2]=x[NL-1]=Esw@(V@((V.T@(Esw.T@(b[NL-2]+b[NL-1])))/lam))
    for (l,V,lam,O),t in zip(fac[::-1],y[::-1]): x[l]=t-V@((V.T@(O@x[l+1:l+PD+1].ravel()))/lam)
    return x[:NL]
def vmatrix():
    """V = nu int (Laplace psi)^2 for even / odd harmonics (orthonormal time functions, both half planes) as sparse matrices on all coefficients, wall lines included"""
    import scipy.sparse as sp
    out=[]
    for par in ((0,1) if K else (0,)):
        j_=G.je if par==0 else G.jo;I_,J_,V_=[],[],[]
        for e in range(ne):
            s=slice(e*NQ,(e+1)*NQ);t=1/tx_[s];tr,txx,trx,trr=tr_[s],txx_[s],trx_[s],trr_[s];z=0*t;A=np.array([z,z,-t**3*txx+(-tr**2*t**3*txx+(2*tr*t*trx-trr)*t),z+1,-2*tr*t,(1+tr**2)*t**2]);w=nu*G.dA[s]/G.r[s]**4*2;bt=G.B[:,e];dd=((0,0),(1,0),(0,1),(2,0),(1,1),(0,2))
            for n in range(nxi):
                D=np.stack([np.einsum('qi,sj->qsij',bt[a],G.C[c,n],optimize=True) for a,c in dd],0).reshape(6,NQ*NQ,-1);L=np.einsum('gp,gpv->pv',A.reshape(6,NQ,nxi,NQ)[:,:,n].reshape(6,-1),D,optimize=True);M_=(L*w.reshape(NQ,nxi,NQ)[:,n].reshape(-1)[:,None]).T@L
                v=j_[n:n+PD+1];ix=((np.arange(PD+1)+e)[:,None]*nx+np.where(v>=0,v,-10**9)).ravel();ok=ix>=0;q=ix[ok];I_.append(np.repeat(q,len(q)));J_.append(np.tile(q,len(q)));V_.append(M_[np.ix_(ok,ok)].ravel())
        out.append(sp.csr_matrix((np.concatenate(V_),(np.concatenate(I_),np.concatenate(J_))),shape=(NL*nx,NL*nx)))
    return out
VM=vmatrix()
def vapply(X):
    X=X.reshape(NL,nx,H);o=np.zeros_like(X)
    for a in range(H): o[:,:,a]=(VM[hk[a]%2]@X[:,:,a].ravel()).reshape(NL,nx)
    return o.reshape(NL,nb)
if __name__=='__main__':
    t0=time.time();log('K %d nxi %d lines %d block %d unknowns %d'%(K,nxi,NL,nb,NL*nb));fac,cf,neg,nr=factor();log('spline space on r<%g, K=%d: %d NEGATIVE DIRECTIONS (at least so many exist)  (%.0fs)'%(RM,K,neg,time.time()-t0))
    if os.environ.get('COUNT'): log('RESULT EPS=%s EPSK=%s TAU=%s ETA=%g: %d  by radius %s'%(os.environ.get('EPS'),os.environ.get('EPSK'),os.environ.get('TAU'),ETA,neg,' '.join('%.0f:%d'%(np.exp(G.t[l+3]),c) for l,c in nr if c)));sys.exit()
    rng=np.random.default_rng(1);Xq=[];Vq=[];al,be=[],[];X=solve(fac,cf,vapply(rng.normal(size=(NL,nb))));VX=vapply(X);n_=np.sqrt((X*VX).sum());Xq.append((X/n_).astype(np.float32));Vq.append((VX/n_).astype(np.float32))
    for j in range(NST):
        X=solve(fac,cf,Vq[-1].astype(float));al.append(float((X*Vq[-1]).sum()))
        for _ in range(2):
            c=np.array([float((v*X).sum()) for v in Vq])
            for ci,qi in zip(c,Xq): X-=ci*qi
        VX=vapply(X);n_=np.sqrt((X*VX).sum());be.append(n_);Xq.append((X/n_).astype(np.float32));Vq.append((VX/n_).astype(np.float32))
        if j%25==24 or j==NST-1:
            th,Z=sl.eigh_tridiagonal(al,be[:-1]);res=abs(be[-1]*Z[-1]);I=[i for i in range(len(th)) if (th[i]<0 or th[i]>1/LM) and res[i]<.05*abs(th[i])];log(('step %d: %d converged eigenvalues below LMAX: '%(j+1,len(I))+' '.join('%.3g(%.0e)'%(1/th[i],res[i]/abs(th[i])) for i in sorted(I,key=lambda i:1/th[i]))+' (%.0fs)'%(time.time()-t0))[-1500:])
            nn=sum(th[i]<0 for i in I)
            if nn>=neg and max(res[i]/abs(th[i]) for i in range(len(th)) if th[i]<0 or th[i]>1/LM)<1e-4: break
    I=sorted(I,key=lambda i:1/th[i]);lam=np.array([1/th[i] for i in I]);F=np.array([sum(Z[j,i]*Xq[j].astype(float) for j in range(len(al))) for i in I]).reshape(len(I),NL,nx,H);gr=np.array([G.t[i+1:i+PD+1].mean() for i in range(NL)]);cen=[];mk=[]
    for f in F: e=f*vapply(f).reshape(f.shape);cen.append(float((e.sum((1,2))*np.exp(gr)).sum()/e.sum()));h=e.sum((0,1));mk.append('/'.join('%.0f'%(100*h[hk==k].sum()/h.sum()) for k in range(K+1)))
    log('lam '+' '.join('%.3f'%v for v in lam));log('centre of energy r '+' '.join('%.0f'%v for v in cen));log('energy by harmonic (%) '+'  '.join(mk));np.savez('/tmp/w909/modes_%s.npz'%TAG,lam=lam,c=F.astype(np.float32),rk=rk,nxi=nxi,PD=PD,KH=K,c0=2.8,Om=Om)
