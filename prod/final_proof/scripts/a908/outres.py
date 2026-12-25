"""908: residual of an outer solution against a test space refined (a) in r, (b) in the angular variable, in the dual norm |z|^2 = eta nu|om_z|^2 + C0 |z_k|^2 (k!=0), test fields vanishing at r=48.
 usage: outres.py TAG"""
import sys;sys.path.insert(0,'.')
from osg import *
from gext import load
from scipy.linalg import solve_banded,cholesky_banded,cho_solve_banded
ETA,C0=.3,.002
def Tmat(tc,tf):
    nc,nf=len(tc)-PD-1,len(tf)-PD-1;gr=np.array([tf[i+1:i+PD+1].mean() for i in range(nf)]);gr[-1]-=1e-13*abs(gr[-1]);A=BSpline.design_matrix(gr,tf,PD).toarray();Bc=BSpline.design_matrix(gr,tc,PD).toarray();ab=np.zeros((2*PD+1,nf))
    for d in range(-PD,PD+1): v=np.diagonal(A,d);ab[PD-d,max(d,0):max(d,0)+len(v)]=v
    return solve_banded((PD,PD),ab,Bc)
def refine(G,c,which):
    kn=np.log(G.rk);k2=np.sort(np.r_[kn,(kn[1:]+kn[:-1])/2]) if which=='r' else kn;f=2 if which=='r' else 1;H=Outer(np.exp(k2),[f*e for e in G.nend],nxi=G.nxi*(1 if which=='r' else 2),c0=G.c0,Om=G.Om,log=G.log)
    H.t=np.r_[[k2[0]]*PD,k2,[k2[-1]]*PD];Tr=Tmat(G.t,H.t);Tx=Tmat(G.tx,H.tx);o=np.zeros(H.N,complex)
    for k in range(G.K+1): F=Tr@G.full(k,G.get(c,k))@Tx.T;o[H.off[k]:H.off[k+1]]=H.fullT(k,F).ravel() if False else reduce_(H,k,F).ravel()
    return H,o
def reduce_(H,k,F):
    j=H.je if k%2==0 else H.jo;n=H.nr[k];c=np.zeros((n,H.nx),complex)
    for a in range(H.NX):
        if j[a]>=0: c[:,j[a]]=F[:n,a]
    return c
def dual(G,r,log=print,eta=ETA,c0=C0,first=2):
    """dual norm by harmonic of the functional with rows r (dofs of radial index >= first)"""
    U=(G.U,G.V,G.W);z=np.zeros((1,)+G.U.shape[1:],complex);G.U=G.V=G.W=z;hb=hasattr(G,'base');b=G.__dict__.pop('base',None);out=[];dens=[]
    par=mats(G);G.U,G.V,G.W=U
    if hb: G.base=b
    for k in range(G.K+1):
        K_,M_=par[k%2];kl=G.kl;n=G.dim[k];a=first*G.nx;ab=(eta*K_+(c0 if k else 0)*M_)[kl:,a:n].copy()
        for d in range(1,kl+1): ab[d,n-a-d:]=0
        L=cholesky_banded(ab,lower=True,overwrite_ab=True,check_finite=False);v=r[G.off[k]+a:G.off[k+1]];x=cho_solve_banded((L,True),v,check_finite=False);e=(v.conj()*x).real*(2 if k else 1);out.append(2*e.sum());e=e.reshape(-1,G.nx).sum(1)*2;rl=np.exp(np.array([G.t[i+1:i+PD+1].mean() for i in range(first,first+len(e))]));dens.append([e[(rl>=p)&(rl<q)].sum() for p,q in zip(ED,ED[1:])])
    return np.array(out),np.array(dens)
ED=[48,52,60,80,110,150,200,300,500,1000,1e4,1e6]
def mats(G):
    """banded matrices nu int om om_chi and int u v (no flow) for both parity classes; same assembly as Outer.factor"""
    kl=PD*G.nx+PD;G.kl=kl;par={};nxi=G.nxi
    for pr in (0,1):
        ks=[k for k in range(G.K+1) if k%2==pr]
        if not ks: continue
        NE=G.ne if pr==0 else max(G.nend[k] for k in ks);jm=G.je if pr==0 else G.jo;n=G.NR*G.nx;K_=np.zeros((2*kl+1,n));M_=np.zeros((2*kl+1,n));CH=24
        for e0 in range(0,NE,CH):
            e1=min(NE,e0+CH);m=e1-e0;sl_=slice(e0*NQ,e1*NQ);sh=lambda a:a[sl_].reshape(m,NQ,nxi,NQ).transpose(0,2,1,3);B=G.B[:,e0:e1];T=lambda a,b:np.einsum('mqi,nsj->mnqsij',B[a],G.C[b],optimize=True)
            Tx=T(0,1);f=lambda g:sh(g)[...,None,None];ur=f(G.a1)*Tx;ut=f(G.a0)*T(1,0)+f(G.a2)*Tx;om=f(G.w1)*T(2,0)+f(G.w2)*T(1,1)+f(G.w3)*T(0,2)+f(G.w4)*Tx;q=(PD+1)**2;R=lambda a:a.reshape(m*nxi,NQ*NQ,q);ur,ut,om=R(ur),R(ut),R(om);dA=sh(G.dA).reshape(m*nxi,NQ*NQ,1);Tt=lambda a:a.transpose(0,2,1)
            Ke=nu*(Tt(om)@(dA*om));Me=Tt(ur)@(dA*ur)+Tt(ut)@(dA*ut);E,J,i,j=np.meshgrid(np.arange(e0,e1),np.arange(nxi),np.arange(PD+1),np.arange(PD+1),indexing='ij');gi=(E+i);gj=jm[J+j];gi_=np.where(gi==G.NR-1,G.NR-2,gi) if pr==0 else gi;g=np.where(gj>=0,gi_*G.nx+gj,-1).reshape(m*nxi,q);ro=np.repeat(g[:,:,None],q,2);co=np.repeat(g[:,None,:],q,1);ok=(ro>=0)&(co>=0);ix=((kl+ro-co)*n+co)[ok];K_+=np.bincount(ix,Ke[ok],(2*kl+1)*n).reshape(2*kl+1,n);M_+=np.bincount(ix,Me[ok],(2*kl+1)*n).reshape(2*kl+1,n)
        par[pr]=(K_,M_)
    return par
if __name__=='__main__':
    log=lambda *a:print(*a,flush=True);G,c=load(sys.argv[1],log);tot=0
    for w in 'rx':
        t0=time.time();H,cf=refine(G,c,w);z=[np.zeros(H.nx)]*(H.K+1);r=H.residual(cf,z,[np.zeros(H.ns)]*(H.K+1));o,d=dual(H,r);tot+=o.sum();log('refined in %s: dual norm %.2e ; by harmonic '%(w,o.sum()**.5)+' '.join('%d:%.1e'%(k,v**.5) for k,v in enumerate(o))+'  (%.0fs)'%(time.time()-t0))
        log('   by r, edges '+' '.join('%g'%e for e in ED));[log('   k %d '%k+' '.join('%.1e'%max(v,0)**.5 for v in d[k])) for k in range(H.K+1)];del H
    log('estimate of the outer residual (both refinements) %.2e'%tot**.5)
