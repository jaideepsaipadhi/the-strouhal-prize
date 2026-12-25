"""908: residual of a fine outer solution (osg2/base2) against test spaces refined (a) in r, (b) in angle; dual norm |z|^2 = eta nu|om_z|^2 + C0|z_k|^2 (k!=0), test fields vanishing (with gradient) at r=48 and at their far end.
 usage: outres2.py TAG [r|x|rx]"""
import sys;sys.path.insert(0,'.')
from osg2 import *
from base2 import load2,colloc
from scipy.linalg import solve_banded,cholesky_banded,cho_solve_banded
ETA,C0=.3,.002;ED=[48,50,54,60,80,110,150,200,300,500,1000,1e4,1e6]
def lowmats(G,pr,ks):
    """lower bands of nu int om om and int u.u"""
    kl=PD*G.nx+PD;nxi=G.nxi;NE=G.nend[pr];jm=G.je if pr%2==0 else G.jo;n=G.NRk[pr]*G.nx;K_=np.zeros((kl+1,n));M_=np.zeros((kl+1,n));CH=12
    for e0 in range(0,NE,CH):
        e1=min(NE,e0+CH);m=e1-e0;sl_=slice(e0*NQ,e1*NQ);sh=lambda a:a[sl_].reshape(m,NQ,nxi,NQ).transpose(0,2,1,3);B=G.Bk[pr][:,e0:e1];T=lambda a,b:np.einsum('mqi,nsj->mnqsij',B[a],G.C[b],optimize=True)
        Tx=T(0,1);f=lambda g:sh(g)[...,None,None];ur=f(G.a1)*Tx;ut=f(G.a0)*T(1,0)+f(G.a2)*Tx;om=f(G.w1)*T(2,0)+f(G.w2)*T(1,1)+f(G.w3)*T(0,2)+f(G.w4)*Tx;q=(PD+1)**2;R=lambda a:a.reshape(m*nxi,NQ*NQ,q);ur,ut,om=R(ur),R(ut),R(om);dA=sh(G.dA).reshape(m*nxi,NQ*NQ,1);Tt=lambda a:a.transpose(0,2,1)
        Ke=nu*(Tt(om)@(dA*om));Me=Tt(ur)@(dA*ur)+Tt(ut)@(dA*ut);E,J,i,j=np.meshgrid(np.arange(e0,e1),np.arange(nxi),np.arange(PD+1),np.arange(PD+1),indexing='ij');gi=E+i;gj=jm[J+j];gi_=gi;g=np.where(gj>=0,gi_*G.nx+gj,-1).reshape(m*nxi,q);ro=np.repeat(g[:,:,None],q,2);co=np.repeat(g[:,None,:],q,1);ok=(ro>=0)&(co>=0)&(ro>=co);c0=e0*G.nx;c1=min(n,(e1+PD+1)*G.nx);nc=c1-c0;ix=((ro-co)*nc+co-c0)[ok]
        K_[:,c0:c1]+=np.bincount(ix,Ke[ok],(kl+1)*nc).reshape(kl+1,nc);M_[:,c0:c1]+=np.bincount(ix,Me[ok],(kl+1)*nc).reshape(kl+1,nc)
    return kl,K_,M_
def dual(G,r,first=2,eta=ETA,cc=C0,ret=False,last0=4):
    out={};dens={};X={}
    for pr in range(G.K+1):
        ks=[pr];kl,K_,M_=lowmats(G,pr,ks)
        for k in ks:
            n=(G.NRk[k]-(last0 if k==0 else 2))*G.nx;a=first*G.nx;ab=(eta*K_+(cc if k else 0)*M_)[:,a:n]
            for d in range(1,kl+1): ab[d,n-a-d:]=0
            ab[0]+=1e-13*ab[0].max()*0;L=cholesky_banded(ab,lower=True,overwrite_ab=True,check_finite=False);v=r[G.off[k]+a:G.off[k]+n];x=cho_solve_banded((L,True),v,check_finite=False);e=(v.conj()*x).real*(2 if k else 1);out[k]=2*e.sum();e=e.reshape(-1,G.nx).sum(1)*2;rl=np.exp(np.array([G.t[i+1:i+PD+1].mean() for i in range(first,first+len(e))]));dens[k]=[e[(rl>=p)&(rl<q)].sum() for p,q in zip(ED,ED[1:])];X[k]=x;del ab,L
        del K_,M_
    return (out,dens,X) if ret else (out,dens)
def Tmat(tc,tf):
    gr,ab=colloc(tf);Bc=BSpline.design_matrix(np.clip(gr,tf[0],tf[-1]-1e-12*abs(tf[-1])),tc,PD).toarray();return solve_banded((PD,PD),ab,Bc)
def refine(G,c,w,log=print):
    kn=np.log(G.rk);k2=np.sort(np.r_[kn,(kn[1:]+kn[:-1])/2]) if w=='r' else kn;f=2 if w=='r' else 1;H=Outer(np.exp(k2),[f*e for e in G.nend],nxi=G.nxi*(1 if w=='r' else 2),c0=G.c0,Om=G.Om,log=log);Tx=Tmat(G.tx,H.tx);o=np.zeros(H.N,complex)
    for k in range(G.K+1):
        F=Tmat(G.tk[k],H.tk[k])@G.full(k,G.get(c,k))@Tx.T;j=H.je if k%2==0 else H.jo;n=H.nr[k];q=np.zeros((n,H.nx),complex)
        for a in range(H.NX):
            if j[a]>=0: q[:,j[a]]=F[:n,a]
        o[H.off[k]:H.off[k+1]]=q.ravel()
    return H,o
if __name__=='__main__':
    log=lambda *a:print(*a,flush=True);G,c=load2(sys.argv[1]);tot=0
    for w in (sys.argv[2] if len(sys.argv)>2 else 'rx'):
        t0=time.time();H,cf=(G,c) if w=='s' else refine(G,c,w);r=H.residual(cf,[np.zeros(H.nx)]*(H.K+1),[np.zeros(H.ns)]*(H.K+1));H.U=H.V=H.W=None;o,d=dual(H,r);s=sum(o.values());tot+=s;log('refined in %s: dual norm %.2e ; by harmonic '%(w,s**.5)+' '.join('%d:%.1e'%(k,o[k]**.5) for k in sorted(o))+'  (%.0fs)'%(time.time()-t0))
        log('   by r, edges '+' '.join('%g'%e for e in ED));[log('   k %d '%k+' '.join('%.0e'%max(v,0)**.5 for v in d[k])) for k in range(H.K+1)];del H,r
    log('estimate of the outer residual %.2e'%tot**.5)
