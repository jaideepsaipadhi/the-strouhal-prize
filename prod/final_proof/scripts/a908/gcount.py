"""908: condition (A) on the complete test space:  number of negative directions of   Q + sum_i beta_i e_i(z)^2 - eta nu|grad z|^2 ,  all harmonics |k|<=KH coupled, net swirl included, with the functionals of the
 stored modes.  One elimination from the cylinder outwards that carries the functionals and the swirl unknowns as a border; nothing is stored.
 usage: gcount.py KH nxi hs eta      env as gform.py ; MODES (default glob30), BET = threshold used for beta_i = BET - lam_i (default .3)"""
import sys;exec(open('gform.py').read().split("if __name__=='__main__':")[0])
from gmode import Modes
NOF=os.environ.get('MODES')=='none';Md=Modes('glob30' if NOF else os.environ.get('MODES','glob35'));Md.n=0 if NOF else Md.n;Md.lam=Md.lam[:Md.n];bet=(float(os.environ.get('BET','.3'))-Md.lam)*float(os.environ.get('BETF','1'));nf=Md.n;od=[a for a in range(H) if hk[a]%2==1];nc=len(od);nd=nc+nf;E=np.zeros((nb,nc))
for q,a in enumerate(od): E[a::H,q]=1.
U=np.zeros((G.NR+PD+1,nx,H,nf));R=G.r[:,0]
for i in range(nf):
    for k in range(min(KH,Md.KH)+1):
        w=G.adj(k,0*G.dA,0*G.dA,nu*Md.om(i,k,R,xi=G.xi)*G.dA*2)
        if k==0: U[:G.NR,:,0,i]=w.real
        else: U[:G.NR,:,2*k-1,i]=2**.5*w.real;U[:G.NR,:,2*k,i]=-2**.5*w.imag

if os.environ.get('LAYSPEC'):
    # "index:tag:number:RK;..."  -- the stored mode vanishes for r > RK with a jump in the second derivative there, so that Q(z,.) = lam V(z,.) + (layer at r=RK).  Adding layer/(lam-eta0) turns the functional into
    # Q(z,.)-eta0 V(z,.) up to a factor; by Sylvester's law one such functional removes exactly one negative direction, whatever the tail beyond RK looks like
    eta0=float(os.environ.get('ETA0','.3'))
    for sp in os.environ['LAYSPEC'].split(';'):
        ii,tg,jj,RK=sp.split(':');ii,jj,RK=int(ii),int(jj),float(RK);from gmode import Modes1
        z0=Modes1(tg);la=z0.lam[jj];e4=int(np.where(abs(rk-RK)<1e-9*RK)[0][0]);assert np.allclose(z0.rk[-12:],rk[e4-11:e4+1]);LAY=np.zeros((G.NR+PD+1)*nb);ES=element(e4-PD,e4);eta=eta+1.;EV=ES-element(e4-PD,e4);eta=eta-1.
        for q,e in enumerate(range(e4-PD,e4)):
            x=np.linspace(np.log(rk[e]),np.log(rk[e+1]),PD+3)[1:-1];Bn=BSpline.design_matrix(x,G.t,PD).toarray()[:,e:e+PD+1];Bo=BSpline.design_matrix(x,z0.t,PD).toarray();c=np.einsum('ab,bvh->avh',np.linalg.lstsq(Bn,Bo,rcond=None)[0],z0.c[jj].astype(float));c=np.concatenate([c,np.zeros(c.shape[:2]+(H-c.shape[2],))],2).reshape(-1)
            for n,ix in enumerate(CI): ok=ix>=0;v=np.zeros(len(ix));v[ok]=c[ix[ok]];y=ES[q,n]@v+(eta-la)*(EV[q,n]@v);np.add.at(LAY,ix[ok]+e*nb,y[ok])
            if MEAN: Mb=meanblock(e);LAY[e*nb:e*nb+len(c)]+=.5*(Mb+Mb.T)@c
        LAY=LAY.reshape(G.NR+PD+1,nx,H);keep=np.zeros(G.NR+PD+1,bool);keep[e4:e4+PD]=True;inn=np.linalg.norm(LAY[e4-1]);LAY[~keep]=0;log('layer of functional %d at r=%g: |layer|/|e| %.1e (coefficient norms); the first interior line, incomplete sum: %.1e'%(ii,RK,np.linalg.norm(LAY)/abs(la-eta0)/np.linalg.norm(U[...,ii]),inn));U[...,ii]+=LAY/(la-eta0)
U=U.reshape(G.NR+PD+1,nb,nf);log('functionals %d (%.0fs)'%(nf,time.time()-t0));Cc=np.zeros((nd,nd));Cc[:nc,nc:]=E.T@(U[0]+U[1]);Cc[nc:,:nc]=Cc[:nc,nc:].T;Cc[nc:,nc:]=-np.diag(1/bet);U[:2]=0;U[G.NR-2:]=0
W=(PD+1)*nb;S=np.zeros((W,W));Bl=np.zeros((W,nd))
for q in range(PD+1): Bl[q*nb:(q+1)*nb,nc:]=U[q]
neg=[];pos=[];mn=[];t0=time.time();CHK=int(os.environ.get('CHK','4'));NL=G.NR
for e0 in range(0,ne,CHK):
    e1=min(ne,e0+CHK);Ee=element(e0,e1)
    for e in range(e0,e1):
        for n,ix in enumerate(CI): ok=np.where(ix>=0)[0];S[np.ix_(ix[ok],ix[ok])]+=Ee[e-e0,n][np.ix_(ok,ok)] if len(np.unique(ix[ok]))==len(ok) else 0
        for n,ix in enumerate(CI):
            ok=np.where(ix>=0)[0]
            if len(np.unique(ix[ok]))!=len(ok): np.add.at(S,(ix[ok][:,None],ix[ok][None]),Ee[e-e0,n][np.ix_(ok,ok)])
        if MEAN: Mb=meanblock(e);S+=.5*(Mb+Mb.T)
        for q in range(1 if e<ne-1 else PD+1):
            l=e+q
            if l<2:
                for p in range(PD+1):
                    blk=S[:nb,p*nb:(p+1)*nb]
                    if p==0: Cc[:nc,:nc]+=E.T@(.5*(blk+blk.T))@E
                    elif l+p<2: v=E.T@blk@E;Cc[:nc,:nc]+=v+v.T
                    else: Bl[p*nb:(p+1)*nb,:nc]+=blk.T@E
            elif l<NL-2:
                P=.5*(S[:nb,:nb]+S[:nb,:nb].T);d=1/np.sqrt(abs(np.diag(P)));lam,V=np.linalg.eigh(P*d[:,None]*d);neg.append(int((lam<0).sum()));mn.append(abs(lam).min());pos.append(l);Z=V.T@(np.c_[S[:nb,nb:],Bl[:nb]]*d[:,None]);Y=Z/lam[:,None];n1=W-nb;S[nb:,nb:]-=Z[:,:n1].T@Y[:,:n1];Bl[nb:]-=Z[:,:n1].T@Y[:,n1:];Cc-=Z[:,n1:].T@Y[:,n1:]
            S[:-nb,:-nb]=S[nb:,nb:].copy();S[-nb:]=0;S[:,-nb:]=0;Bl[:-nb]=Bl[nb:].copy();Bl[-nb:]=0
            if l+PD+1<len(U): Bl[-nb:,nc:]=U[l+PD+1]
    if e0%80==0: log('  r=%.1f  negative pivots so far %d  (%.0fs)'%(rk[e1],sum(neg),time.time()-t0))
w=np.linalg.eigvalsh(.5*(Cc+Cc.T));tot=sum(neg)+int((w<0).sum())-nf
log('KH %d nxi %d hs %g RM %g eta %g MEAN %d: pivots negative %d, border negative %d of %d (%d functionals) ; LEFT-OVER NEGATIVE DIRECTIONS %d ; smallest scaled pivot %.3f ; border eigenvalues next to 0: %s  (%.0fs)'%(KH,nxi,hs,RM,eta,MEAN,sum(neg),(w<0).sum(),nd,nf,tot,min(mn),' '.join('%.2g'%v for v in w[np.argsort(abs(w))[:4]]),time.time()-t0))
