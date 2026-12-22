# 891: Stokes Gram S_m=<A y_i,A y_j> (the pairing gal uses). X=H2: G2=G_H1+S ; Y=L2 dual to S.
import copy,scipy.linalg as sla
def lg(t): open('/tmp/gam/E6.log','a').write(t+'\n')
C=R.C;rq,wq=np.asarray(C.rq),np.asarray(C.wq);M_=R.M;n_=R.n
Sm={m:np.zeros((n_,n_)) for m in range(M_+1)}
for a in range(0,len(rq),16):
    r=rq[a:a+16];W=2*np.pi*wq[a:a+16]*r;Ar,At=C.test_fields(r)
    for m in range(M_+1):
        X=Ar[M_+m];Z=At[M_+m];Sm[m]+=((X.conj()*W[:,None]).T@X+(Z.conj()*W[:,None]).T@Z).real
def mk(Gd):
    H=copy.copy(HG);H.G={}
    for m in range(M_+1):
        G=.5*(Gd[m]+Gd[m].T);G=G+1e-14*np.trace(G)/n_*np.eye(n_);H.G[m]=(G,sla.cho_factor(G))
    return H
HS=mk(Sm);H2=mk({m:Sm[m]+HG.G[m][0] for m in Sm})
ct,_=gc.unpack_x(x,S);kk=np.arange(-K,K+1)[:,None,None];tx=R.red(gc.pack_x(1j*kk*ct,0.0,S))
HS.wO2=1.0;H2.wO2=1.0;wo=tx@H2.G_red(tx);H2.wO2=wo;lg('tangent H1^2 %.3f H2^2 %.3f'%(tx@HG.G_red(tx),wo))
ti=set(int(t) for t in np.asarray(C.basis.trace_idx));maskI=np.ones(R.N)
for Qk,J,I in R.groups:
    for q,j in enumerate(np.atleast_1d(J)):
        if int(j) in ti: maskI[I[:,q]]=0
maskI[-1]=0;lg('trace dofs masked %d'%int((maskI==0).sum()))
for k_ in KS:   # pairing check: uJu/uSu should be ~nu=0.04 once interior-only
    t=rk(np.random.default_rng(100+k_).standard_normal(R.N)*maskI,(k_,));lg('PAIR k=%d uJu/uSu=%.5f'%(k_,(t@DF(t))/(t@HS.G_red(t))))
