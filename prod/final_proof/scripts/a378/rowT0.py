"""877: exact rows of the reduced per-k block J0_k (k=1) by real adjoints: phi(c) = h^H c on symmetric inputs."""
import os,sys,time; os.environ.update(GAL_R='48',GAL_RE='50',GAL_BC_M0='DTN'); sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a378'); sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/gal')
from galred import *
import numpy as np,scipy.sparse as sp,gal_jac as GJ,gal_fourier as gf,jt
S='6,10,176,10,G8:2:24:3,Z8.0:96';x=np.load('/tmp/R48M176d/orbit.npz')['x']
R=Reduced(S,r_d=8.0,M_in=96,n=40,s=1.2,m0=16,log=lambda m:None);C=R.C;K,M,n=R.K,R.M,R.n;nm=2*M+1;KK=1
c,Om=gc.unpack_x(x,S);c0=np.zeros_like(c);c0[K]=c[K];x0=gc.pack_x(c0,Om,S)
zl=C.zone;par=zl.parity
mu=GJ.pack_adjoint(gf.unpack(np.ones(zl._rowmask.shape),K,M,par),par).reshape(zl._rowmask.shape)
def _adj(Gset):
    G=np.zeros((2*K+1,nm,n),complex)
    for k_,ww in Gset.items(): G[K+k_]=ww.reshape(nm,n)
    xb=np.zeros(len(x));xb[:-1]=GJ.pack_adjoint(G,par)[zl._rowmask]
    g=jt.jacT(x0,xb,S)
    P=np.zeros(zl._rowmask.shape);P[zl._rowmask]=g[:-1]
    return gf.P_S(gf.make_real(gf.unpack(P/mu,K,M,par)),par)
def h_multi(w,KS=(0,1,2)):
    Gh=_adj({k_:w for k_ in KS})
    H={k_:(Gh[K+k_]+np.conj(Gh[K-k_][::-1])).reshape(-1) for k_ in KS if k_>0}
    if 0 in KS:      # k=0: the adjoint only sees the real functional Re(w^H out_0); imaginary part from a second adjoint with i*w
        Gi=_adj({0:1j*w});H[0]=(Gh[K]-1j*Gi[K]).reshape(-1)
    return H
def h_of(w):
    G=np.zeros((2*K+1,nm,n),complex);G[K+KK]=w.reshape(nm,n)
    xb=np.zeros(len(x));xb[:-1]=GJ.pack_adjoint(G,par)[zl._rowmask]
    g=jt.jacT(x0,xb,S)
    P=np.zeros(zl._rowmask.shape);P[zl._rowmask]=g[:-1]
    Gh=gf.unpack(P/mu,K,M,par);Gh=gf.P_S(gf.make_real(Gh),par)
    return (Gh[K+KK]+np.conj(Gh[K-KK][::-1])).reshape(-1)
if os.environ.get('TESTMULTI')=='1':
    rng=np.random.default_rng(0);xr=rng.standard_normal(len(x));xr[-1]=0;cs,_=gc.unpack_x(xr,S);xs=gc.pack_x(cs,0.0,S);cs,_=gc.unpack_x(xs,S)
    out,_=gc.unpack_x(GJ.jac_action(x0,xs,S),S)
    w=np.zeros(nm*n,complex);w[rng.integers(nm*n)]=1.0;w[rng.integers(nm*n)]+=1j;H=h_multi(w)
    for k_ in (0,1,2): print(k_,'forward',np.vdot(w,out[K+k_].reshape(-1)),'adjoint',np.vdot(H[k_],cs[K+k_].reshape(-1)),flush=True)
if __name__=='__main__' and os.environ.get('ROWS')!='1' and os.environ.get('TESTMULTI')!='1':
    rng=np.random.default_rng(0);xr=rng.standard_normal(len(x));xr[-1]=0;cr,_=gc.unpack_x(xr,S)
    cs=np.zeros_like(cr);cs[K+KK]=cr[K+KK];cs[K-KK]=cr[K-KK];xs=gc.pack_x(cs,0.0,S);cs,_=gc.unpack_x(xs,S)
    out,_=gc.unpack_x(GJ.jac_action(x0,xs,S),S)
    for trial in range(2):
        w=np.zeros(nm*n,complex);w[rng.integers(nm*n)]=1.0 if trial==0 else 0;w[rng.integers(nm*n)]+=1j
        ph_f=np.vdot(w,out[K+KK].reshape(-1));h=h_of(w);ph_a=np.vdot(h,cs[K+KK].reshape(-1))
        print('forward %.10e%+.10ej  adjoint %.10e%+.10ej'%(ph_f.real,ph_f.imag,ph_a.real,ph_a.imag),flush=True)

def main_rows():
    rows,cols,vals=[],[],[];off=0
    for j,Wj in enumerate(R.W):
        mi,ci=np.nonzero(np.abs(Wj)>0);rows.append(mi*n+j);cols.append(off+ci);vals.append(Wj[mi,ci]);off+=Wj.shape[1]
    Wm=sp.csr_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(nm*n,off)).tocsc()
    ci_=np.concatenate([np.full(Wj.shape[1],bool(b_)) for Wj,b_ in zip(R.W,R.isband)]);ii,oo=np.nonzero(ci_)[0],np.nonzero(~ci_)[0]
    ri=np.asarray(abs(Wm[:,ii].tocsc()).argmax(0)).ravel();Wo=Wm[:,oo].tocsc();Wi=Wm[:,ii].tocsc()
    cdof=np.concatenate([np.full(Wj.shape[1],jj) for jj,Wj in enumerate(R.W)]);odof=cdof[oo]
    PD=np.nonzero(np.any(C.pa!=0,0)|np.any(C.pb!=0,0))[0];print('pressure dofs',PD,flush=True)
    tin=np.nonzero(np.isin(ri%n,PD))[0];tout=np.nonzero(np.isin(odof,PD))[0];print('inner rows',len(tin),'outer rows',len(tout),flush=True)
    jobs=[('i',t) for t in tin]+[('o',t) for t in tout];PART,NPART=int(os.environ.get('PART',0)),int(os.environ.get('NPART',1))
    res={'i':{},'o':{}};t0=time.time()
    for q,(typ,t) in enumerate(jobs):
        if q%NPART!=PART: continue
        if typ=='i': w=np.zeros(nm*n,complex);w[ri[t]]=1.0
        else: w=Wo[:,t].toarray().ravel()
        H=h_multi(w,KS=(0,));res[typ][int(t)]={0:(Wi.T@np.conj(H[0]),Wo.T@np.conj(H[0]))}
        if len(res['i'])+len(res['o'])==20: print('20 rows %.0fs'%(time.time()-t0),flush=True)
    import pickle;pickle.dump(res,open('/tmp/gam/probe/prows0_p%d.pkl'%PART,'wb'));print('done',flush=True)
if os.environ.get('ROWS')=='1': main_rows()
