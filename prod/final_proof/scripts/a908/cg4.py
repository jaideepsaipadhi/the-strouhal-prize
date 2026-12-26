"""908: interior solves y0_i = A e_i for the global functionals e_i(z) = nu int grad phi_i : grad z  (force f_i = nu curl om_phi).  usage: cg4.py [i0 i1]   (g1 env unset)"""
import sys,os
os.environ['OPENBLAS_NUM_THREADS']='1';AR=[int(v) for v in sys.argv[1:3]];sys.argv=['zd.py','13','26','0'];sys.path.insert(0,'../a894')
src=open('../a894/zd.py').read();src=src[:src.index("P2=np.repeat")];exec(compile(src,'zd','exec'))
sys.path.insert(0,'.');from gmode import Modes
Md=Modes(os.environ.get('MODES','glob35'));C1=S.C;M1=S.M;ti=C1.basis.trace_idx;rq,wq=np.asarray(C1.rq),np.asarray(C1.wq);nu_=.04;mm=np.arange(-M1,M1+1)[:,None];OD='/tmp/w908/gc';os.makedirs(OD,exist_ok=True);log('global modes %d'%Md.n)
for i in range(*(AR if AR else (0,Md.n))):
    f=OD+'/y0_%02d.npz'%i
    if os.path.exists(f): continue
    t=time.time();q=np.zeros(S.N,complex)
    for k in range(Md.KH+1):
        w,dw=Md.fourier(i,k,rq,M1);Fr=nu_*1j*mm*w/rq;Ft=-nu_*dw;R_=np.zeros((2*M1+1,C1.n),complex)
        for a in range(0,len(rq),16): Ar,At=C1.test_fields(rq[a:a+16]);ww=2*np.pi*rq[a:a+16]*wq[a:a+16];R_+=np.einsum('mrj,mr->mj',Ar.conj(),Fr[:,a:a+16]*ww)+np.einsum('mrj,mr->mj',At.conj(),Ft[:,a:a+16]*ww)
        v=R_[M1,ti[0]];R_[:,ti[0]]=0;R_[M1,ti[0]]=v;R_[:,ti[1]]=0;q[S.sl(k)]=S.mulH(S.V,cl(k),R_)
    q[S.sl(0)]=q[S.sl(0)].real;d=np.concatenate([X_.Pinv(q),[0.]]);h0=nr(d);s,x=run(M(d),D,F,True);y,p=X_.J(x[:-1],x[-1].real);h1=nr(np.concatenate([X_.Pinv(q-y),[-p]]))/h0;cc=S.coef(x[:-1]);assert np.isfinite(cc).all() and h1<.05,h1
    np.savez(f+'.t.npz',c=cc.astype(np.complex64),dOm=x[-1].real);os.replace(f+'.t.npz',f);log('y0_%02d lam %.2f |x| %.2e dOm %.2e residual %.1e (%.0fs)'%(i,Md.lam[i],nr(x),x[-1].real,h1,time.time()-t))
log('ALLDONE')
