"""907: forward certificates for ALL dangerous directions of one form.  e_i(z) = nu<grad z,grad phi_i> with phi_i the modes saved by count2d.py (all harmonics).  Solve L x_i = e_i on the disc (g1, K=13, frozen outer data), one pass.
 usage: cert_all.py TAG"""
import sys,os
os.environ['OPENBLAS_NUM_THREADS']='1'                                             # see cert.py
TAG=sys.argv[1];sys.argv=['zd.py','13','26','0'];sys.path.insert(0,'../a894')
src=open('../a894/zd.py').read();src=src[:src.index("P2=np.repeat")];exec(compile(src,'zd','exec'))
nu=.04;MZ=np.load('/tmp/w907/c2d_%s.npz'%TAG);GS=X_.GS;am_=np.abs(np.arange(-S.M,S.M+1));t0_,t1_=S.C.basis.trace_idx[:2];OD='/tmp/w907/all_%s'%TAG;os.makedirs(OD,exist_ok=True)
def rows(k,c):
    XF=S.mul(S.V,cl(k),S.mulH(S.V,cl(k),c));Y_=np.einsum('mij,mj->mi',GS[am_],XF,optimize=True);v=Y_[S.M,t0_];Y_[:,t0_]=0;Y_[S.M,t0_]=v;Y_[:,t1_]=0;return S.mulH(S.V,cl(k),Y_),XF
log('modes %d, lam '%len(MZ['lam'])+' '.join('%.2f'%l for l in MZ['lam']))
for i in range(len(MZ['lam'])):
    f=OD+'/x_%02d.npz'%i
    if os.path.exists(f): continue
    r=np.zeros(S.N,complex);ph=np.zeros((MZ['c'].shape[1],2*S.M+1,S.n),complex);t=time.time()
    for k in range(ph.shape[0]): a,ph[k]=rows(k,MZ['c'][i,k]);r[S.sl(k)]=nu*a
    r[S.sl(0)]=r[S.sl(0)].real;d=np.concatenate([X_.Pinv(r),[0.]]);h0=nr(d);s,x=run(M(d),D,F,True);y,p=X_.J(x[:-1],x[-1].real);h1=nr(np.concatenate([X_.Pinv(r-y),[-p]]));cc=S.coef(x[:-1]);assert np.isfinite(cc).all() and h1<.05*h0,(h0,h1)
    np.savez(f+'.t.npz',c=cc,dOm=x[-1].real,phi=ph);os.replace(f+'.t.npz',f);log('x_%02d lam %.2f  |x|_H2 %.2e dOm %.1e  residual %.1e -> %.1e (%.0fs)'%(i,MZ['lam'][i],nr(x),x[-1].real,h0,h1,time.time()-t))
log('ALLDONE')
