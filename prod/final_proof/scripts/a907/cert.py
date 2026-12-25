"""907: forward certificates on the disc.  For an energy mode phi (harmonic k, V_k-normalised) solve  L x = e,  e(z) = nu<grad z,grad phi> + kap_k<z,phi>  (frozen outer data) with the g1 solver,
 a few steps of refinement.  usage: cert.py NREF k:j k:j ...   Saves x and the coefficients of phi to /tmp/w907/cert_k_j.npz"""
import sys,os
os.environ['OPENBLAS_NUM_THREADS']='1'            # 2 BLAS threads inside the solver's own 2-thread pool corrupt the triangular solves (907)
NREF=int(sys.argv[1]);LST=sys.argv[2:];sys.argv=['zd.py','13','26','0'];sys.path.insert(0,'../a894');_c=os.getcwd()
src=open('../a894/zd.py').read();src=src[:src.index("P2=np.repeat")];exec(compile(src,'zd','exec'))
nu,Om_=.04,float(z['Om']);EMz=np.load('/tmp/w907/emodes_g1.npz');GS=X_.GS;GL=S.gram('L2');GH=S.gram('H1')-GL;am_=np.abs(np.arange(-S.M,S.M+1));t0_,t1_=S.C.basis.trace_idx[:2]
def rows(k,c,G):
    X=S.mul(S.V,cl(k),S.mulH(S.V,cl(k),c));Y=np.einsum('mij,mj->mi',G[am_],X,optimize=True);v=Y[S.M,t0_];Y[:,t0_]=0;Y[S.M,t0_]=v;Y[:,t1_]=0;return S.mulH(S.V,cl(k),Y),X
for it in LST:
    k,j=map(int,it.split(':'));f='/tmp/w907/cert_%d_%d.npz'%(k,j)
    if os.path.exists(f): continue
    kap=.3*nu*(k*Om_)**2/1.05**2;c=EMz['c%d'%k][j];r=np.zeros(S.N,complex);a,XF=rows(k,c,GS);b,_=rows(k,c,GH);r[S.sl(k)]=nu*a+kap*b
    if k==0: r[S.sl(0)]=r[S.sl(0)].real
    x=np.zeros(N,complex);t=time.time();hist=[]
    for q in range(NREF):
        if q: y,p=X_.J(x[:-1],x[-1].real)
        else: y,p=0*r,0.
        d=np.concatenate([X_.Pinv(r-y),[-p]]);hist.append(nr(d));s,A=run(M(d),D,F,True);x=x+A
    y,p=X_.J(x[:-1],x[-1].real);hist.append(nr(np.concatenate([X_.Pinv(r-y),[-p]])));cc=S.coef(x[:-1]);assert np.isfinite(cc).all() and hist[-1]<.05*hist[0],hist
    np.savez(f,c=cc,dOm=x[-1].real,phi=XF,k=k,j=j,kap=kap);log('mode %d:%d  |x|_H2 %.3e dOm %.2e  proj loss %.1e  preconditioned residual: %s  (%.0fs)'%(k,j,nr(x),x[-1].real,np.linalg.norm(XF-c)/np.linalg.norm(c),' '.join('%.1e'%h for h in hist),time.time()-t))
log('ALLDONE')
