"""H2-type response of the frozen-closure linearisation (g1, K=13) to explicit unit-L2 forcings at harmonic 1"""
from space import *
K=13;q=np.load('/tmp/b894/orbit_K13.npz');gc.set_phase_ref(SPEC%K,orbit(K)[0]);X=Ctx(K,q['c'],float(q['Om']),refine=1);S=X.S;X.G=X.G1+S.gram('W');RG=RGram(S,X.G);ga=lambda b:(RG.app(b[0]),b[1]);C=S.C;rq,wq=np.asarray(C.rq),np.asarray(C.wq);ti=C.basis.trace_idx;print('m=0 flux dof row kept (Galerkin)',flush=True)
def rows(Fr,Ft,k,flux=True):
    """Fr,Ft: (nm,nr) Fourier coefficients of f at harmonic k"""
    R=np.zeros((353,C.n),complex)
    for a in range(0,len(rq),16):
        r=rq[a:a+16];Ar,At=C.test_fields(r);w=2*np.pi*r*wq[a:a+16];R+=np.einsum('mrj,mr->mj',Ar.conj(),Fr[:,a:a+16]*w)+np.einsum('mrj,mr->mj',At.conj(),Ft[:,a:a+16]*w)
    nz=np.arange(353)!=176;R[nz,ti[0]]=0;R[:,ti[1]]=0
    if not flux: R[176,ti[0]]=0
    r=np.zeros(S.N,complex);r[S.sl(k)]=S.mulH(S.V,cl(k),R);return r
def go(name,Fr,Ft,k,flux=True):
    n=np.sqrt(((abs(Fr)**2+abs(Ft)**2)*2*np.pi*rq*wq).sum()*2);r=rows(Fr/n,Ft/n,k,flux);t0=time.time();b=(X.Pinv(r),0.)
    x,_,_,h=gmres(lambda u:(lambda y,p:(X.Pinv(y),p))(*X.J(u[0],u[1])),X.ip,ga,b,1e-3,40,lambda *a:None);print('%-46s gain %.3e  (P only %.2e) dOm %.1e its %d %.0fs'%(name,np.sqrt(X.ip(x,ga(x))),np.sqrt(X.ip(b,ga(b))),x[1],len(h),time.time()-t0),flush=True)
Z=np.zeros((353,len(rq)),complex)
def ring(r0,s): F=Z.copy();F[176]=np.exp(-((rq-r0)/s)**2);return F
for r0,s in ((43.,.5),(43.,2.),(20.,.5),(3.,.5)): go('m=0 swirl ring r=%g width %g'%(r0,s),Z,ring(r0,s),1)
go('m=0 swirl ring r=43 width 2, flux row dropped',Z,ring(43.,2.),1,False)
NT=1024;th=2*np.pi*np.arange(NT)/NT;E=np.exp(-1j*np.outer(np.arange(-176,177),th))/NT
def blob(x0,s):                                                    # y-directed force blob on the axis (parity class of odd k)
    xx=rq[:,None]*np.cos(th);yy=rq[:,None]*np.sin(th);g=np.exp(-((xx-x0)**2+yy**2)/s**2);return ((g*np.sin(th))@E.T).T,((g*np.cos(th))@E.T).T
for x0,s in ((-40,1.),(-20.,1.),(-3.,.7),(2.,.5)): go('cross-stream blob at x=%g size %g'%(x0,s),*blob(x0,s),1)
