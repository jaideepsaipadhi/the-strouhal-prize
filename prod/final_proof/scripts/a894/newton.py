"""usage: newton.py K nsteps tol : re-solve the orbit with K harmonics; checkpoint OUT/orbit_K%d.npz"""
import sys;from space import *
K,ns,tol=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]);f0='%s/orbit_K%d.npz'%(OUT,K);log=lambda *a:print(*a,flush=True)
cp,Om=orbit(K);cref=cp.copy();gc.set_phase_ref(SPEC%K,cref)
for f in (f0,OUT+'/orbit_K20.npz'):
    if os.path.exists(f): z=np.load(f);cp,Om=padK(z['c'],K),float(z['Om']);break
X=Ctx(K,cp,Om);S=X.S;log('ctx ready')
c1=S.coef(S.proj(X.c));log('starting guess outside the reduced space: %.1e (removed)'%(np.linalg.norm(X.c-c1)/np.linalg.norm(c1)));X.base(c1,X.Om)      # updates live in the space, so anything outside it would stay frozen
def FF():
    r,ph=S.F(X.x);return r,ph
t=time.time();r,ph=FF();log('F %.1fs'%(time.time()-t));t=time.time();p=X.Pinv(r);log('Pinv %.1fs'%(time.time()-t));t=time.time();S.gapply(X.G,p);log('gap %.1fs'%(time.time()-t))
def rep(it):
    b=X.Pinv(r);nk=[np.sqrt(abs(np.vdot(b[S.sl(k)],S.gapply(X.G,np.where((np.arange(S.N)>=S.off[k])&(np.arange(S.N)<S.off[k+1]),b,0))[S.sl(k)]).real)) for k in range(K+1)]
    log('it %d  |P F|_H2 %.3e  per k: %s  phase %.1e Om %.12f'%(it,np.linalg.norm(nk),' '.join('%.0e'%q for q in nk),ph,X.Om));return b
b=rep(0)
for it in range(1,ns+1):
    def op(u):
        y,q=X.J(u[0],u[1]);return X.Pinv(y),q
    t=time.time();d,H,Q,h=gmres(op,X.ip,X.Gap,(-b,-ph),tol,150,log);log('   %d its %.0fs'%(len(h),time.time()-t))
    X.base(X.c+S.coef(d[0]),X.Om+d[1]);np.savez(f0+'.t.npz',c=X.c,Om=X.Om);os.replace(f0+'.t.npz',f0);np.savez('%s/ritz_K%d.npz'%(OUT,K),H=H);r,ph=FF();b=rep(it)
log('ALLDONE')
