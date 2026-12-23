"""894: H2 response of the K=13 frozen-closure linearisation to a unit perturbation of one closure entry g_A or g_B at (k,m) (plus its symmetric partners)."""
from space import *
K=13;q=np.load(OUT+'/orbit_K26.npz');gc.set_phase_ref(SPEC%K,orbit(K)[0]);X=Ctx(K,padK(q['c'],K),float(q['Om']),refine=1);S=X.S;RG=RGram(S,X.G);ti=S.C.basis.trace_idx;ga=lambda b:(RG.app(b[0]),b[1])
print('entry: |A dg|_H2 per unit |dg| (dg = pair of +-m entries, unit l2 norm, k>0 counted once)',flush=True)
for t,nm in ((0,'gA'),(1,'gB')):
    for k,m in ((1,1),(0,1),(1,2),(1,4),(0,4),(2,2),(1,8),(1,24)):
        s=cl(k);o=S.o[s];e=np.zeros(353,complex);sg=-(-1.)**k;e[176+m]=1;e[176-m]+=sg;e/=np.linalg.norm(e)
        if k==0: e=e*1j
        r=np.zeros(S.N,complex);j=ti[t];r[S.off[k]+o[j]:S.off[k]+o[j+1]]=S.V[s][j].conj().T@e;cap=np.linalg.norm(S.V[s][j].conj().T@e)
        b=(X.Pinv(r),0.);t0=time.time();x,_,_,h=gmres(lambda u:(lambda y,p:(X.Pinv(y),p))(*X.J(u[0],u[1])),X.ip,ga,b,1e-3,40,lambda *a:None)
        print('%s k=%d m=%2d  gain %.3e  (P only %.3e)  dOm %.1e  captured %.2f  its %d %.0fs'%(nm,k,m,np.sqrt(X.ip(x,ga(x))),np.sqrt(X.ip(b,ga(b))),x[1],cap,len(h),time.time()-t0),flush=True)
