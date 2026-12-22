from space import *
S=Space(3,log=lambda *a:None);rng=np.random.default_rng(0);z=np.zeros(S.N,complex)
for k in range(4):
    z[:]=0;d=S.dims[k];z[S.sl(k)]=rng.standard_normal(d)+(1j*rng.standard_normal(d) if k else 0);c=S.coef(z);e=c-gf.P_S(gf.make_real(c),-1)
    j=np.linalg.norm(e,axis=(0,1));print(k,np.linalg.norm(e)/np.linalg.norm(c),'dofs',np.argsort(-j)[:4],' rel, enr-free part',np.linalg.norm(c-gf.make_real(c)))
