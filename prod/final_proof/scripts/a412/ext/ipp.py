exec(open('tneum.py').read().split("rng=np.random")[0])
M=spl.LinearOperator((N,N),matvec=lambda v:v+T(v),dtype=complex); Mh=spl.LinearOperator((N,N),matvec=lambda v:v+Th(v),dtype=complex)
rng=np.random.default_rng(1); v=rng.standard_normal(N)+0j; v/=np.linalg.norm(v)
for it in range(10):
  u,_=spl.gmres(M,v,rtol=1e-9,restart=200,maxiter=50); u2,_=spl.gmres(Mh,u,rtol=1e-9,restart=200,maxiter=50); lam=np.linalg.norm(u2); v=u2/lam
print('||(I+Tp)^-1|| ~ %.3f'%np.sqrt(lam))
v=rng.standard_normal(N)+0j; v/=np.linalg.norm(v)
for it in range(12): u=Th(T(v)); s=np.linalg.norm(u); v=u/s
print('||Tp|| ~ %.3f'%np.sqrt(s))
