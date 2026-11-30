exec(open('tneum.py').read().split("rng=np.random")[0])
M=spl.LinearOperator((N,N),matvec=lambda v:v+T(v),dtype=complex); Mh=spl.LinearOperator((N,N),matvec=lambda v:v+Th(v),dtype=complex)
def Ai(v): return Wt*FA.solve(Wi*v)
def Aih(v): return Wi*FAh.solve(Wt*v)
def G(v): u,_=spl.gmres(M,T(Ai(v)),rtol=1e-10,restart=200,maxiter=50); return u   # (I+Tp)^-1 Tp A^-1
def Gh(v): u,_=spl.gmres(Mh,v,rtol=1e-10,restart=200,maxiter=50); return Aih(Th(u))
rng=np.random.default_rng(3); v=rng.standard_normal(N)+0j; v/=np.linalg.norm(v)
for it in range(10): u=Gh(G(v)); s=np.linalg.norm(u); v=u/s
print('||Tp L^-1|| ~ %.2f'%np.sqrt(s))
