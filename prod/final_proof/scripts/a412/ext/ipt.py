import os
exec(open('tneum.py').read().split("rng=np.random")[0])
U=1.0
A00=(1j*k*Om*sp.identity(N)+U*Dx-nu*Lap+sp.diags(sponge.ravel())).tocsc()
F0=spl.splu(A00); F0h=spl.splu(A00.conj().T.tocsc())
Ctr=(A0-A00).tocsc()   # wake transport perturbation
def Cfull(w): psi=-FL.solve(w); return Ctr@w + Cy@psi
def Cfullh(g): return Ctr.conj().T@g + (-FL.solve(Cy.conj().T@g))
def T(v): return Wt*F0.solve(Cfull(v*Wi))
def Th(v): return Wi*Cfullh(F0h.solve(Wt*v))
M=spl.LinearOperator((N,N),matvec=lambda v:v+T(v),dtype=complex)
Mh=spl.LinearOperator((N,N),matvec=lambda v:v+Th(v),dtype=complex)
rng=np.random.default_rng(1); v=rng.standard_normal(N)+0j; v/=np.linalg.norm(v)
for it in range(10):
  u,i1=spl.gmres(M,v,rtol=1e-9,restart=200,maxiter=50); u2,i2=spl.gmres(Mh,u,rtol=1e-9,restart=200,maxiter=50)
  lam=np.linalg.norm(u2); v=u2/lam
  print(it,'||(I+T)^-1|| ~ %.3f  info %d %d'%(np.sqrt(lam),i1,i2),flush=True)
v=rng.standard_normal(N)+0j; v/=np.linalg.norm(v)
for it in range(10): u=Th(T(v)); s=np.linalg.norm(u); v=u/s
print('||T|| ~ %.3f'%np.sqrt(s)); print('sup|u_W-U|, |V| =',np.abs(Ub-U).max(),np.abs(Vb).max())
