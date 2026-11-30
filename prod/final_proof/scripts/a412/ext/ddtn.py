import os
exec(open('tneum.py').read().split("rng=np.random")[0])
th=np.linspace(-np.pi,np.pi,181,endpoint=False); Rc=float(os.environ.get('RC','48'))
px=Rc*np.cos(th); py=Rc*np.sin(th); Xr=Xg.ravel(); Yr=Yg.ravel(); area=Qw**2
dX=px[:,None]-Xr[None,:]; dY=py[:,None]-Yr[None,:]; r2=dX**2+dY**2
Ku=(-dY/(2*np.pi*r2))*area; Kv=(dX/(2*np.pi*r2))*area; del dX,dY,r2
ph=np.exp(1j*(-k*Om)*Xr)
A00=(1j*k*Om*sp.identity(N)+Dx-nu*Lap+sp.diags(sponge.ravel())).tocsc(); F0=spl.splu(A00); F0h=spl.splu(A00.conj().T.tocsc())
M=spl.LinearOperator((N,N),matvec=lambda v:v+T(v),dtype=complex); Mh=spl.LinearOperator((N,N),matvec=lambda v:v+Th(v),dtype=complex)
inl=np.where(Xr<=R0+1e-9)[0]   # inflow column: boundary data as source there
def full(g): w=Wt*FA.solve(Wi*g); u,_=spl.gmres(M,w,rtol=1e-10,restart=200,maxiter=50); return Wi*u
def fullh(z): w,_=spl.gmres(Mh,Wi*z,rtol=1e-10,restart=200,maxiter=50); return Wi*FAh.solve(Wt*w)
def free(g): return F0.solve(Wi*g)
def freeh(z): return Wi*F0h.solve(z)
def emb(b): g=np.zeros(N,complex); g[inl]=b; return g
def Op(b,which):
  g=emb(b); om=full(g)-free(g) if which=='d' else free(g); om=om*ph; return np.r_[Ku@om,Kv@om]
def Oph(z,which):
  om=(Ku.T@z[:len(px)]+Kv.T@z[len(px):])*np.conj(ph); r=fullh(om)-freeh(om) if which=='d' else freeh(om); return r[inl]
for which in ['f','d']:
  rng=np.random.default_rng(6); v=rng.standard_normal(len(inl))+0j; v/=np.linalg.norm(v)
  for it in range(12): u=Oph(Op(v,which),which); s=np.linalg.norm(u); v=u/s
  print(('free exterior' if which=='f' else 'wake defect  ')+': ||inflow data -> u on circle r=%g|| ~ %.4g'%(Rc,np.sqrt(s)),flush=True)
