import os
exec(open('tneum.py').read().split("rng=np.random")[0])
px,py=np.meshgrid(np.arange(20,59,2.0),np.arange(-10,10.1,1.0),indexing='ij'); px=px.ravel(); py=py.ravel()
Xr=Xg.ravel(); Yr=Yg.ravel(); area=(Qw**2)
dX=px[:,None]-Xr[None,:]; dY=py[:,None]-Yr[None,:]; r2=dX**2+dY**2
Ku=(-dY/(2*np.pi*r2))*area; Kv=(dX/(2*np.pi*r2))*area; del dX,dY,r2
# phase-factored envelope -> physical omega = e^{i kap x} a
ph=np.exp(1j*(-k*Om)*Xr) if os.environ.get('PH') else 1.0
M=spl.LinearOperator((N,N),matvec=lambda v:v+T(v),dtype=complex); Mh=spl.LinearOperator((N,N),matvec=lambda v:v+Th(v),dtype=complex)
def Op(g):
  w=Wt*FA.solve(Wi*g); u,_=spl.gmres(M,w,rtol=1e-10,restart=200,maxiter=50); om=Wi*u*ph
  return np.r_[Ku@om,Kv@om]
def Oph(z):
  om=(Ku.T@z[:len(px)]+Kv.T@z[len(px):])*np.conj(ph); u=Wi*om
  w,_=spl.gmres(Mh,u,rtol=1e-10,restart=200,maxiter=50); return Wi*FAh.solve(Wt*w)
rng=np.random.default_rng(5); v=rng.standard_normal(N)+0j; v/=np.linalg.norm(v)
for it in range(10): z=Op(v); u=Oph(z); s=np.linalg.norm(u); v=u/s
z=Op(v); print('k=%d box from %g: ||f -> u(probes)||_l2 ~ %.4f ; max pointwise |u| %.4f'%(k,R0,np.sqrt(s),np.abs(z).max()))
