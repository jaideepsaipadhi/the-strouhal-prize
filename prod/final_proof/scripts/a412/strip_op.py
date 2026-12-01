import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl
B=np.load('/tmp/strip_gal_base.npz'); x=B['x']; y=B['y']; K=int(B['K']); Om=float(B['Om']); nu=0.04
nx,ny=len(x),len(y); hx=x[1]-x[0]; hy=y[1]-y[0]; N=nx*ny
def D1(n,h): 
  d=sp.diags([-1,1],[-1,1],shape=(n,n)).tolil()/(2*h); d[0,:]=0; d[0,0]=-1/h; d[0,1]=1/h; d[-1,:]=0; d[-1,-2]=-1/h; d[-1,-1]=1/h; return d.tocsr()
def D2(n,h): return sp.diags([1,-2,1],[-1,0,1],shape=(n,n))/h**2
Ix,Iy=sp.identity(nx),sp.identity(ny)
Dx=sp.kron(D1(nx,hx),Iy); Dy=sp.kron(Ix,D1(ny,hy)); Lap=sp.kron(D2(nx,hx),Iy)+sp.kron(Ix,D2(ny,hy))
LapF=spl.splu(Lap.tocsc().astype(complex))        # psi = Lap^-1 omega, psi=0 on box edges (crude BS; disc coupling to replace)
def ops(q):
  u=B['u'][K+q].ravel(); v=B['v'][K+q].ravel(); z=B['z'][K+q].reshape(nx,ny)
  zx=np.gradient(z,hx,axis=0).ravel(); zy=np.gradient(z,hy,axis=1).ravel()
  T=sp.diags(u)@Dx+sp.diags(v)@Dy                   # transport by base harmonic q
  return T,zx,zy
OPS={q:ops(q) for q in range(-K,K+1)}
def rhs(w,t):           # dw/dt = -(u_b.grad w) - (u'.grad Om_b) + nu Lap w
  ph={q:np.exp(1j*q*Om*t) for q in OPS}
  psi=LapF.solve(w); up=Dy@psi; vp=-(Dx@psi)
  out=nu*(Lap@w)
  for q,(T,zx,zy) in OPS.items(): out-= ph[q]*(T@w + zx[:,None]*up + zy[:,None]*vp) if w.ndim==2 else ph[q]*(T@w + zx*up + zy*vp)
  return out
