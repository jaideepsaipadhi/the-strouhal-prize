# 624: norms of T^j, T = A0^{-1} C (free Oseen inverse times wake production via Biot-Savart), W-weighted L2, x in [R0, X1]
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl, sys, time
nu=0.04; Om=2*np.pi/16.398; k=int(sys.argv[1]); R0=float(sys.argv[2]); X1=float(sys.argv[3]); Y=float(__import__('os').environ.get('SYY','40')); dx=float(__import__('os').environ.get('DXX','0.5')); dy=float(__import__('os').environ.get('DYY','0.5'))
x=np.arange(R0,X1+dx/2,dx); y=np.arange(-Y,Y+dy/2,dy); nx,ny=len(x),len(y); N=nx*ny
Xg,Yg=np.meshgrid(x,y,indexing='ij'); xv=Xg+20; b=2*np.sqrt(nu*xv); d=1.4/(np.sqrt(np.pi)*b); Ub=1-d*np.exp(-(Yg/b)**2)
dUdx=np.gradient(Ub,dx,axis=0); Vb=-np.cumsum(dUdx,axis=1)*dy; Vb-=Vb[:,ny//2][:,None]
OmW=np.gradient(Vb,dx,axis=0)-np.gradient(Ub,dy,axis=1); dOx=np.gradient(OmW,dx,axis=0); dOy=np.gradient(OmW,dy,axis=1)
I1=sp.identity(nx); J1=sp.identity(ny)
D1=lambda n,h: sp.diags([-np.ones(n-1),np.ones(n-1)],[-1,1])/(2*h); D2=lambda n,h: sp.diags([np.ones(n-1),-2*np.ones(n),np.ones(n-1)],[-1,0,1])/h**2
Dx=sp.kron(D1(nx,dx),J1).tocsr(); Dy=sp.kron(I1,D1(ny,dy)).tocsr(); Lap=(sp.kron(D2(nx,dx),J1)+sp.kron(I1,D2(ny,dy))).tocsc()
sponge=np.clip((Xg-(X1-60))/60,0,1)**2
# A0 includes the base advection by the full wake U,V (transport part; skew, not 'production'); C = production only
A0=(1j*k*Om*sp.identity(N)+sp.diags(Ub.ravel())@Dx+sp.diags(Vb.ravel())@Dy-nu*Lap+sp.diags(sponge.ravel())).tocsc()
FA=spl.splu(A0); FAh=spl.splu(A0.conj().T.tocsc()); FL0=spl.splu(Lap)
class _FL:
  def solve(self,w): return FL0.solve(np.ascontiguousarray(w.real))+1j*FL0.solve(np.ascontiguousarray(w.imag))
FL=_FL()
Cy=sp.diags(dOx.ravel())@Dy-sp.diags(dOy.ravel())@Dx
Wt=(np.sqrt(1+np.hypot(Xg,Yg))*np.sqrt(1+np.hypot(Xg,Yg)-Xg)).ravel(); Wi=1/Wt
# T w = A0^{-1} Cy psi,  psi = -Lap^{-1} w.  In weighted coords v = W w: Tw(v) = W T (v/W)
def T(v): w=v*Wi; psi=-FL.solve(w); return Wt*FA.solve(Cy@psi)
def Th(v): u=FAh.solve(Wt*v); g=Cy.conj().T@u; return Wi*(-FL.solve(g))   # Lap symmetric
rng=np.random.default_rng(0)
for j in tuple(int(c) for c in __import__("os").environ.get("JS","1,2,3,4").split(",")):
  v=rng.standard_normal(N)+1j*rng.standard_normal(N); v/=np.linalg.norm(v); s=0
  for it in range(12):
    u=v
    for _ in range(j): u=T(u)
    for _ in range(j): u=Th(u)
    s=np.sqrt(np.linalg.norm(u)); v=u/np.linalg.norm(u)
  print('k=%d R0=%.0f  ||T^%d||_W,L2 ~ %.3f  (^(1/j) %.3f)'%(k,R0,j,s,s**(1/j)),flush=True)
