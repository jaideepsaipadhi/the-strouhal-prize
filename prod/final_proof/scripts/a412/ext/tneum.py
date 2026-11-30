# 624: norms of T^j, T = A0^{-1} C (free Oseen inverse times wake production via Biot-Savart), W-weighted L2, x in [R0, X1]
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl, sys, time
nu=0.04; Om=2*np.pi/16.398; k=int(sys.argv[1]); R0=float(sys.argv[2]); X1=float(sys.argv[3]); Y=float(__import__('os').environ.get('SYY','40')); dx=float(__import__('os').environ.get('DXX','0.5')); dy=float(__import__('os').environ.get('DYY','0.5'))
NU=bool(__import__('os').environ.get('NU'))
if NU:
  hx0=dx; xs=[R0]
  while xs[-1]<X1: xs.append(xs[-1]+hx0*(1+(xs[-1]-R0)/float(__import__('os').environ.get('XS','1000'))))
  x=np.array(xs); yc=15.0; yp=list(np.arange(0,yc+dy/2,dy))
  while yp[-1]<Y: yp.append(yp[-1]+min(3.0,dy*(1+(yp[-1]-yc)/8.0)))
  yp=np.array(yp); y=np.r_[-yp[:0:-1],yp]
else:
  x=np.arange(R0,X1+dx/2,dx); y=np.arange(-Y,Y+dy/2,dy)
nx,ny=len(x),len(y); N=nx*ny
Xg,Yg=np.meshgrid(x,y,indexing='ij'); xv=Xg+20; b=2*np.sqrt(nu*xv); d=1.4/(np.sqrt(np.pi)*b); Ub=1-d*np.exp(-(Yg/b)**2)
if __import__('os').environ.get('WB'):   # 637: base mean flow from W's computed mean vorticity
  from scipy.interpolate import LinearNDInterpolator
  _z=np.load(__import__('subprocess').run(['bash','-c','find /home/claude/the-strouhal-prize -path "*W48_1/w.npz" | head -1'],capture_output=True,text=True).stdout.strip(),allow_pickle=True)
  _ok=np.isfinite(_z['xf'])&(_z['xf']<3000); _iW=LinearNDInterpolator(np.c_[np.log(_z['xf'][_ok]),_z['ef'][_ok]],_z['Wv'][_ok])
  _om=np.nan_to_num(_iW(np.log(Xg),Yg/np.sqrt(nu*Xg))/Xg)
  hy_=np.gradient(y); _cum=np.cumsum((_om*hy_[None,:])[:,::-1],axis=1)[:,::-1]   # int_y^Y omega
  Ub=1.0+_cum-0.5*(_om*hy_[None,:])
hyv=np.gradient(y); dUdx=np.gradient(Ub,x,axis=0); Vb=-np.cumsum(dUdx*hyv[None,:],axis=1); Vb-=Vb[:,ny//2][:,None]
OmW=np.gradient(Vb,x,axis=0)-np.gradient(Ub,y,axis=1); dOx=np.gradient(OmW,x,axis=0); dOy=np.gradient(OmW,y,axis=1)
I1=sp.identity(nx); J1=sp.identity(ny)
def D1g(z):
  n=len(z); hm=np.r_[z[1]-z[0],np.diff(z)]; hp=np.r_[np.diff(z),z[-1]-z[-2]]
  lo=-hp/(hm*(hm+hp)); di=(hp-hm)/(hm*hp); up=hm/(hp*(hm+hp))
  return sp.diags([lo[1:],di,up[:-1]],[-1,0,1])
def D2g(z):
  n=len(z); hm=np.r_[z[1]-z[0],np.diff(z)]; hp=np.r_[np.diff(z),z[-1]-z[-2]]
  return sp.diags([(2/(hm*(hm+hp)))[1:],-2/(hm*hp),(2/(hp*(hm+hp)))[:-1]],[-1,0,1])
Dx=sp.kron(D1g(x),J1).tocsr(); Dy=sp.kron(I1,D1g(y)).tocsr(); Lap=(sp.kron(D2g(x),J1)+sp.kron(I1,D2g(y))).tocsc()
if __import__('os').environ.get('PH'):   # 630: phase-factored envelope, d/dx -> d/dx + i kap, kap = -k Om / U
  kap=-k*Om; Ix=sp.identity(nx)
  D1p=(D1g(x).tocsr().astype(complex)+1j*kap*Ix); D2p=(D2g(x).tocsr().astype(complex)+2j*kap*D1g(x).tocsr()-kap**2*Ix)
  Dx=sp.kron(D1p,J1).tocsr(); Lap=(sp.kron(D2p,J1)+sp.kron(I1,D2g(y))).tocsc()
sponge=np.clip((Xg-(X1-60))/60,0,1)**2
# A0 includes the base advection by the full wake U,V (transport part; skew, not 'production'); C = production only
A0=(1j*k*Om*sp.identity(N)+sp.diags(Ub.ravel())@Dx+sp.diags(Vb.ravel())@Dy-nu*Lap+sp.diags(sponge.ravel())).tocsc()
FA=spl.splu(A0); FAh=spl.splu(A0.conj().T.tocsc()); FL0=spl.splu(Lap.astype(complex) if __import__('os').environ.get('PH') else Lap)
class _FL:
  def solve(self,w):
    if __import__('os').environ.get('PH'): return FL0.solve(np.ascontiguousarray(w.astype(complex)))
    return FL0.solve(np.ascontiguousarray(w.real))+1j*FL0.solve(np.ascontiguousarray(w.imag))
FL=_FL()
Cy=sp.diags(dOx.ravel())@Dy-sp.diags(dOy.ravel())@Dx
Qw=np.sqrt(np.outer(np.gradient(x),np.gradient(y))).ravel(); Wt=(np.sqrt(1+np.hypot(Xg,Yg))*np.sqrt(1+np.hypot(Xg,Yg)-Xg)).ravel()*Qw; Wi=1/Wt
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
