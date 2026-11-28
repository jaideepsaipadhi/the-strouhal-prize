# 564: linear perturbation-vorticity stepper on the wake strip (Cartesian, explicit RK4, FFT Biot-Savart).
#   zeta_t + Ubar.grad zeta - nu Lap zeta = -u.grad omegabar(t),  u = BS(zeta) (+ external u_ext)
import numpy as np, os
nu=0.04
class Strip:
  def __init__(s,x0=36.,x1=200.,Y=12.,h=0.25):
    s.h=h; s.x=np.arange(x0,x1+1e-9,h); s.y=np.arange(-Y,Y+1e-9,h); s.nx,s.ny=len(s.x),len(s.y)
    s.X,s.Yg=np.meshgrid(s.x,s.y,indexing='ij')
    px,py=2*s.nx,2*s.ny; ix=np.r_[np.arange(s.nx),np.arange(-s.nx,0)]*h; iy=np.r_[np.arange(s.ny),np.arange(-s.ny,0)]*h
    KX,KY=np.meshgrid(ix,iy,indexing='ij'); r2=KX**2+KY**2; r2[0,0]=1.0
    kx=-KY/(2*np.pi*r2)*h*h; ky=KX/(2*np.pi*r2)*h*h; kx[0,0]=ky[0,0]=0
    s.Fkx,s.Fky=np.fft.rfft2(kx),np.fft.rfft2(ky); s.pad=(px,py)
    s.U=np.ones_like(s.X); s.V=np.zeros_like(s.X); s.wb=None   # base: Ubar and omegabar harmonics
  def bs(s,z):
    Z=np.fft.rfft2(z,s=s.pad); u=np.fft.irfft2(Z*s.Fkx,s=s.pad)[:s.nx,:s.ny]; v=np.fft.irfft2(Z*s.Fky,s=s.pad)[:s.nx,:s.ny]; return u,v
  def d1(s,f,ax):
    g=np.gradient(f,s.h,axis=ax); sl=lambda a,b: tuple(slice(a,b) if i==ax else slice(None) for i in range(2))
    g[sl(2,-2)]=(-f[sl(4,None)]+8*f[sl(3,-1)]-8*f[sl(1,-3)]+f[sl(0,-4)])/(12*s.h); return g
  def grad(s,f): return s.d1(f,0),s.d1(f,1)
  def lap(s,f):
    L=np.zeros_like(f); L[1:-1,1:-1]=(f[2:,1:-1]+f[:-2,1:-1]+f[1:-1,2:]+f[1:-1,:-2]-4*f[1:-1,1:-1])/s.h**2
    c=f[2:-2,2:-2]; L[2:-2,2:-2]=(-f[4:,2:-2]+16*f[3:-1,2:-2]-30*c+16*f[1:-3,2:-2]-f[:-4,2:-2]-f[2:-2,4:]+16*f[2:-2,3:-1]-30*c+16*f[2:-2,1:-3]-f[2:-2,:-4])/(12*s.h**2); return L
  def rhs_cons(s,z,t,uext=None):   # 584: flux form, 2nd order, telescoping; s.lostrate = boundary circulation outflux
    U,V=s.vel(t); h=s.h
    if s.wb is not None:
      u,v=s.bs(z*s.bsmask if getattr(s,'bsmask',None) is not None else z)
      if uext is not None: u=u+uext[0]; v=v+uext[1]
      wbar=s.wb[0].copy()
      for k in range(1,len(s.wb)): wbar=wbar+2*np.real(s.wb[k]*np.exp(1j*k*s.Om*t))
    else: u=v=wbar=0.0
    fx=U*z+u*wbar; fy=V*z+v*wbar
    Fx=0.5*(fx[1:]+fx[:-1])-nu*(z[1:]-z[:-1])/h      # faces i+1/2, shape (nx-1, ny)
    Fy=0.5*(fy[:,1:]+fy[:,:-1])-nu*(z[:,1:]-z[:,:-1])/h
    r=np.zeros_like(z); r[1:-1,:]-=(Fx[1:]-Fx[:-1])/h; r[:,1:-1]-=(Fy[:,1:]-Fy[:,:-1])/h
    r[0,:]=0; r[:,0]=0; r[:,-1]=0
    r[-1,:]=-(U[-1]*(z[-1]-z[-2])/h)
    # interior cells are 1..nx-2 x 1..ny-2 plus outflow row; record flux leaving the interior through faces next to fixed rows
    om=getattr(s,'ownmask',None)
    if om is None: om=np.ones_like(z)
    s.lostrate=h*(-(Fx[0,1:-1]*om[1,1:-1]).sum()+(Fx[-1,1:-1]*om[-2,1:-1]).sum()+(Fy[1:-2,-1]*om[1:-2,-2]).sum()-(Fy[1:-2,0]*om[1:-2,1]).sum())   # inflow face (x0+1/2), lateral faces
    return r
  def rhs(s,z,t,uext=None):
    if getattr(s,'cons',False): return s.rhs_cons(z,t,uext)
    zx,zy=s.grad(z)
    U,V=s.vel(t); r=-(U*zx+V*zy)+nu*s.lap(z)
    if s.wb is not None:
      u,v=s.bs(z*s.bsmask if getattr(s,'bsmask',None) is not None else z)
      if uext is not None: u=u+uext[0]; v=v+uext[1]
      wx,wy=s.wbgrad(t); r-=u*wx+v*wy
    r[0,:]=0; r[:,0]=0; r[:,-1]=0     # inflow and lateral: zeta fixed (0 here)
    r[-1,:]=-(U[-1]*(z[-1]-z[-2])/s.h)  # outflow: upwind
    return r
  def vel(s,t):
    if not hasattr(s,'Uk'): return s.U,s.V
    U=s.Uk[0].copy(); V=s.Vk[0].copy()
    for k in range(1,len(s.Uk)): e=np.exp(1j*k*s.Om*t); U=U+2*np.real(s.Uk[k]*e); V=V+2*np.real(s.Vk[k]*e)
    return U,V
  def wbgrad(s,t):
    w=s.wb[0].copy()
    for k in range(1,len(s.wb)): w=w+2*np.real(s.wb[k]*np.exp(1j*k*s.Om*t))
    return s.grad(w)
  def step(s,z,t,dt,uext=None):
    k1=s.rhs(z,t,uext); l1=getattr(s,'lostrate',0); k2=s.rhs(z+dt/2*k1,t+dt/2,uext); l2=getattr(s,'lostrate',0)
    k3=s.rhs(z+dt/2*k2,t+dt/2,uext); l3=getattr(s,'lostrate',0); k4=s.rhs(z+dt*k3,t+dt,uext); l4=getattr(s,'lostrate',0)
    s.steplost=dt/6*(l1+2*l2+2*l3+l4); return z+dt/6*(k1+2*k2+2*k3+k4)
if __name__=='__main__':
  # test (a): Lamb-Oseen-free Gaussian blob in uniform flow, no base vorticity: translate + diffuse
  S=Strip(x0=36,x1=80,Y=8,h=float(os.environ.get("HH","0.25"))); a0=1.0; xc,yc=45.,0.
  z=np.exp(-((S.X-xc)**2+(S.Yg-yc)**2)/a0**2); t=0; dt=0.05; T=8.0
  while t<T-1e-9: z=S.step(z,t,dt); t+=dt
  a2=a0**2+4*nu*T; ex=(a0**2/a2)*np.exp(-((S.X-xc-T)**2+(S.Yg-yc)**2)/a2)
  print('test a: rel L2 error after T=%.1f: %.2e'%(T,np.linalg.norm(z-ex)/np.linalg.norm(ex)))
  # BS check: Gaussian blob velocity at distance 5 vs point vortex Gamma/(2 pi r)
  z0=np.exp(-((S.X-60)**2+(S.Yg)**2)/a0**2); u,v=S.bs(z0); G=np.pi*a0**2
  i=np.argmin(abs(S.x-65)); j=np.argmin(abs(S.y))
  print('BS check at r=5: v=%.5f  point-vortex %.5f'%(v[i,j],G/(2*np.pi*5)))
