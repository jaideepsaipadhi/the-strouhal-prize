# 623: k=1 linearized vorticity resolvent about the similarity mean wake vs free Oseen, strip x in [X0,X1], |y|<=Y
# (i k Om + Ub.grad - nu Lap) w + (u.grad) Omega_W = f ;  Lap psi = -w ; u=(psi_y,-psi_x)
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl, sys, time
nu=0.04; Om=2*np.pi/16.398; k=int(sys.argv[1]) if len(sys.argv)>1 else 1
X0,X1,Y=100.,float(sys.argv[2]) if len(sys.argv)>2 else 1100.,40.; dx,dy=0.5,0.5
x=np.arange(X0,X1+dx/2,dx); y=np.arange(-Y,Y+dy/2,dy); nx,ny=len(x),len(y); N=nx*ny
Xg,Yg=np.meshgrid(x,y,indexing='ij')
xv=Xg+20.0                                   # virtual origin x0=-20 (605)
b=2*np.sqrt(nu*xv); d=1.4/(np.sqrt(np.pi)*b)  # momentum deficit u_d b sqrt(pi)=1.4
G=np.exp(-(Yg/b)**2)
Ub=1-d*G
# V from continuity: dU/dx + dV/dy=0, V odd, V(0)=0 -> V = -int_0^y dU/dx
dUdx=np.gradient(Ub,dx,axis=0); Vb=-np.cumsum(dUdx,axis=1)*dy; Vb-=Vb[:,ny//2][:,None]
OmW=np.gradient(Vb,dx,axis=0)-np.gradient(Ub,dy,axis=1)
dOx=np.gradient(OmW,dx,axis=0); dOy=np.gradient(OmW,dy,axis=1)
idx=lambda i,j: i*ny+j
I1=sp.identity(nx,format='csr'); J1=sp.identity(ny,format='csr')
def D1(n,h): return sp.diags([-np.ones(n-1),np.ones(n-1)],[-1,1])/(2*h)
def D2(n,h): return sp.diags([np.ones(n-1),-2*np.ones(n),np.ones(n-1)],[-1,0,1])/h**2
Dx=sp.kron(D1(nx,dx),J1); Dy=sp.kron(I1,D1(ny,dy)); Lap=sp.kron(D2(nx,dx),J1)+sp.kron(I1,D2(ny,dy))
sponge=np.clip((Xg-(X1-60))/60,0,1)**2*1.0
def solve(wake):
  A=1j*k*Om*sp.identity(N)+sp.diags((Ub if wake else np.ones_like(Ub)).ravel())@Dx+(sp.diags(Vb.ravel())@Dy if wake else 0)-nu*Lap+sp.diags(sponge.ravel())
  # coupled: unknowns [w, psi]; (u.grad)Omega = psi_y dOx - psi_x dOy
  C=(sp.diags(dOx.ravel())@Dy-sp.diags(dOy.ravel())@Dx) if wake else sp.csr_matrix((N,N))
  M=sp.bmat([[A,C],[sp.identity(N),Lap]],format='csc')
  # forcing: localized blob at x=150, y=0, width 3
  FX,FY,FW=[float(v) for v in __import__('os').environ.get('FB','150,0,3').split(',')]; f=np.exp(-((Xg-FX)**2+(Yg-FY)**2)/FW**2).ravel()
  rhs=np.r_[f,np.zeros(N)]
  t=time.time(); sol=spl.spsolve(M,rhs); w=sol[:N].reshape(nx,ny); return w,time.time()-t
w1,t1=solve(True); w0,t0=solve(False)
W=np.sqrt(1+np.hypot(Xg,Yg))*np.sqrt(1+np.hypot(Xg,Yg)-Xg)
e1=(W*abs(w1)).max(1); e0=(W*abs(w0)).max(1)
print('k=%d  N=%d  solve %.0fs/%.0fs'%(k,N,t1,t0))
for xs in (150,200,300,400,500,700,900,1000):
  if xs<=X1-60: i=np.argmin(abs(x-xs)); print('  x=%4d  W|w| wake %.3e  free %.3e  ratio %.2f'%(xs,e1[i],e0[i],e1[i]/max(e0[i],1e-300)))
print('sup W|w|: wake %.3e free %.3e  ratio %.2f'%(e1[x<X1-60].max(),e0[x<X1-60].max(),e1[x<X1-60].max()/e0[x<X1-60].max()))
