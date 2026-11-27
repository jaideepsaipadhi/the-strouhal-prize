import numpy as np
nu=0.04
eta0,f0=np.load('/tmp/f_100.npy'); X0=100.0
y=np.linspace(-40,40,1601); dy=y[1]-y[0]
u=1-np.interp(y/np.sqrt(nu*X0),eta0,f0,left=0,right=0)/np.sqrt(X0)
def step(u,dx):
    uyy=np.zeros_like(u); uyy[1:-1]=(u[2:]-2*u[1:-1]+u[:-2])/dy**2
    uy=np.gradient(u,dy); ux=nu*uyy/u
    for it in range(3):
        v=np.cumsum(-ux)*dy; v-=v[len(v)//2]           # v(0)=0 by symmetry
        ux=(nu*uyy - v*uy)/u
    return u+dx*ux
def lin_step(u,dx):
    uyy=np.zeros_like(u); uyy[1:-1]=(u[2:]-2*u[1:-1]+u[:-2])/dy**2
    return u+dx*nu*uyy
for name,st in [('nonlinear BL',step),('linear Oseen',lin_step)]:
    uu=u.copy(); X=X0; dx=0.02
    for Xt in [120,140,160]:
        while X<Xt-1e-9: uu=st(uu,dx); X+=dx
        eta,fo=np.load(f'/tmp/f_{Xt}.npy'); fm=np.interp(eta*np.sqrt(nu*Xt),y,np.sqrt(Xt)*(1-uu))
        print(f"{name:13s} x={Xt}: f(0) model {fm[80]:.4f} orbit {fo[80]:.4f}  max|diff|/max|f| {abs(fm-fo).max()/abs(fo).max():.4f}")
