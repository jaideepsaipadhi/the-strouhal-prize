import numpy as np
from scipy.interpolate import griddata
from scipy.fft import dstn, idstn
d=np.load('/tmp/wres.npz'); xf,yv,Phi1=d['xf'],d['yv'],d['Phi1']; fin=np.isfinite(xf)
X0,X1=float(__import__('sys').argv[1]),float(__import__('sys').argv[2])
sel=fin&(xf>=X0-2)&(xf<=X1+2)
h=0.2; xs=np.arange(X0-40,X1+40,h); ys=np.arange(-60,60,h); XX,YY=np.meshgrid(xs,ys,indexing='ij')
inside=(XX>=X0)&(XX<=X1)
pts=np.c_[xf[sel],yv[sel]]
def vprime(field,cplx=False):
    f=griddata(pts,field[sel],(XX,YY),method='linear',fill_value=0); f=np.where(inside,f,0)
    nx,ny=f.shape; kx=np.pi*np.arange(1,nx+1)/(nx*h+h); ky=np.pi*np.arange(1,ny+1)/(ny*h+h)
    L=-(kx[:,None]**2+ky[None,:]**2)
    def solve(g): return idstn(dstn(g,type=1)/L,type=1)
    H=solve(f.real)+(1j*solve(f.imag) if cplx else 0)
    Hx=np.gradient(H,h,axis=0); Hy=np.gradient(H,h,axis=1); return np.sqrt((abs(Hx)**2+abs(Hy)**2).sum()*h*h), np.sqrt((abs(H)**2).sum()*h*h)
tot2=0; out=[]
v,l=vprime(d['R2/x2']); tot2+=v**2; out.append(('mean',v,l))
for k in range(1,7):
    v,l=vprime(d['a%d'%k]*np.exp(1j*k*Phi1),cplx=True); tot2+=2*v**2; out.append(('k%d'%k,v,l))
print('x in [%g,%g]: '%(X0,X1)+'  '.join('%s Hm1 %.1e (Hm2 %.1e)'%o for o in out)+'   total V\' (time-RMS) %.2e'%np.sqrt(tot2))
