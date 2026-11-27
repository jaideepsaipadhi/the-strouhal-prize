import os, sys, numpy as np
os.environ['GAL_R']='180'; sys.path.insert(0,'.')
import gal_core as gc, gal_fourier as gf
gc.set_re(50.0); nu=0.04
d=np.load('/tmp/re50c/orbit.npz',allow_pickle=True); size='16,10,48,10'
c,Om=gc.unpack_x(d['x'],size); core=gc._core_for(size); K,M=core.K,core.M
mv=gf.mvec(M)
def mean_ux(X, ys):
    rr=np.sqrt(X**2+ys**2); th=np.arctan2(ys,X)
    out=[]
    ur,ut,z,z1=core.fields(c,rr); br,bt,bz,bz1=core.base_fields(rr)
    k0=K   # index of k=0 row
    Ur=(ur[k0]+br[k0]) if br.ndim==3 else ur[k0]+br
    Ut=(ut[k0]+bt[k0]) if bt.ndim==3 else ut[k0]+bt
    E=np.exp(1j*np.outer(mv,th))       # (2M+1, n)
    urv=np.real(np.sum(Ur*E,0)); utv=np.real(np.sum(Ut*E,0))
    return urv*np.cos(th)-utv*np.sin(th)
for X in [100,120,140,160,170]:
    eta=np.linspace(-8,8,161); ys=eta*np.sqrt(nu*X)
    ux=mean_ux(X,ys); f=np.sqrt(X)*(1-ux)
    print(X, 'f(0)=%.4f'%f[80], 'int f deta=%.4f'%np.trapezoid(f,eta), 'max|f|=%.4f'%abs(f).max())
    np.save(f'/tmp/f_{X}.npy', np.vstack([eta,f]))
# Reynolds stress <u'v'> from k != 0 harmonics on x = const lines, vs viscous term
def comps(X, ys):
    rr=np.sqrt(X**2+ys**2); th=np.arctan2(ys,X); ur,ut,z,z1=core.fields(c,rr)
    E=np.exp(1j*np.outer(mv,th)); res={}
    for k in range(-K,K+1):
        a=np.sum(ur[k+K]*E,0); b=np.sum(ut[k+K]*E,0)
        res[k]=(a*np.cos(th)-b*np.sin(th), a*np.sin(th)+b*np.cos(th))
    return res
for X in [100,120]:
    eta=np.linspace(-8,8,321); ys=eta*np.sqrt(nu*X); res=comps(X,ys)
    uv=sum((res[k][0]*np.conj(res[k][1])).real for k in range(1,K+1))*2   # time mean of u'v' (both signs of k)
    ux=mean_ux(X,ys); dyy=np.gradient(np.gradient(ux,ys),ys)
    print(X,'max|d_y<u\'v\'>| = %.4e   max|nu u_yy| = %.4e'%(abs(np.gradient(uv,ys)).max(), abs(nu*dyy).max()))
