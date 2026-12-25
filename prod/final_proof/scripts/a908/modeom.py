"""908: vorticity of the dangerous modes at given nodes.  disc modes: c2d_full.npz (g1 polar basis, support r<48); outer modes: gmodes_TAG.npz (quintic splines of gform.py, support R0<r<RM)."""
import numpy as np
from scipy.interpolate import BSpline
class Disc:
    def __init__(s,f='/tmp/w907/c2d_full.npz',n=21):
        import sys;sys.path.insert(0,'../a894')
        from common import gc,SPEC0
        z=np.load(f);s.c=z['c'][:n];s.lam=z['lam'][:n];s.C=gc._core_for(SPEC0%1);s.M=s.C.M;s.KH=s.c.shape[1]-1;s.n=n
    def om(s,i,k,r,th):
        """r: (nr,), th: (nr,ns) -> complex amplitude of harmonic k>=0"""
        o=np.zeros(th.shape,complex);ins=r<48
        if k>s.KH or not ins.any(): return o
        rr=r[ins];m=np.arange(-s.M,s.M+1);E=[np.asarray(s.C.basis.eval(rr,d)) for d in range(3)];P=[s.c[i,k]@e.T for e in E];w=-(P[2]+P[1]/rr-(m[:,None]/rr)**2*P[0]);I=np.nonzero(ins)[0];keep=np.abs(m)<=48
        for q,j in enumerate(I): o[j]=np.exp(1j*np.outer(th[j],m[keep]))@w[keep,q]
        return o
class Out:
    def __init__(s,tag):
        z=np.load('/tmp/w908/gmodes_%s.npz'%tag);s.c=z['c'];s.lam=z['lam'];s.rk=z['rk'];s.nxi=int(z['nxi']);s.p=int(z['PD']);s.KH=int(z['KH']);s.n=len(s.lam);kn=np.log(s.rk);p=s.p;s.t=np.r_[[kn[0]]*p,kn,[kn[-1]]*p];s.tx=np.r_[[0.]*p,np.linspace(0,1,s.nxi+1),[1.]*p];s.nx=len(s.tx)-p-3
    def om(s,i,k,r,geo,xi):
        """geo=(tx,txx,tr,trx,trr) of the common angular map at the lines r and nodes xi"""
        tx,txx,tr,trx,trr=geo;o=np.zeros((len(r),len(xi)),complex);ins=(r>s.rk[0])&(r<s.rk[-1])
        if k>s.KH or not ins.any(): return o
        c=s.c[i][:,:,0].astype(complex) if k==0 else (s.c[i][:,:,2*k-1]-1j*s.c[i][:,:,2*k])/2**.5
        nx=s.nx;j=np.r_[-1,np.arange(nx),-1] if k%2==0 else np.r_[0,np.arange(nx),nx-1];F=np.zeros((c.shape[0],nx+2),complex);ok=j>=0;F[:,ok]=c[:,j[ok]];S=BSpline(s.t,F,s.p);rho=np.log(r[ins]);D={}
        for d1 in range(3):
            Sx=BSpline(s.tx,(S.derivative(d1) if d1 else S)(rho).T,s.p)
            for d2 in range(3-d1): D[d1,d2]=(Sx.derivative(d2) if d2 else Sx)(xi).T
        t=1/tx[ins];tr,txx,trx,trr=tr[ins],txx[ins],trx[ins],trr[ins];o[ins]=-(D[2,0]-2*tr*t*D[1,1]+(1+tr**2)*t**2*D[0,2]+(-(1+tr**2)*t**3*txx+(2*tr*t*trx-trr)*t)*D[0,1])/r[ins][:,None]**2;return o
