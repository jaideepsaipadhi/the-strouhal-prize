"""909: the functionals  e_i(z) = nu int chi(r) om_i om  (om_i: vorticity of the stored mode i, chi: smooth cut-off falling from 1 at RC0 to 0 at RC1) as densities on the fields of cell2.py, at arbitrary points.
 Normalisation: the cell form is half of Q (half plane), e_i = 2 int F_i.u ;  Q/2 + sum beta_i e_i^2/2 = max_s [ Q/2 + 2 s.(int F.u) - s^2/(2 beta) ]."""
import numpy as np
from scipy.interpolate import BSpline
from flow import geo
nu=.04
class ModeFun:
    def __init__(s,path,lmax=.05,marg=.05,cut=(200.,290.),brel=.1):
        z=np.load(path);ok=z['lam']<lmax;s.lam=z['lam'][ok];s.c=z['c'][ok].astype(float);s.n=len(s.lam);s.beta=np.maximum(marg-s.lam*(1+brel),marg/2);s.KH=int(z['KH']);s.H=2*s.KH+1;p=s.p=int(z['PD']);kn=np.log(z['rk']);s.t=np.r_[[kn[0]]*p,kn,[kn[-1]]*p];nxi=int(z['nxi']);s.tx=np.r_[[0.]*p,np.linspace(0,1,nxi+1),[1.]*p];s.NX=nxi+p;nx=s.NX-2;s.nx=nx;s.cut=cut;s.R=float(z['rk'][-1])
        s.je=np.r_[-1,np.arange(nx),-1];s.jo=np.r_[0,np.arange(nx),nx-1];s.hk=np.array([0]+[k for k in range(1,s.KH+1) for _ in (0,1)]);s.B=[BSpline(s.t,np.eye(len(s.t)-p-1),p)];s.B+=[s.B[0].derivative(1),s.B[0].derivative(2)];s.C=[BSpline(s.tx,np.eye(s.NX),p)];s.C+=[s.C[0].derivative(1),s.C[0].derivative(2)]
    def chi(s,r): a,b=s.cut;x=np.clip((r-a)/(b-a),0,1);return 1-x**3*(10-15*x+6*x*x)
    def fields(s,r,th):
        """polar (rho,theta) derivatives of psi_i on the tensor points r (n,), th (n,m): dict of arrays (modes, n, m, H)"""
        rho=np.log(r);_,_,_,_,_,_,A,b=geo(rho,0*th);xi=np.clip(np.arcsinh(th/A)/b,0,1);_,tx,txx,tr,trx,trr,_,_=geo(rho,xi);t=1/tx;n,mm=th.shape;D={}
        cr=[np.einsum('qi,fija->fqja',B(rho),s.c,optimize=True) for B in s.B]                                      # (modes, n, nx, H)
        for d1 in range(3):
            full=np.zeros((s.n,n,s.NX,s.H))
            for a in range(s.H): j=s.je if s.hk[a]%2==0 else s.jo;ok=j>=0;full[:,:,ok,a]=cr[d1][:,:,j[ok],a]
            for d2 in range(3-d1): D[d1,d2]=np.stack([np.einsum('mj,fja->fma',s.C[d2](xi[q]),full[:,q],optimize=True) for q in range(n)],1)
        e=lambda a:a[None,:,:,None];P1=D[0,1];o={}
        o['t']=e(t)*P1;o['r']=D[1,0]-e(tr)*o['t'];o['rr']=D[2,0]-2*e(tr*t)*D[1,1]+e(tr**2*t**2)*D[0,2]+e((-tr**2*t**3*txx+(2*tr*t*trx-trr)*t))*P1;o['tt']=e(t*t)*D[0,2]-e(t**3*txx)*P1;o['rt']=e(t)*D[1,1]-e(tr*t**2)*D[0,2]+e(-t**2*trx+tr*t**3*txx)*P1;o['0']=D[0,0];return o
    def __call__(s,rr,tt,H):
        """density F (points, 6H, modes); rr = repeat(r), tt = tile(theta)"""
        r=np.unique(rr);n=len(r);th=tt.reshape(n,-1);F=np.zeros((len(rr),6,H,s.n))
        if r.min()>=min(s.cut[1],s.R): return F.reshape(len(rr),6*H,s.n)
        o=s.fields(r,th);L=(o['rr']+o['tt'])*(nu*s.chi(r)/r**2)[None,:,None,None];L=L.reshape(s.n,len(rr),s.H).transpose(1,2,0);h=min(H,s.H);F[:,0,:h]=L[:,:h];F[:,2,:h]=L[:,:h];return F.reshape(len(rr),6*H,s.n)
