"""916: guaranteed distance between the orbit of 914 and the cell polynomials of cell3.py (fa.c).     env as for rig9.py (M, MESH, FILES, ENDS, WAKE, GEOC), FASO"""
import os,sys,ctypes;HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE+'/../a908')
import numpy as np
_k=os.environ.pop('KM',None)                                                     # (KM means something else in cell2.py)
import rig9
if _k is not None: os.environ['KM']=_k
from rig9 import Orbit,m,ptr,P_,RH,KM,s_
from numpy.polynomial.legendre import leggauss,legvander
_fa=ctypes.CDLL(os.environ.get('FASO','/tmp/w916/fa.so'))
def supconst(n,d):
    """K(d,n) = sup { |p(x)| : deg p <= d , |p| <= 1 at the n Gauss points , |x| <= 1 }  (upper bound: the largest value on a grid of linear functionals found by linear programming, times 1.01)"""
    from scipy.optimize import linprog
    g=leggauss(n)[0];A=legvander(g,d);b=0.
    for x in np.r_[1.,np.linspace(.8,1,21)[:-1]]:
        r=linprog(np.ones(2*n),A_eq=np.c_[A.T,-A.T],b_eq=legvander(np.array([x]),d)[0],bounds=(0,None),method='highs');b=max(b,r.fun)
    return 1.01*b
DD=np.arange(3,m,dtype=np.int32)
_unc={}
def uniform(x0,x1,th,nF):
    """far out the uniform stream is treated by itself.  Fields 0, 1 of  Psi = r sin(theta):  sin(theta)/r , cos(theta)/r .  -> Legendre coefficients (long double) of their interpolants at nF x nF Gauss points ; bound of the interpolation error on the cells (all sums of positive terms, with a factor 1.01)"""
    L=np.longdouble;g=_gaussL(nF);nc=len(th)-1;h1=L(x1)-L(x0);th=np.asarray(th,L);r=np.exp(L(x0)+h1*(g+1)/2);c=np.zeros((nc,2,nF,nF),L);e=np.zeros((nc,2))
    P=np.ones((nF,nF),L);P[1]=g
    for i in range(2,nF): P[i]=((2*i-1)*g*P[i-1]-(i-1)*P[i-2])/L(i)
    dP=nF*(g*((2*nF-1)*g*P[nF-1]-(nF-1)*P[nF-2])/L(nF)-P[nF-1])/(g*g-1);w=2/((1-g*g)*dP*dP);V=P*w*(2*np.arange(nF,dtype=L)[:,None]+1)/2                                       # discrete orthogonality of the Legendre polynomials at the Gauss points
    if nF not in _unc: y=np.linspace(-1,1,4001);_unc[nF]=1.01*max(np.abs(np.array([np.prod([(y-b)/(a-b) for b in np.delete(g.astype(float),i)],0) for i,a in enumerate(g.astype(float))])).sum(0))
    lam=_unc[nF];Rs=np.geomspace(2,400,60);bd=lambda M:float(np.min(2*M(Rs)*Rs**(-(nF-1.))/(Rs-1)));a_=float(h1)/2;e1=bd(lambda R:np.exp(a_*((R+1/R)/2+1)))/float(np.exp(L(x0)))                         # e^{-rho} , relative to 1/r at the inner edge
    for n in range(nc):
        t=th[n]+(th[n+1]-th[n])*(g+1)/2;b_=float(th[n+1]-th[n])/2;e2=bd(lambda R:np.cosh(b_*(R-1/R)/2))/float(np.exp(L(x0)))
        for q,f in enumerate((np.sin(t),np.cos(t))): c[n,q]=np.einsum('ai,i,bj,j->ab',V,1/r,V,f);e[n,q]=1.01*((1+lam)*e1+lam*(1+lam)*e2)+1e-17*lam*lam/float(np.exp(L(x0)))
    return c,e
def _gaussL(n):
    x=np.polynomial.legendre.leggauss(n)[0].astype(np.longdouble)
    for _ in range(3):
        a,b=np.ones_like(x),x.copy()
        for k in range(1,n): a,b=b,((2*k+1)*x*b-k*a)/np.longdouble(k+1)
        x=x-b/(n*(x*b-a)/(x*x-1))
    return x
RUNI=float(os.environ.get('RUNI','3e5'))                                         # from this radius on the uniform stream is split off
class FlowErr:
    def __init__(s,rmax,files=None,like=None):
        """files: only these parts of the orbit ; like: another object with the same mesh (its tables are used)"""
        rk=np.load(os.environ['MESH']);kn=np.log(rk);kn=kn[:int(np.searchsorted(rk,rmax*(1+1e-9)))+2];ends={int(p.split(':')[0]):float(p.split(':')[1]) for p in os.environ['ENDS'].split(',')}
        for k in ends: ends[k]=float(rk[int(np.argmin(abs(rk-ends[k])))])
        s.O=Orbit(files or os.environ['FILES'].split(','),kn,ends);s.kn=kn
        if like is None: s.O.geometry(os.environ.get('GEOC'));s.K2=np.array([supconst(m,int(d))**2 for d in DD])
        else: s.O.T=like.O.T;s.K2=like.K2
    def __call__(s,x0,x1,th,cf):
        """x0,x1: ln r of the strip ; th: angular knots ; cf: (cells,7,2KM+1,nF,nF) Legendre coefficients.  -> (cells,7): bound of the sum over the harmonics of the amplitudes of the difference ; and of the fields themselves"""
        O=s.O;e0=int(np.searchsorted(s.kn,x0+1e-12,side='right')-1);e1=int(np.searchsorted(s.kn,x1-1e-12,side='left'));n=e1-e0;c=slice(e0,e1);RT,EA,EL,SA,CA,MR,MA,S2,C2,XT,RHO,MX,MP=[np.ascontiguousarray(a[c]) for a in O.T];PQ=np.ascontiguousarray(O.wk.PQ.astype(float));gi,gd,keep=[],[],[]
        assert e0>=0 and e1<=O.NE;un=None;cf0=cf;K0=(cf.shape[2]-1)//2
        if np.exp(x0)>=RUNI:                                                     # the explicit part is  r sin(theta) + rest
            r_=1/np.sqrt(np.asarray(RT[...,0],np.longdouble))[...,None];assert np.abs(XT[...,:2]/r_-1).max()<1e-15                        # f(r) = r - 3 r^-3 + 2 r^-5 (geo914.Wk.tab)
            un,eu=uniform(x0,x1,th,cf.shape[-1]);XT,MX=XT.copy(),MX.copy();XT[...,0]=-3*r_[...,0]**-3+2*r_[...,0]**-5;XT[...,1]=9*r_[...,0]**-3-10*r_[...,0]**-5;MX[...,0]=MX[...,1]=MX[...,2];cf=np.array(cf,np.longdouble);cf[:,:2,0]-=un;cf=cf.astype(float)
        for g in O.G:
            q=[g['comp'],np.ascontiguousarray(g['i0'][c])]+[g['D'][a-b,b] for a in range(5) for b in range(a+1)]+[np.ascontiguousarray(v[c]) for v in g['BR']+g['XR']]+g['BX']+g['XX']+[g['jx']]+[g['DE'][a-b,b] for a in range(5) for b in range(a+1)];keep.append(q);gi+=[len(g['comp']),g['NR'],g['NX'],0];gd+=[v.ctypes.data for v in q]
        gi=np.array(gi,np.int64);gd=(P_*len(gd))(*gd);nc,NC,nF=len(th)-1,2*KM+1,cf.shape[-1];cf=np.ascontiguousarray(cf,dtype=float);th=np.ascontiguousarray(th,dtype=float);err=np.zeros((nc,7));ei=np.zeros((nc,7,len(DD)));am=np.zeros((nc,7));i=ctypes.c_int;d=ctypes.c_double;kn=np.ascontiguousarray(s.kn[e0:e1+1]);rh=np.array(RH);sn=np.ascontiguousarray(s_,dtype=float)
        _fa.fablock(i(m),i(O.nxi),i(n),i(len(O.G)),ptr(gi),gd,ptr(RT),ptr(XT),ptr(RHO),ptr(PQ),ptr(MX),ptr(MP),ptr(O.ME),i(len(rh)),ptr(rh),ptr(MR),ptr(MA),i(O.wk.nlow),ptr(kn),ptr(sn),d(x0),d(x1),i(nc),ptr(th),i(nF),ptr(cf),ptr(err),ptr(ei),ptr(am),i(len(DD)),ptr(DD))
        s.raw=(err,ei);f=lambda a:(s.K2*a[:,:,None]+(1+s.K2)*ei).min(2);
        if un is None: return f(err)*(1+1e-9)+1e-14*am,f(am)
        ab=np.abs(cf0[:,:2,0]).sum((2,3)).astype(float);e_=f(err)*(1+1e-9)+1e-14*am;e_[:,:2]+=eu+1e-14*ab;a_=f(am);a_[:,:2]+=ab;return e_,a_                                      # (1e-14: rounding, also in the evaluation of the polynomials)
def coef(BF):
    """nodal values (7,K+1,nF,cells,nF) at Gauss points, complex harmonics -> Legendre coefficients (cells,7,2KM+1,nF,nF) of the real time components"""
    nF=BF.shape[2];V=np.linalg.inv(legvander(leggauss(nF)[0],nF-1));C=np.einsum('ai,bj,fkicj->cfkab',V,V,BF,optimize=True);o=np.zeros(C.shape[:2]+(2*KM+1,nF,nF));o[:,:,0]=C[:,:,0].real
    for k in range(1,C.shape[2]): o[:,:,2*k-1],o[:,:,2*k]=2**.5*C[:,:,k].real,-2**.5*C[:,:,k].imag
    return o
