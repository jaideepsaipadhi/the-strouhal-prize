"""915: the modes that define the functionals, made smooth and symmetric.  The modes of modes9.py are quintic splines on 28 angular intervals.  Their vorticity does not vanish on the axis behind and in front of the cylinder,
 as the symmetry demands, and the solutions x_i inherit a layer there.  Here every line r = const is developed in sin n zeta (k even) or cos n zeta (k odd) with a variable zeta that is odd about theta = 0 and theta = pi,
   zeta(theta) = c int_0^theta dt / sqrt(delta^2 + 4 sin^2(t/2)) ,
 and the high n are damped by exp(-(n/N0)^p): p = 8 for k > 0 ; p = 4 (a filter without far ripples) for k = 0, where the modes have a kink on the axis in front of the cylinder.   used by cert9.py (MODE = mode, env SMO = N0, SMO0 = N0 for k = 0)"""
import numpy as np
from scipy.special import ellipkinc,ellipk
def zmap(delta,th):
    """zeta(theta)"""
    m=-4/delta**2;return np.pi/ellipk(m)*ellipkinc(th/2,m)/2*2/1. if False else np.pi*ellipkinc(th/2,m)/ellipk(m)
def zinv(delta,ze):
    """theta(zeta) by Newton steps with bisection as a safeguard"""
    m=-4/delta**2;K=ellipk(m);u=ze*K/np.pi;lo,hi=np.zeros_like(ze),np.full_like(ze,np.pi);th=np.minimum(delta*np.sinh(np.minimum(2/delta*u,50.)),np.pi)
    for _ in range(100):
        f=ellipkinc(th/2,m)-u;hi=np.where(f>0,np.minimum(hi,th),hi);lo=np.where(f<=0,np.maximum(lo,th),lo);t=th-f*2*np.sqrt(1+4/delta**2*np.sin(th/2)**2);t=np.where((t<=lo)|(t>=hi),.5*(lo+hi),t);d=abs(t-th).max();th=t
        if d<1e-15: break
    return th
def deltas(rho,c0=2.8): C=c0*np.exp(-np.asarray(rho)/2);return C/(np.log(24/C)+.7)
def grid(rho,NQ_=512): ze=(np.arange(NQ_)+.5)*np.pi/NQ_;return ze,np.stack([zinv(d,ze) for d in deltas(rho)])
def series(v,ze,odd,nmax):
    """coefficients a_n of the values v (..., lines, NQ)"""
    n=np.arange(nmax+1);F=(np.cos if odd else np.sin)(np.outer(n,ze))*(2/len(ze))
    if odd: F[0]*=.5
    return v@F.T
def evaluate(a,rho,th,odd,N0,p=8.):
    """tapered series at th (lines, nodes)"""
    n=np.arange(a.shape[-1]);T=np.exp(-(n/N0)**p);return np.stack([(a[...,l,:]*T)@(np.cos if odd else np.sin)(np.outer(n,zmap(d,th[l]))) for l,d in enumerate(deltas(rho))],-2)
