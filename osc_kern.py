"""n != 0 kernel envelopes (quadrature, MEASURED level) for van Baalen's K1..K13 at fixed nτ.
Stores per t: L1 (Carlson-Beurling), L2, Linf for ∂y^m K, m=0,1."""
import numpy as np, math, json, sys
from scipy.integrate import quad
tau=2*math.pi/(30*14.0245)
def syms(n):
    a=n*tau
    def base(k):
        L0=np.sqrt(1+4*(k*k+1j*a)); Lm=(1-L0)/2; Lp=(1+L0)/2; return L0,Lm,Lp
    def S(name):
        def f(k,t):
            L0,Lm,Lp=base(k); E=np.exp(Lm*t); s=np.sign(k) if k!=0 else 1.
            return {'K1':E,'K2':-1j*k*E/L0,'K3':k*k*E/(L0*(Lp+1j*a)),'K4':k*a*E/(L0*(Lp+1j*a)),
                    'K5':-1j*a*Lp*E/(L0*(Lp+1j*a)),'K6':Lm.real/L0*E,'K7':1j*Lm.imag/L0*E,
                    'K8':k*k*E/(L0*(Lm+1j*a)),'K9':k*a*E/(L0*(Lm+1j*a)),'K10':1j*a*Lm.real*E/(L0*(Lm+1j*a)),
                    'K11':-a*Lm.imag*E/(L0*(Lm+1j*a)),'K12':1j*k*np.exp(-abs(k)*t)/(1j*k+a*s),
                    'K13':abs(k)*np.exp(-abs(k)*t)/(1j*k+a*s)}[name]
        return f
    return S
NAMES=['K1','K2','K3','K4','K5','K6','K7','K8','K9','K10','K11','K12','K13']
def norms(f,t,m):
    K=60/min(t,1)+20; w=1/math.sqrt(max(t,1e-12)); pts=sorted(set([0,w,-w,min(K/2,10*w),-min(K/2,10*w)]))
    def I(g):
        tot=0
        for lo,hi in [(-K,0),(0,K)]:
            ps=[p for p in pts if lo<p<hi]
            tot+=quad(g,lo,hi,points=ps or None,limit=800,epsabs=0,epsrel=1e-7)[0]
        return tot
    h=1e-4
    M=lambda k:f(k,t)*k**m
    A=I(lambda k:abs(M(k))**2); B=I(lambda k:abs((M(k+h)-M(k-h))/(2*h))**2) if True else 0
    C=I(lambda k:abs(M(k)))
    D=I(lambda k:abs((M(k+h)-2*M(k)+M(k-h))/(h*h))**2) if m==0 else 0.
    return math.sqrt(math.sqrt(A*B)), math.sqrt(A/(2*math.pi)), C/(2*math.pi), math.sqrt(B/(2*math.pi)), math.sqrt(D/(2*math.pi))
if __name__=='__main__':
    n=int(sys.argv[1]) if len(sys.argv)>1 else 1
    S=syms(n); RT=float(__import__("os").environ.get("RT","1.1")); ts=1e-6*RT**np.arange(0,int(math.log(3e7/1e-6)/math.log(RT))+1)
    out={'t':ts.tolist()}
    for nm in NAMES:
        f=S(nm); out[nm]={m:[norms(f,t,m) for t in ts] for m in (0,1)}; print(nm,flush=True)
    json.dump(out,open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),f'osc_kern_n{n}.json'),'w'))
