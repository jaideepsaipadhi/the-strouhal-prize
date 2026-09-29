"""Rigorous (arb) n≠0 kernel envelopes, t-ball cells [t0,t1] (ratio 1.25) on [1e-9, 3e7].
Non-analytic parts (Re/Im Λ-, |M|^2) via analytic continuation f*(k) = conj(f(conj k)); sign/|k| via split at 0.
Per cell and m in {0,1}: L1 (Carlson-Beurling), L2, Linf, and for m=0: L2y=||yK||_2, L2yy=||y^2K||_2."""
from flint import arb, acb, acb_series, ctx
import math, json, sys
ctx.prec=40
n=int(sys.argv[1]); a=arb(n)*2*arb.pi()/(30*arb('14.0245'))
def conjser(s): return acb_series([c.conjugate() for c in s.coeffs()],prec=4)
def base(k):
    ks=acb_series([k,1],prec=4); L0=(1+4*(ks*ks+acb(0,1)*a)).sqrt(); return ks,L0,(1-L0)/2,(1+L0)/2
def M_ser(name,k,t,side):
    ks,L0,Lm,Lp=base(k); kc=k.conjugate(); ksb,L0b,Lmb,Lpb=base(kc)
    Lmc=conjser(Lmb)             # analytic continuation of conj(Λ-)
    ReL=(Lm+Lmc)/2; ImL=(Lm-Lmc)/(2*acb(0,1)); E=(Lm*t).exp(); I=acb(0,1); s=side
    if name in ('K12','K13'):
        e=(-s*ks*t).exp(); den=I*ks+a*s
        return (I*ks*e/den) if name=='K12' else (s*ks*e/den)
    return {'K1':E,'K2':-I*ks*E/L0,'K3':ks*ks*E/(L0*(Lp+I*a)),'K4':ks*a*E/(L0*(Lp+I*a)),'K5':-I*a*Lp*E/(L0*(Lp+I*a)),
            'K6':ReL/L0*E,'K7':I*ImL/L0*E,'K8':ks*ks*E/(L0*(Lm+I*a)),'K9':ks*a*E/(L0*(Lm+I*a)),
            'K10':I*a*ReL*E/(L0*(Lm+I*a)),'K11':-a*ImL*E/(L0*(Lm+I*a))}[name]
def absq(name,m,j,t,w=None):
    """∫_R |k^m ∂^j M|^2 (a^2+k^2 if w) dk, rigorous upper value"""
    def f(side):
        def g(k,_):
            try:
                h=M_ser(name,k,t,side)[j]*math.factorial(j)*k**m
                hb=(M_ser(name,k.conjugate(),t,side)[j]*math.factorial(j)*k.conjugate()**m).conjugate()
                return h*hb*((w*w+k*k) if w is not None else 1)
            except Exception: return acb('nan')
        return g
    K=K_of(t)
    v=acb.integral(f(1),0,K,rel_tol=1e-5)+acb.integral(f(-1),-K,0,rel_tol=1e-5)
    return v.real
def K_of(t): return 20+60/float(t.lower())
def tail(m,j,t0,K,extra=0):
    # |k|>K: all |g| <= 1e4 (1+k)^2 (crude; denominators >= a^2/2 near 0 only), |e^{Λ- t}| <= e^{(1/2-k)t}; derivatives add (2+t)^j
    return 2*1e8*(2+t0)**(2*j)*(1+K)**(2*m+4+extra)*math.exp((1-2*K)*t0)/t0
def cell(name,t0,t1):
    t=arb((t0+t1)/2,(t1-t0)/2); out={}
    K=K_of(t)
    for m in (0,1):
        A=float(absq(name,m,0,t).upper())+tail(m,0,t0,K); B=float(absq(name,m,1,t).upper())+tail(m,1,t1,K)
        w=1/math.sqrt(t0); C=float(absq(name,m,0,t,w).upper())+tail(m,0,t0,K,2)*(w*w+1)
        out[m]=[math.sqrt(math.sqrt(A*B)), math.sqrt(A/(2*math.pi)), math.sqrt(math.pi/w)*math.sqrt(C)/(2*math.pi)]
        if m==0:
            D=float(absq(name,0,2,t).upper())+tail(0,2,t1,K)
            out[m]+= [math.sqrt(B/(2*math.pi)), math.sqrt(D/(2*math.pi))]
    return {k:[x*(1+1e-9) for x in v] for k,v in out.items()}
if __name__=='__main__':
    names=sys.argv[2:] or ['K1','K2','K3','K4','K5','K6','K7','K8','K9','K10','K11','K12','K13']
    ts=[1e-9*1.25**i for i in range(0,int(math.log(3e7/1e-9)/math.log(1.25))+2)]
    D={'cells':[[ts[i],ts[i+1]] for i in range(len(ts)-1)]}
    for nm in names:
        D[nm]=[cell(nm,ts[i],ts[i+1]) for i in range(len(ts)-1)]; print(nm,flush=True)
        json.dump(D,open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),f'arb_osc_n{n}.json'),'w'))
