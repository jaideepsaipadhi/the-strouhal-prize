"""Rigorous (arb, t-balls) raw quantities for n=0 kernels M = g(k) e^{Λ-(k) t}:
  Q[m][j] = || k^m ∂k^j M ||_{L2(R,dk)}   (m,j in 0..2)      I1[m] = ∫_R |k^m M| dk  (via Cauchy-Schwarz with weight a^2+k^2)
Valid for EVERY t in each cell [t0,t1] (t is an arb ball). Cells: t in [1e-3, 1e4], ratio 1.25."""
from flint import arb, acb, acb_series, ctx
import math, json, sys
ctx.prec = 60
G = {'K1': lambda ks,L0,Lm,Lp: acb_series([1],prec=4), 'Lu~K1': lambda ks,L0,Lm,Lp: -ks/Lp,
     'K2': lambda ks,L0,Lm,Lp: ks/L0, 'K6': lambda ks,L0,Lm,Lp: Lm/L0, 'K8': lambda ks,L0,Lm,Lp: -(1+L0)/(2*L0),
     'LpK1': lambda ks,L0,Lm,Lp: Lp}
def ser(name,k,t):
    ks=acb_series([k,1],prec=4); L0=(1+4*ks*ks).sqrt(); Lm=(1-L0)/2; Lp=(1+L0)/2
    return G[name](ks,L0,Lm,Lp)*(Lm*t).exp()
def integ(f,K):
    def ff(k,_):
        try: return f(k)
        except (ValueError,ZeroDivisionError): return acb('nan')
    return 2*acb.integral(ff,0,K).real
def cell(name,t0,t1):
    t=arb((t0+t1)/2,(t1-t0)/2); K=1+60/t0+14; tt=t1
    out={'Q':[[0]*3 for _ in range(3)],'I1':[0]*3}
    for m in range(3):
        for j in range(3):
            v=integ(lambda k:(ser(name,k,t)[j]*math.factorial(j)*k**m)**2,K)
            # tail k>K: |k^m ∂^j M| <= 40^j (1+t)^{2j} (1+k)^{m+1} e^{(1/2-k)t} (crude, all kernels incl. LpK1)
            tail=2*1600**j*(1+tt)**(4*j)*(1+K)**(2*m+2)*math.exp((1-2*K)*t0)/t0
            out['Q'][m][j]=math.sqrt(float(v.upper())+tail)*(1+1e-12)
        a=1/math.sqrt(t0)
        v=integ(lambda k:(ser(name,k,t)[0]*k**m)**2*(a*a+k*k),K)
        tail=2*(1+K)**(2*m+4)*math.exp((1-2*K)*t0)/t0
        out['I1'][m]=math.sqrt(math.pi/a)*math.sqrt(float(v.upper())+tail)*(1+1e-12)
    return out
if __name__=='__main__':
    ts=[1e-3*1.25**i for i in range(0,73)]
    D={}
    for nm in (sys.argv[1:] or list(G)):
        D[nm]=[(ts[i],ts[i+1],cell(nm,ts[i],ts[i+1])) for i in range(len(ts)-1)]; print(nm,'done',flush=True)
    json.dump(D,open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'arb_q.json'),'w'))
