"""Kernel envelopes, rigorous for ALL t>0:
  t in [1e-3,1e4]: arb t-ball cells (arb_q.json);  t >= 1e4: explicit large-t formula;  t <= 1e-3: explicit small-t formula.
Formulas are sums of monomials c*t^s (Mono); on any interval the sup of a monomial is at an endpoint.
Bounds used (L0 = sqrt(1+4k^2) >= max(1,2|k|)):  Λ- = -2k^2/(1+L0);  Λ- <= -k^2/(1+|k|);  Λ- <= 1/2-|k|;
  Λ-' = -2k/L0, |Λ-'| <= min(2|k|,1);  Λ-'' = -2/L0^3, |Λ-''| <= 2.
  g-bounds (|k|<=1 branch 'lo', all-k branch 'all'), each |g^{(i)}| <= Σ c|k|^p:"""
import json, math
from math import gamma, sqrt, pi
GB={ # name: {'lo':[g,g',g''], 'all':[g,g',g'']} as lists of (c,p)
 'K1':  {'lo':[[(1,0)],[],[]],                 'all':[[(1,0)],[],[]]},
 'K2':  {'lo':[[(1,1)],[(1,0)],[(12,1)]],      'all':[[(.5,0)],[(1,0)],[(3,0)]]},
 'K6':  {'lo':[[(1,2)],[(2,1)],[(8,0)]],       'all':[[(.5,0)],[(1,0)],[(8,0)]]},
 'K8':  {'lo':[[(1,0)],[(2,1)],[(8,0)]],       'all':[[(1,0)],[(1,0)],[(8,0)]]},
 'Lu~K1':{'lo':[[(1,1)],[(3,0)],[(20,0)]],     'all':[[(1,0)],[(3,0)],[(20,0)]]},
 'LpK1':{'lo':[[(2,0)],[(2,1)],[(2,0)]],       'all':[[(1,0),(1,1)],[(1,0)],[(2,0)]]},
}
class Mono:
    def __init__(s,terms=()): s.t=[(c,a) for c,a in terms if c!=0]
    def __add__(s,o): return Mono(s.t+o.t)
    def __mul__(s,o):
        if isinstance(o,(int,float)): return Mono([(c*o,a) for c,a in s.t])
        return Mono([(c1*c2,a1+a2) for c1,a1 in s.t for c2,a2 in o.t])
    __rmul__=__mul__
    def pw(s,th):   # (Σ)^th <= Σ c^th z^{a th} for 0<=th<=1
        assert 0<=th<=1+1e-12; return Mono([(c**th,a*th) for c,a in s.t])
    def ev(s,z): return sum(c*z**a for c,a in s.t)
    def sup(s,z1,z2):
        tot=0.
        for c,a in s.t:
            try: tot+=c*max(z1**a,z2**a)
            except OverflowError: return math.inf
        return tot
    def supfrom(s,z1): return sum(c*z1**a for c,a in s.t) if all(a<=1e-12 for c,a in s.t) else math.inf
    def integ(s,z1,z2):  # ∫_{z1}^{z2}, z2 may be inf
        tot=0
        for c,a in s.t:
            if abs(a+1)<1e-12: tot+= c*(math.log(z2/z1) if z2<math.inf else math.inf)
            elif z2==math.inf: tot+= (c*z1**(a+1)/(-a-1)) if a<-1 else math.inf
            else: tot+= c*(z2**(a+1)-z1**(a+1))/(a+1)
        return tot
    def maxexp(s): return max(a for c,a in s.t) if s.t else -math.inf
def _chain(name,br,m,j):
    """bound |∂k^j (k^m g e^{Λ- t})| <= Σ c |k|^p t^s * E(k,t); returns list of (c,p,s)"""
    g=GB[name][br]; dl=[(2,1)] if br=='lo' else [(1,0)]; ddl=[(2,0)]
    def hder(i):  # |(k^m g)^{(i)}|
        out=[]
        for l in range(i+1):
            if l>m: continue
            cm=math.comb(i,l)*math.factorial(m)//math.factorial(m-l)
            for c,p in g[i-l]: out.append((cm*c,p+m-l))
        return out
    h0,h1,h2=hder(0),hder(1),hder(2)
    mul=lambda A,B,s: [(c1*c2,p1+p2,s) for c1,p1 in A for c2,p2 in B]
    if j==0: return [(c,p,0) for c,p in h0]
    if j==1: return [(c,p,0) for c,p in h1]+mul(h0,dl,1)
    if j==2:
        dl2=[(c1*c2,p1+p2) for c1,p1 in dl for c2,p2 in dl]
        return [(c,p,0) for c,p in h2]+[(2*c,p,s) for c,p,s in mul(h1,dl,1)]+mul(h0,ddl,1)+mul(h0,dl2,2)
def Qlarge(name,m,j):   # ||k^m ∂^j M||_{L2(R)} for t>=1e4, as Mono in t (Minkowski; |k|<=1 with e^{-k^2 t/2}; |k|>1 part < 1e-300)
    return Mono([(c*sqrt(gamma(p+.5)),s-(p+.5)/2) for c,p,s in _chain(name,'lo',m,j)]+[(1e-300,-10)])
def I1large(name,m):
    return Mono([(c*gamma((p+1)/2)*2**((p+1)/2),-(p+1)/2) for c,p,s in _chain(name,'lo',m,0)]+[(1e-300,-10)])
E0=math.exp(1e-3)
def Qsmall(name,m,j):   # t<=1e-3: e^{Λ- t} <= e^{t/2} e^{-|k| t};  ∫|k|^{2p} e^{t-2|k|t} = 2 e^t Γ(2p+1)/(2t)^{2p+1}
    return Mono([(c*sqrt(2*E0*gamma(2*p+1)/2**(2*p+1)),s-(p+.5)) for c,p,s in _chain(name,'all',m,j)])
def I1small(name,m):
    return Mono([(c*2*sqrt(E0)*gamma(p+1),-(p+1)) for c,p,s in _chain(name,'all',m,0)])
ARB=json.load(open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'arb_q.json')))
TLO,THI=ARB['K1'][0][0],ARB['K1'][-1][1]
S2P=sqrt(2*pi)
# ---- derived quantity from raw (Q,I1): returns function of raw getters
def qty(kind,m):
    """kind: 'L1','L2','Linf','L2y','L2yy','L1y' for ∂y^m K:  ||K||_1<=sqrt(Q0 Q1); ||K||_2=Q0/√2π; ||K||_∞<=I1/2π;
       ||yK||_2=Q1/√2π; ||y^2K||_2=Q2/√2π; ||yK||_1<=sqrt(Q1 Q2)"""
    return {'L1':lambda Q,I:(Q[m][0]*Q[m][1]).pw(.5) if isinstance(Q[m][0],Mono) else sqrt(Q[m][0]*Q[m][1]),
            'L2':lambda Q,I:Q[m][0]*(1/S2P),'Linf':lambda Q,I:I[m]*(1/(2*pi)),
            'L2y':lambda Q,I:Q[m][1]*(1/S2P),'L2yy':lambda Q,I:Q[m][2]*(1/S2P),
            'L1y':lambda Q,I:(Q[m][1]*Q[m][2]).pw(.5) if isinstance(Q[m][1],Mono) else sqrt(Q[m][1]*Q[m][2])}[kind]
_cache={}
def Kmono(name,kind,m,regime):
    key=(name,kind,m,regime)
    if key not in _cache:
        Qf,If=(Qlarge,I1large) if regime=='large' else (Qsmall,I1small)
        Q=[[Qf(name,mm,j) for j in range(3)] for mm in range(3)]; I=[If(name,mm) for mm in range(3)]
        _cache[key]=qty(kind,m)(Q,I)
    return _cache[key]
def Ksup(name,kind,m,t1,t2):
    """rigorous sup over t in [t1,t2] (0<t1<=t2<=inf) of the kernel quantity"""
    v=0.
    if t2>THI:
        a=max(t1,THI); M=Kmono(name,kind,m,'large'); v=max(v,M.supfrom(a) if t2==math.inf else M.sup(a,t2))
    if t1<TLO:
        b=min(t2,TLO); M=Kmono(name,kind,m,'small'); v=max(v,M.sup(t1,b))
    if t2>=TLO and t1<=THI:
        for c0,c1,R in ARB[name]:
            if c1>=t1 and c0<=t2:
                v=max(v,qty(kind,m)(R['Q'],R['I1']))
    return v
def Kinterp(name,m,a,t1,t2):   # sup ||∂y^m K||_a over [t1,t2], a in [1,inf]
    if a==1: return Ksup(name,'L1',m,t1,t2)
    if a==math.inf: return Ksup(name,'Linf',m,t1,t2)
    if a<=2: return Ksup(name,'L1',m,t1,t2)**(2/a-1)*Ksup(name,'L2',m,t1,t2)**(2-2/a)
    return Ksup(name,'L2',m,t1,t2)**(2/a)*Ksup(name,'Linf',m,t1,t2)**(1-2/a)
def Kinterp_mono(name,m,a,regime):
    L1,L2,Li=(Kmono(name,k,m,regime) for k in ('L1','L2','Linf'))
    if a==1: return L1
    if a==math.inf: return Li
    if a<=2: return L1.pw(2/a-1)*L2.pw(2-2/a)
    return L2.pw(2/a)*Li.pw(1-2/a)
if __name__=='__main__':
    for nm in ['K1','K6','K2']:
        for kind,m in [('L1',0),('L2',0),('Linf',1)]:
            print(nm,kind,m,' arb@[5e3,1e4]:',f"{Ksup(nm,kind,m,5e3,9.9e3):.4g}",' formula@1e4:',f"{Kmono(nm,kind,m,'large').ev(1e4):.4g}",
                  ' arb@1e-3:',f"{Ksup(nm,kind,m,1e-3,1.2e-3):.4g}",' small@1e-3:',f"{Kmono(nm,kind,m,'small').ev(1e-3):.4g}")
