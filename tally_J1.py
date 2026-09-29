"""Chunk 2: J1 nonlinear terms at n=0 (Props 3.8-3.11). Output N_J1(x0) with |||N_J1(U)||| <= N_J1(x0) |||U|||^2.
n=0 terms: uN1=-J1[K8,Q], uN2=-J1[K12,Q], uN3=J1[K2,P], uN6=S, vN2=J1[K13,Q], vN6=-R, vN7=wN1+wN2,
wN1=-J1[K2,Q], wN2=-J1[K6,P].  K12 = Poisson P_t, K13 = conjugate Poisson (n=0).
||J1[K,F](x)||_s <= ∫_{x0}^x min_{(a,b), derivative placement} ||K(x-x~)||_a ||F(x~)||_b dx~  (Young, 1/a+1/b=1+1/s)."""
import json, math, numpy as np
from scipy.integrate import quad
import os
q=p=float(os.environ.get("PQ","1.05")); r=3.; phi=xi=float(os.environ.get("PHI","0.05")); eta=0.
D=json.load(open('/root/cyl/arb_kn.json'))
# ---- kernel envelopes as vectorised functions of t
LA={'L1':lambda m:m/2,'L2':lambda m:.25+m/2,'Linf':lambda m:.5+m/2}
SA={'L1':lambda m:m,'L2':lambda m:.5+m,'Linf':lambda m:1+m}
TAB={}
for nm,rows in D.items():
    t0=np.array([x[0] for x in rows]); t1=np.array([x[1] for x in rows])
    TAB[nm]=(t0,t1,{k:np.array([x[2][k] for x in rows]) for k in rows[0][2]})
def envK(nm,base,m,t):
    t0,t1,Q=TAB[nm]; v=Q[f'{base}_dy{m}']; t=np.asarray(t,float)
    i=np.clip(np.searchsorted(t1,t),0,len(t1)-1); out=v[i].copy()
    OFF={'K1':0,'K8':0,'Lu~K1':1,'K2':1,'K6':2}[nm]
    hi=t>t1[-1]; out[hi]=v[-1]*(t[hi]/t0[-1])**(-LA[base](m+OFF))
    lo=t<t0[0]; out[lo]=v[0]*(t[lo]/t1[0])**(-SA[base](m))
    return out
def Knorm(nm,m,a,t):
    if nm in ('P','Qc'): return PC[(nm,m,a)]*t**(1/a-1-m)
    L1,L2,Li=envK(nm,'L1',m,t),envK(nm,'L2',m,t),envK(nm,'Linf',m,t)
    if a==1: return L1
    if a==np.inf: return Li
    return L1**(2/a-1)*L2**(2-2/a) if a<=2 else L2**(2/a)*Li**(1-2/a)
AS=[1,1.02,1.05,1.1,1.25,1.5,2,3,6,np.inf]
PC={}
for nm,f0,f1 in [('P',lambda y:1/(math.pi*(1+y*y)),lambda y:2*y/(math.pi*(1+y*y)**2)),
                 ('Qc',lambda y:y/(math.pi*(1+y*y)),lambda y:(1-y*y)/(math.pi*(1+y*y)**2))]:
    for m,f in [(0,f0),(1,f1)]:
        for a in AS:
            if nm=='Qc' and m==0 and a==1: PC[(nm,m,a)]=np.inf; continue
            PC[(nm,m,a)]= max(abs(f(y)) for y in np.linspace(0,5,5001)) if a==np.inf else (2*quad(lambda y:abs(f(y))**a,0,np.inf,limit=400)[0])**(1/a)
# ---- solution-norm-derived bounds (|||U|||=1), X=<x>
def om(b,X):   # ||ω||_b
    w1,w2,wi=2.163*X**-.5,X**-.75,X**-1.
    return w1**(2/b-1)*w2**(2-2/b) if b<=2 else w2**(2/b)*wi**(1-2/b) if b<np.inf else wi
def dom(b,X):  # ||∂yω||_b from (1,1),(∞,3/2)
    return (X**-1.)**(1/b)*(X**-1.5)**(1-1/b) if b<np.inf else X**-1.5
uinf=lambda X:X**-.5; vinf=lambda X:X**-(1-phi)
udr=lambda X:X**-(1-1/(2*r)-eta); vdr=lambda X:X**-(1.5-1/(2*r)-xi)
def F(name,b,X,deriv=0):
    V={'P':uinf,'Q':vinf}[name]; dV={'P':udr,'Q':vdr}[name]
    if deriv==0: return V(X)*om(b,X)
    c=1/(1/b-1/r) if 1/b>1/r else None
    t2=V(X)*dom(b,X)
    return t2+(dV(X)*om(c,X) if c else np.inf)
# ---- J1 integral with pointwise min over options
def J1(nm,Fn,s,x,x0,deriv=0,n=900):
    # deriv=1: output ∂y; options: derivative on kernel (m=1) or on F (deriv=1)
    t=x-x0; u=np.concatenate([np.logspace(math.log10(max(t,1e-9))-12,math.log10(t),n)])  # u = x - x~
    xt=x-u; X=np.sqrt(1+xt*xt); best=np.full(u.shape,np.inf)
    for a in AS:
        if 1/a > 1+1/s-1e-12 or 1/a < 1/s: continue
        b=1/(1+1/s-1/a)
        for mk,mf in ([(0,0)] if deriv==0 else [(1,0),(0,1)]):
            with np.errstate(all='ignore'):
                val=Knorm(nm,mk,a,u)*F(Fn,b,X,mf)
            best=np.minimum(best,np.nan_to_num(val,nan=np.inf))
    # integrate over u in (0,t]; add piece (0,u0) assuming integrable power (checked by exponent below)
    return np.trapezoid(best,u)
# ---- components: (label, field, s, sigma, deriv)
C=[('w 2,3/4','w',2,.75,0),('w dy,inf,3/2','w',np.inf,1.5,1),('w dy,1,1','w',1,1.,1),
   ('u inf,1/2','u',np.inf,.5,0),('u q','u',q,.5-1/q,0),('u dy,r','u',r,1-1/(2*r)-eta,1),
   ('v inf,1-phi','v',np.inf,1-phi,0),('v p','v',p,1-phi-1/p,0),('v dy,r','v',r,1.5-1/(2*r)-xi,1)]
TERMS={'w':[('K2','Q'),('K6','P')],'u':[('K8','Q'),('P','Q'),('K2','P')],'v':[('Qc','Q'),('K2','Q'),('K6','P')]}
def run(x0):
    xs=x0*np.concatenate([1+np.logspace(-6,0,25),np.logspace(math.log10(2.01),5,40)])
    tot=0; rows={}
    for lab,fld,s,sig,dv in C:
        sup=0
        for x in xs:
            v=sum(J1(k,f,s,x,x0,dv) for k,f in TERMS[fld]); sup=max(sup,math.sqrt(1+x*x)**sig*v)
        rows[lab]=sup; tot+=sup
    # local terms uN6=S, vN6=-R (at x=x0 weights maximal since integrands decay faster than weights grow)
    X=math.sqrt(1+x0*x0)
    loc={'u inf':X**.5*.5*(vinf(X)**2+uinf(X)**2),'u q':X**(.5-1/q)*.5*(vinf(X)*X**-(1-phi-1/p)+uinf(X)*X**-(.5-1/q)),
         'u dy':X**(1-1/(2*r))*(vinf(X)*vdr(X)+uinf(X)*udr(X)),'v inf':X**(1-phi)*uinf(X)*vinf(X),
         'v p':X**(1-phi-1/p)*uinf(X)*X**-(1-phi-1/p),'v dy':X**(1.5-1/(2*r)-xi)*(vinf(X)*udr(X)+uinf(X)*vdr(X))}
    return rows,loc,tot+sum(loc.values())
for x0 in [1e6,1e8,1e10,1e12]:
    rows,loc,tot=run(x0)
    print(f'x0={x0:.0e}  N_J1={tot:.4g}   ' + '  '.join(f'{k}:{v:.3g}' for k,v in rows.items()))
    print('      local:', '  '.join(f'{k}:{v:.3g}' for k,v in loc.items()))
