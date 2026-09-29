"""Chunk 1: explicit C1 for the LINEAR terms at n=0 (steady), van Baalen (2.1), norm (1.15).
Params: beta=2, p=q=1.05, r=3, phi=xi=0.05, eta=0.  x0 in paper units.
Kernel envelopes: arb_kn.json (rigorous on t in [1e-3,1e4]); outside: power-law extension (end-range lemma).
Sup over x is taken on a dense log grid (not interval-rigorous in x)."""
import json, math, numpy as np
P=dict(q=1.05,p=1.05,r=3.,phi=0.05,xi=0.05,eta=0.)
q,p,r,phi,xi,eta=[P[k] for k in 'q p r phi xi eta'.split()]
D=json.load(open('/root/cyl/arb_kn.json'))
LA={'L1_dy0':0,'L1_dy1':.5,'L1_dy2':1,'L2_dy0':.25,'L2_dy1':.75,'L2_dy2':1.25,'Linf_dy0':.5,'Linf_dy1':1,'Linf_dy2':1.5,
    'L2_rho2':-.75,'L2_rho1':-.25,'L2_dy_rho2':-.25}
SA={'L1_dy0':0,'L1_dy1':1,'L1_dy2':2,'L2_dy0':.5,'L2_dy1':1.5,'L2_dy2':2.5,'Linf_dy0':1,'Linf_dy1':2,'Linf_dy2':3,
    'L2_rho2':0,'L2_rho1':0,'L2_dy_rho2':0}
def env(name,qty,t):
    rows=D[name]
    if t>=rows[-1][1]: t0,t1,Q=rows[-1]; return Q[qty]*(t/t0)**(-LA[qty]) if LA[qty]>0 else Q[qty]*(t/t0)**(-LA[qty])
    if t<rows[0][0]: t0,t1,Q=rows[0]; return Q[qty]*(t/t1)**(-SA[qty])
    for t0,t1,Q in rows:
        if t0<=t<=t1: return Q[qty]
def Lr(name,m,t,s):   # L^s via interpolation
    a=env(name,f'L2_dy{m}',t); b=env(name,f'Linf_dy{m}',t); c=env(name,f'L1_dy{m}',t)
    if s>=2: return a**(2/s)*b**(1-2/s)
    return c**(2/s-1)*a**(2-2/s)
L1K=max(Q['L1_dy0'] for _,_,Q in D['K1'])          # sup_t ||K1(t)||_1
HP=math.sqrt(3)*(1+1.0391)                          # ||L~u||_{L^3} (Pichorides * (1+||κ_{1-h}||_1))
PQ=0.3045; dPs=0.2460                               # ||P_1||_{q'}, ||∂yP_1||_s (1/s=1+1/r-1/q)
def data(X0):
    return dict(W2=X0**-.75,Wr2=X0**.25,Wr1=X0**-.25,Wdinf=X0**-1.5,Wd1=X0**-1,Wd2=X0**-1.25,W1=2.163*X0**-.5,
      WI1=2.163,Wy1=2.163,Winf=X0**-1,WIinf=1.082*X0**-.5,Wdr=X0**-(1.5-1/(2*r)),Wr=(X0**-.75)**(2/r)*(X0**-1)**(1-2/r),
      Ninf=X0**-.5,Nq=X0**-(.5-1/q),Ndr=X0**-(1-1/(2*r)-eta),Hinf=X0**-(1-phi),Hp=X0**-(1-phi-1/p),Hdr=X0**-(1.5-1/(2*r)-xi))
def comps(x,x0):
    X=math.sqrt(1+x*x); X0=math.sqrt(1+x0*x0); t=x-x0; d=data(X0); R2=(x>=2*x0)
    e=lambda qty,m=None: env('K1',qty,max(t,1e-12))
    K1w2 = min(L1K*d['W2'], e('L2_dy1')*d['WI1']) if R2 else L1K*d['W2']
    K1dw2= min(L1K*d['Wd2'], e('L2_dy2')*d['WI1']) if R2 else L1K*d['Wd2']
    out={}
    out['w  2,3/4']      = X**.75*K1w2
    out['w  rho2,2,-1/4']= X**-.25*((2*e('L2_rho1')+e('L2_dy_rho2'))*d['WI1']+2*e('L2_rho1')*d['Wy1']+L1K*d['Wr2'])
    out['w  dy,inf,3/2'] = X**1.5*(min(L1K*d['Wdinf'], e('Linf_dy2')*d['WI1']) if R2 else L1K*d['Wdinf'])
    out['w  dy,1,1']     = X*(min(L1K*d['Wd1'], e('L1_dy2')*d['WI1']) if R2 else L1K*d['Wd1'])
    uinf_a=math.sqrt(K1w2*K1dw2); uinf_b=min(L1K*d['WIinf'], e('Linf_dy0')*d['WI1']) if R2 else L1K*d['WIinf']
    uinf_c=min(d['Ninf'], PQ*t**(-1/q)*d['Nq']) if R2 else d['Ninf']
    out['u  inf,1/2']    = X**.5*(uinf_a+uinf_b+uinf_c)
    yf2=e('L2_rho1')*d['W1']+L1K*d['Wr1']; ua1=math.sqrt(2*math.pi)*math.sqrt(K1w2*(K1w2+yf2))
    ub1=(e('L1_dy1')*d['WI1'] if R2 else L1K*d['WI1'])  # ||K1 Iw||_1 (II: via K1*Iw, keep L1K)
    ub1=L1K*d['WI1']
    out['u  q,1/2-1/q']  = X**(.5-1/q)*(ua1**(1/q)*uinf_a**(1-1/q)+ub1**(1/q)*uinf_b**(1-1/q)+d['Nq'])
    dK1w_r = min(L1K*d['Wdr'], Lr('K1',2,t,r)*d['WI1']) if R2 else L1K*d['Wdr']
    K1w_r  = min(L1K*d['Wr'],  Lr('K1',1,t,r)*d['WI1']) if R2 else L1K*d['Wr']
    ucdr = min(d['Ndr'], dPs*t**((1+1/r-1/q)-2)*d['Nq']) if R2 else d['Ndr']
    out['u  dy,r,1-1/2r']= X**(1-1/(2*r)-eta)*(HP*dK1w_r+K1w_r+ucdr)
    vinf_K1=min(L1K*d['Winf'], e('Linf_dy1')*d['WI1']) if R2 else L1K*d['Winf']
    vinf_H=min(d['Hinf'], 0.3045*t**(-1/p)*d['Hp']) if R2 else d['Hinf']
    out['v  inf,1-phi']  = X**(1-phi)*(vinf_K1+vinf_H)
    K1w1=min(L1K*d['W1'], e('L1_dy1')*d['WI1']) if R2 else L1K*d['W1']
    out['v  p,1-phi-1/p']= X**(1-phi-1/p)*(K1w1**(1/p)*vinf_K1**(1-1/p)+d['Hp'])
    vdH=min(d['Hdr'], dPs*t**((1+1/r-1/p)-2)*d['Hp']) if R2 else d['Hdr']
    out['v  dy,r,3/2-1/2r-xi']=X**(1.5-1/(2*r)-xi)*(dK1w_r+vdH)
    return out
for x0 in [1e6,1e8,1e10]:
    xs=np.concatenate([x0*(1+np.logspace(-9,0,400)), x0*np.logspace(np.log10(2),6,600)])
    sup={}
    for x in xs:
        for k,v in comps(x,x0).items(): sup[k]=max(sup.get(k,0),v)
    print(f'x0={x0:.0e}:'); [print(f'   {k:22s} {v:9.3f}') for k,v in sup.items()]
    print(f'   C1 (sum of components) = {sum(sup.values()):.2f}')
