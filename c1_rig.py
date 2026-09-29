"""Rigorous C1 (linear terms, n=0): sup over x>=x0 via x-cells (kernel sup over t-cell) + power-law tail (Mono)."""
import math, itertools, numpy as np
from kenv import Ksup, Kinterp, Kmono, Kinterp_mono, Mono
inf=math.inf
q=p=1.05; r=3.; phi=xi=.05; eta=0.
HP=math.sqrt(3)*(1+1.0391); PQ=0.3045*1.0001; dPs=0.2460*1.0001; FX=1+1e-9
S2P=math.sqrt(2*math.pi)
def data(X0):
    return dict(W2=X0**-.75,Wr2=X0**.25,Wr1=X0**-.25,Wdinf=X0**-1.5,Wd1=X0**-1,Wd2=X0**-1.25,W1=2.163*X0**-.5,
      WI1=2.163,Wy1=2.163,Winf=X0**-1,WIinf=1.082*X0**-.5,Wdr=X0**-(1.5-1/(2*r)),Wr=(X0**-.75)**(2/r)*(X0**-1)**(1-2/r),
      Ninf=X0**-.5,Nq=X0**-(.5-1/q),Ndr=X0**-(1-1/(2*r)-eta),Hinf=X0**-(1-phi),Hp=X0**-(1-phi-1/p),Hdr=X0**-(1.5-1/(2*r)-xi))
class KC:   # kernel accessor: numbers on a t-cell, or Monos in x for t in [x/2,x]
    def __init__(s,t1=None,t2=None): s.t1,s.t2=t1,t2; s.mono=t1 is None
    def k(s,kind,m,a=None):
        if s.mono:
            km=Kinterp_mono('K1',m,a,'large') if kind=='L' else Kmono('K1',kind,m,'large')
            return Mono([(c*max(.5**e,1.),e) for c,e in km.t])
        return Kinterp('K1',m,a,s.t1,s.t2) if kind=='L' else Ksup('K1',kind,m,s.t1,s.t2)
    def pw(s,t,a): return t.pw(a) if s.mono else (inf if t==inf else t**a)
    def c(s,v,e=0): return Mono([(v,e)]) if s.mono else v
    def tp(s,c,e):   # c * t^e for t in cell / in [x/2,x]
        if s.mono: return Mono([(c*max(.5**e,1.),e)])
        try: return c*max(s.t1**e,s.t2**e)
        except OverflowError: return inf
def comps(K,d,sel):
    """sel: dict of branch choices for each min; returns dict comp -> value (number or Mono)"""
    L1=K.k('L',0,1); c=K.c
    def mn(key,*opts): return opts[sel.get(key,0)] if K.mono else min(opts)
    out={}
    out['w2']=mn('w2',L1*d['W2'],K.k('L2',1)*d['WI1'])
    out['wyy']=mn('wyy',(K.k('L2y',0)*2+K.k('L2yy',1))*d['WI1']+K.k('L2y',0)*(2*d['Wy1'])+L1*d['Wr2'], K.k('L2yy',0)*d['W1']+K.k('L2y',0)*(2*d['Wy1'])+L1*d['Wr2'])
    out['wdinf']=mn('wdi',L1*d['Wdinf'],K.k('Linf',2)*d['WI1'])
    out['wd1']=mn('wd1',L1*d['Wd1'],K.k('L1',2)*d['WI1'])
    K1w2=mn('k1w2',L1*d['W2'],K.k('L2',1)*d['WI1']); K1dw2=mn('k1dw2',L1*d['Wd2'],K.k('L2',2)*d['WI1'])
    ua=K.pw(K1w2*K1dw2,.5); ub=mn('ub',L1*d['WIinf'],K.k('Linf',0)*d['WI1']); uc=mn('uc',c(d['Ninf']),K.tp(PQ*d['Nq'],-1/q))
    out['uinf']=ua+ub+uc
    yf2=K.k('L2y',0)*d['W1']+L1*d['Wr1']
    ua1=K.pw(K1w2*(K1w2+yf2),.5)*S2P; ub1=L1*d['WI1']
    out['uq']=K.pw(ua1,1/q)*K.pw(ua,1-1/q)+K.pw(ub1,1/q)*K.pw(ub,1-1/q)+c(d['Nq'])
    dK1w_r=mn('dk',L1*d['Wdr'],K.k('L',2,r)*d['WI1']); K1w_r=mn('kr',L1*d['Wr'],K.k('L',1,r)*d['WI1'])
    ucd=mn('ucd',c(d['Ndr']),K.tp(dPs*d['Nq'],(1+1/r-1/q)-2))
    out['udr']=dK1w_r*HP+K1w_r+ucd
    vK=mn('vK',L1*d['Winf'],K.k('Linf',1)*d['WI1']); vH=mn('vH',c(d['Hinf']),K.tp(PQ*d['Hp'],-1/p))
    out['vinf']=vK+vH
    K1w1=mn('k1w1',L1*d['W1'],K.k('L1',1)*d['WI1'])
    out['vp']=K.pw(K1w1,1/p)*K.pw(vK,1-1/p)+c(d['Hp'])
    vdH=mn('vdH',c(d['Hdr']),K.tp(dPs*d['Hp'],(1+1/r-1/p)-2))
    out['vdr']=dK1w_r+vdH
    return out
SIG=dict(w2=.75,wyy=-.25,wdinf=1.5,wd1=1.,uinf=.5,uq=.5-1/q,udr=1-1/(2*r)-eta,vinf=1-phi,vp=1-phi-1/p,vdr=1.5-1/(2*r)-xi)
BR={'w2':['w2'],'wyy':['wyy'],'wdinf':['wdi'],'wd1':['wd1'],'uinf':['k1w2','k1dw2','ub','uc'],'uq':['k1w2','k1dw2','ub'],
    'udr':['dk','kr','ucd'],'vinf':['vK','vH'],'vp':['k1w1','vK'],'vdr':['dk','vdH']}
def C1(x0,XMf=1e3):
    X0=math.sqrt(1+x0*x0); d=data(X0)
    edges=np.concatenate([x0*(1+np.array([0,1e-8,1e-6,1e-4,1e-2])),x0*1.02**np.arange(1,int(math.log(XMf)/math.log(1.02))+2)])
    XM=edges[-1]; cell={k:0. for k in SIG}
    for xa,xb in zip(edges[:-1],edges[1:]):
        vals=comps(KC(max(xa-x0,1e-300),xb-x0),d,{})
        for k,v in vals.items():
            w=max(math.sqrt(1+xa*xa)**SIG[k],math.sqrt(1+xb*xb)**SIG[k]); cell[k]=max(cell[k],w*v)
    tail={}
    for k in SIG:
        best=inf
        for combo in itertools.product([0,1],repeat=len(BR[k])):
            M=comps(KC(),d,dict(zip(BR[k],combo)))[k]*Mono([(FX**max(SIG[k],0),SIG[k])])
            best=min(best,M.supfrom(XM))
        tail[k]=best
    tot={k:max(cell[k],tail[k]) for k in SIG}
    return sum(tot.values()),tot,cell,tail
if __name__=='__main__':
    import sys
    for x0 in [float(a) for a in sys.argv[1:]] or [1e13]:
        s,tot,cell,tail=C1(x0)
        print(f'x0={x0:.1e}: C1={s:.4g}'); [print(f'   {k:6s} {tot[k]:8.4g}  (cells {cell[k]:.4g}, tail {tail[k]:.3g})') for k in SIG]
