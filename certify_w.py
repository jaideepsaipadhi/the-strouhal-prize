"""Rigorous bound on the periodic-sector block (all modes n>=1 in an s-ball, s = 1/sqrt(nτ)), via the
local-in-x reduction + time-integrated kernel norms. Usage: python3 certify_osc.py s_lo s_hi [MODE=lin|gen]
Scaled variables: k = κ/s, t = s t', α = nτ = 1/s².  R0 = sqrt(s²+4κ²+4i); Λ- t = L t', L = (s-R0)/2."""
import os, sys, math, json
os.environ.setdefault('XI','0.2')
import faulthandler; faulthandler.enable()
from flint import arb, acb, acb_series, ctx
ctx.prec=53
s_lo,s_hi=float(sys.argv[1]),float(sys.argv[2]); MODE_=os.environ.get('MODE','lin')
S=arb((s_lo+s_hi)/2,(s_hi-s_lo)/2)
I_=acb(0,1)
def R0f(ks): return (S*S+4*ks*ks+4*I_).sqrt()
def conjser(f,k):   # series of κ -> conj(f(conj κ)) at k
    v=f(k.conjugate()); return acb_series([c.conjugate() for c in v.coeffs()],prec=3)
def gser(name,k):
    ks=acb_series([k,1],prec=3); R=R0f(ks)
    A=S*S+4*ks*ks; Q=(A*A+16).sqrt()                 # real-analytic forms (no cancellation):
    ReR=((Q+A)/2).sqrt(); ImR=2/ReR                     # Re R0, Im R0 on real kappa
    beta=(8/(Q+A)+4*ks*ks)/(2*(ReR+S))                  # = (Re R0 - s)/2 > 0
    Dp=S*S+S*R+2*I_
    Dm=(-4*S*ks*ks+8*I_*(ks*ks+I_)/(R+S))/(S+R)       # = s^2 - s R0 + 2i, cancellation-free (R0^2 = s^2+4k^2+4i)
    L=-2*(ks*ks+I_)/(R+S)                               # = (s - R0)/2, cancellation-free
    g={'K1':acb_series([1],prec=3),'K2':-I_*ks/R,'K3':2*S*ks*ks/(R*Dp),'K4':2*ks/(R*Dp),'K5':-I_*(S+R)/(R*Dp),
       'K6':(-2*beta)/(2*R),'K7':-I_*ImR/(2*R),'K8':2*S*ks*ks/(R*Dm),'K9':2*ks/(R*Dm),'K10':I_*(-2*beta)/(R*Dm),
       'K11':ImR/(R*Dm)}[name]
    return g,L,beta           # g, L (exponent per t'), beta' = -Re L
DEL,GAM=0.45,0.5
def H(beta,p,c):   # ∫_0^∞ t^{2p+2δ}(1+t/c)^{2γ} e^{-2βt} dt <= Γ(q+1)/(2β)^{q+1} + c^{-2γ}Γ(q+2γ+1)/(2β)^{q+2γ+1}  (2γ=1)
    q=2*p+2*DEL
    return arb(math.gamma(q+1))*(2*beta)**(-(q+1))+arb(math.gamma(q+2*GAM+1))/c**(2*GAM)*(2*beta)**(-(q+2*GAM+1))
def Cw(c):          # (∫ t^{-2δ}(1+t/c)^{-2γ})^{1/2} = (c^{1-2δ} B(1-2δ, 2δ+2γ-1))^{1/2}
    a_,b_=1-2*DEL,2*DEL+2*GAM-1
    return math.sqrt(c**(1-2*DEL)*math.gamma(a_)*math.gamma(b_)/math.gamma(a_+b_))
K1c=float(os.environ.get('K1C','2000'))
def B(name,j,E,c):
    """Σ_l ∫_0^∞ t'^l ||P_{j,l} e^{L t'}||_{L2(dκ)} dt'  (Minkowski over l); P from Faà di Bruno."""
    tot=0.
    for l in range(j+1):
        def f(k,_):
            try:
                g,L,beta=gser(name,k)
                if E: beta=beta+S
                d1=L.derivative(); d2=d1.derivative(); gd=g.derivative(); gdd=gd.derivative()
                P={(0,0):g,(1,0):gd,(1,1):g*d1,(2,0):gdd,(2,1):2*gd*d1+g*d2,(2,2):g*d1*d1}[(j,l)]
                Pk=P(acb_series([k,1],prec=1))[0] if False else P.coeffs()[0] if P.coeffs() else acb(0)
                return Pk*_cc(name,j,l,E,k)*H(beta.coeffs()[0],l,c)
            except Exception: return acb('nan')
        v=acb.integral(f,-K1c,K1c,rel_tol=1e-3).real
        q=2*l+2*DEL; C={(0,0):3,(1,0):3,(1,1):3,(2,0):6,(2,1):9,(2,2):3}[(j,l)]
        tail=2*C*C*(math.gamma(q+1)*K1c**(-q)/q+math.gamma(q+2)/c*K1c**(-(q+1))/(q+1))
        tot+=Cw(c)*math.sqrt(float(v.upper())+tail)
    return tot
def _cc(name,j,l,E,k):   # conj continuation of P_{j,l}
    kc=k.conjugate(); g,L,beta=gser(name,kc)
    d1=L.derivative(); d2=d1.derivative(); gd=g.derivative(); gdd=gd.derivative()
    P={(0,0):g,(1,0):gd,(1,1):g*d1,(2,0):gdd,(2,1):2*gd*d1+g*d2,(2,2):g*d1*d1}[(j,l)]
    return (P.coeffs()[0] if P.coeffs() else acb(0)).conjugate()
# ---- time-integrated physical-unit kernel norms (upper bounds over the whole s-ball) ----
sh=s_hi; sl=s_lo
def beta0():
    return float(((((S*S+4*I_).sqrt()).real - S)/2).lower())
C_=max(1.0/max(beta0(),1e-3),1.0)
PK={}
def Ik(name,kind,E=False):
    """kind: 'L2','L1','y','yy' -> ∫_0^∞ ||·||_{L2 or L1} dt in paper units (all t)"""
    key=(name,kind,E)
    if key in PK: return PK[key]
    sp=lambda e: max(sl**e,sh**e) if sl>0 else (sh**e if e>=0 else math.inf)
    if kind=='L2': v=sp(0.5)*B(name,0,E,C_)/math.sqrt(2*math.pi)
    elif kind=='L1': v=sp(1.0)*math.sqrt(B(name,0,E,C_)*B(name,1,E,C_))
    elif kind=='y': v=sp(1.5)*B(name,1,E,C_)/math.sqrt(2*math.pi)
    elif kind=='yy': v=sp(2.5)*B(name,2,E,C_)/math.sqrt(2*math.pi)
    PK[key]=v; return v
P2=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'poisson2_arb.json')))
def I12(name,a):    # K12/K13 via Poisson representation; K13 = Hilbert∘K12 (||H||_a = cot(π/(2a')) , a'=max(a,a/(a-1)))
    if a not in (1.02,1.05,1.1,1.25,1.5,2): return math.inf
    c1,c2=P2[str(a)]; e1,e2=1/a-1,1/a-2; A=c1/(1-1/a); Bc=(sh*sh)*(c1+c2/(2-1/a))
    T=Bc/A; v=A*T**(e1+1)/(e1+1)+Bc*T**(e2+1)/(-e2-1)
    if name=='K13':
        ap=max(a,a/(a-1)); v*=1/math.tan(math.pi/(2*ap))
    return v
def B12(name,a):   # pointwise-in-t decay constant: ||K(t)||_a <= B12 * t^{1/a-2}
    c1,c2=P2[str(a)]; v=(sh*sh)*(c1+c2/(2-1/a))
    if name=='K13':
        ap=max(a,a/(a-1)); v*=1/math.tan(math.pi/(2*ap))
    return v
def Ia(name,a,E=False):
    if name in ('K12','K13'): return I12(name,a) if not E else math.inf
    if a==1: return Ik(name,'L1',E)
    if a==2: return Ik(name,'L2',E)
    if 1<a<2: th=2/a-1; return Ik(name,'L1',E)**th*Ik(name,'L2',E)**(1-th)
    return math.inf
# ---- assembly with F monomials from farzone_rig/fz_osc machinery (no kernel tables needed) ----
sys.argv=['x','43']
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'farzone_rig.py')).read().split("if __name__=='__main__':")[0]
exec(src)
fo=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'fz_osc.py')).read()
n=1
exec(fo[fo.index('cA,cB=1.0,0.8276'):fo.index("WTo=")])
aN=1/sh**2          # worst case over the ball for the local terms (they decrease in α)
exec(fo[fo.index("WTo="):fo.rindex("if __name__=='__main__':")])
MODE=MODE_; x0=1e14
def supw(Fm,sig):   # sup_{x>=x0} <x>^sig Fm(<x>)  (Mono), rigorous: all exponents must be <= 0
    M=Fm*Mono([(FX**max(sig,0),sig)])
    return M.supfrom(math.sqrt(1+x0*x0))
LOC=1+1e-5
TERMLOG=[]
def comp(fld,typ,s_,sig):
    tot=0.
    for J,k,Fn,E in TERMS[fld]:
        best=math.inf
        if typ=='yy':
            if k in ('K12','K13'): continue
            F1,Fy,Fyy=F(Fn,1),F(Fn,None,y=1),F(Fn,None,y=2)
            best=Ik(k,'yy',bool(E))*supw(F1,sig)+2*Ik(k,'y',bool(E))*supw(Fy,sig)+Ik(k,'L1',bool(E))*supw(Fyy,sig)
        else:
            for a in [1,1.02,1.05,1.1,1.25,1.5,2]:
                if 1/a>1+1/s_+1e-12 or 1/a<1/s_-1e-12: continue
                b=1/(1+1/s_-1/a) if abs(1+1/s_-1/a)>1e-12 else inf
                mf=0 if typ=='L' else 1
                Fm=F(Fn,b,mf)
                if any(c==inf for c,_ in Fm.t): continue
                val=Ia(k,a,bool(E))*supw(Fm,sig)
                if k in ('K12','K13') and val<inf:      # algebraic kernels: tails beyond T0 = 1e-6 x (Lemma P2)
                    Bk=B12(k,a); e1=1/a-1; emax=max([-e for c_,e in Fm.t]+[0])
                    T0=1e-6*x0
                    val+=2**emax*Bk*T0**e1/(1-1/a)*supw(Fm,sig)
                    if J==1:
                        M2=Mono([(Bk*2**(2-1/a),1/a-2)])*Fx_int(Fm,x0)
                        val+=supw(M2,sig)
                best=min(best,val)
        tot+=LOC*best
        TERMLOG.append((fld,typ,s_,k,float(best),float(LOC*best)))
    if typ!='yy' and fld in 'uv':
        kind={'L':'inf' if s_==inf else 's','dL':'d'}[typ]; tot+=supw(local(fld,kind),sig)
    return tot
out={}
for MODE in ('lin','gen'):
    res={}
    for fld,typ,s_,sig in COMP: res[f'{fld} {typ} {s_}']=comp(fld,typ,s_,sig)
    out[MODE]={'total':sum(res.values()),'comps':res}
import collections
agg=collections.defaultdict(float)
for fld,typ,s_,k,b,c in TERMLOG: agg[(fld,k)]+=c
tot_all=sum(agg.values())
DM=[(f,k) for (f,k) in agg if k in ('K8','K9','K10','K11')]
print('PER-KERNEL contributions (both modes summed):')
for key in sorted(agg,key=lambda t:-agg[t]): print(f'   {key[0]:2s} {key[1]:5s} {agg[key]:.5f}')
print('Dm* kernels (K8,K9,K10,K11) total =',sum(agg[k] for k in DM),' of ',tot_all,' = ',sum(agg[k] for k in DM)/tot_all if tot_all else 0)
print(json.dumps({'s':[s_lo,s_hi],'lin':out['lin']['total'],'gen':out['gen']['total'],'detail':out}),flush=True)
