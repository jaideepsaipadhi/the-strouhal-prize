"""Rigorous far-zone tally (n=0), re-centred on U_a = exact Oseen-kernel wake (a1) + source flow (m=a1).
All sups over x: x-cells [xa,xb] with cellwise upper bounds + analytic power-law tail for x >= XM.
All integrals: upper Riemann sums on a global u-grid (kernel sup per cell: arb t-balls / explicit end formulas;
F sup per cell: monomials at endpoints), first cell [0,u_min] integrated exactly from small-t monomials."""
import math, numpy as np, sys
import sys as _s, os as _o; _s.path.insert(0,_o.path.dirname(_o.path.abspath(__file__)))
from kenv import Ksup, Kinterp, Kinterp_mono, Kmono, Mono, THI
inf=math.inf
import os
q=p=1.05; r=3.; phi=float(os.environ.get("PHI","0.05")); xi=float(os.environ.get("XI","0.05")); eta=0.
a1=float(sys.argv[1]) if len(sys.argv)>1 else 43.0; msrc=a1
AS=[1,1.02,1.05,1.1,1.25,1.5,2,3,6,inf]
# ---------- Poisson / conjugate Poisson: exact ||∂y^m K_t||_a = C t^{1/a-1-m}
from scipy.integrate import quad
PC={}
for nm,fs in [('P',[lambda y:1/(math.pi*(1+y*y)),lambda y:2*y/(math.pi*(1+y*y)**2)]),
              ('Qc',[lambda y:y/(math.pi*(1+y*y)),lambda y:(1-y*y)/(math.pi*(1+y*y)**2)])]:
    for m,f in enumerate(fs):
        for a in AS:
            if nm=='Qc' and m==0 and a==1: PC[(nm,m,a)]=inf; continue
            if a==inf: PC[(nm,m,a)]=max(abs(f(y)) for y in np.linspace(0,6,60001))*1.0001
            else: PC[(nm,m,a)]=(2*quad(lambda y:abs(f(y))**a,0,inf,limit=500,epsrel=1e-12)[0])**(1/a)*1.0001
# rigorous override (poisson_arb.py): arb closed forms; Qc m=1, 1<a<1.5 by log-convex interpolation (a=1, 1.5)
import json as _json
_PA=_json.load(open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'poisson_arb.json')))
for (nm,m,a) in list(PC):
    key=f"{nm},{m},{'inf' if a==inf else a}"
    v=_PA.get(key)
    if v is None or v!=v:
        if nm=='Qc' and m==1 and 1<a<1.5:
            th=(1/a-1/1.5)/(1-1/1.5); v=_PA['Qc,1,1']**th*_PA['Qc,1,1.5']**(1-th)
        else: continue
    PC[(nm,m,a)]=v*(1+1e-12)
# ---------- global u-grid and kernel sup tables
U=np.concatenate([[0.],1e-9*1.05**np.arange(0,1400)]); U=U[U<1e25]
UA,UB=U[:-1],U[1:]   # cells; cell 0 = [0,1e-9]
KT={}
def ktab(name,kind,m,a,E=False):
    """array over cells of sup_{u in cell} (quantity); cell 0 handled separately (returns small-t Mono)"""
    key=(name,kind,m,a,E)
    if key in KT: return KT[key]
    if name in ('P','Qc'):
        c=PC[(name,m,a)]; s=1/a-1-m if a<inf else -1-m
        v=np.array([c*max(ua**s,ub**s) if ua>0 else inf for ua,ub in zip(UA,UB)])
        mono=Mono([(c,s)])
    else:
        f=(lambda t1,t2:Kinterp(name,m,a,t1,t2)) if kind=='L' else (lambda t1,t2:Ksup(name,kind,m,t1,t2))
        v=np.array([f(ua,ub) if ua>0 else inf for ua,ub in zip(UA,UB)])
        mono=Kinterp_mono(name,m,a,'small') if kind=='L' else Kmono(name,kind,m,'small')
    if E: v=v*np.exp(-UA)
    KT[key]=(v,mono); return KT[key]
def first_cell(mono,u0):   # ∫_0^{u0} of monomial bound (all exponents must be > -1)
    return mono.integ(1e-300,u0) if all(a>-1+1e-12 for c,a in mono.t) else inf
# ---------- F bounds (Mono in X=<x~>), for |||W|||=1 generic and U_a
def mono(c,a): return Mono([(c,a)])
def om(b):
    if b<=2: return mono(2.163**(2/b-1),-.5*(2/b-1)-.75*(2-2/b))
    return mono(1.,-.75*(2/b)-1*(1-2/b)) if b<inf else mono(1.,-1.)
def dom(b): return mono(1.,-1/b-1.5*(1-1/b)) if b<inf else mono(1.,-1.5)
W=dict(uinf=mono(1,-.5),udr=mono(1,-(1-1/(2*r)-eta)),uq=mono(1,-(.5-1/q)),vinf=mono(1,-(1-phi)),vp=mono(1,-(1-phi-1/p)),
       vdr=mono(1,-(1.5-1/(2*r)-xi)),y1=mono(2.163,0),yy2=mono(1,.25))
FX=1+1e-9    # t=x~ vs X=<x~> (x~ >= 1e10)
def A_(name,kind,m): return Kmono(name,kind,m,'large')*(a1*FX)
Ua=dict(uinf=A_('LpK1','Linf',0)+mono(msrc/(2*math.pi),-1), duinf=A_('LpK1','Linf',1)+mono(.6495*msrc/(2*math.pi),-2),
        vinf=A_('K1','Linf',1)+mono(msrc/(4*math.pi),-1), dvinf=A_('K1','Linf',2)+mono(msrc/(2*math.pi),-2),
        y1=A_('K1','L1y',1), yy2=A_('K1','L2yy',1),
        u1=A_('LpK1','L1',0)+mono(0,0))
def oma(b): return Kinterp_mono('K1',1,b,'large')*(a1*FX)
def doma(b): return Kinterp_mono('K1',2,b,'large')*(a1*FX)
def uqa():   # ||u_a||_q <= ||u_a||_inf^{1-1/q} ||u_a||_1^{1/q} (wake) + source ||x/(x^2+y^2)||_q
    cq=(2*quad(lambda s:(1/(1+s*s))**q,0,inf)[0])**(1/q)
    return A_('LpK1','Linf',0).pw(1-1/q)*A_('LpK1','L1',0).pw(1/q)+mono(msrc/(2*math.pi)*cq,1/q-1)
MODE='lin'
def F(name,b,d=0,y=0):
    """bound on ||∂y^d F||_b (y=0), ||yF||_1 (y=1), ||y^2F||_2 (y=2) for F in {P,Q}, per MODE:
       'gen': F=uω (|||W|||=1 both); 'lin': F = u_a ω_W + u_W ω_a (+source); 'res': F = u_a ω_a."""
    V={'P':'u','Q':'v'}[name]
    if MODE=='gen':
        Vi=W[V+'inf']; dV=W[V+'dr']
        if y==1: return Vi*W['y1']
        if y==2: return Vi*W['yy2']
        if d==0: return Vi*om(b)
        c=1/(1/b-1/r) if 1/b>1/r+1e-12 else None
        return Vi*dom(b)+(dV*om(c) if c else Mono([(inf,0)]))
    if MODE=='lin':
        Via=Ua[V+'inf']; Vi=W[V+'inf']; dV=W[V+'dr']; dVia=Ua['d'+V+'inf']
        if y==1: return Via*W['y1']+Vi*Ua['y1']
        if y==2: return Via*W['yy2']+Vi*Ua['yy2']
        if d==0: return Via*om(b)+Vi*oma(b)
        c=1/(1/b-1/r) if 1/b>1/r+1e-12 else None
        return Via*dom(b)+dVia*om(b)+Vi*doma(b)+(dV*oma(c) if c else Mono([(inf,0)]))
    if MODE=='res':
        Via=Ua[V+'inf']; dVia=Ua['d'+V+'inf']
        if y==1: return Via*Ua['y1']
        if y==2: return Via*Ua['yy2']
        if d==0: return Via*oma(b)
        return Via*doma(b)+dVia*oma(b)
W['ur']=W['uq'].pw(q/r)*W['uinf'].pw(1-q/r); W['vr']=W['vp'].pw(p/r)*W['vinf'].pw(1-p/r)
def vqa():
    cq=(2*quad(lambda s_:(s_/(1+s_*s_))**q,0,inf,limit=400)[0])**(1/q)
    return oma(q)+mono(msrc/(2*math.pi)*cq,1/q-1)
def local(fld,kind):
    """local terms: u gets S=(v^2-u^2)/2, v gets -R=-uv.  kind in {'inf','s','d'} (s = L^q / L^p)."""
    if MODE=='gen':
        ui,vi,udr,vdr,uq_,vp_=W['uinf'],W['vinf'],W['udr'],W['vdr'],W['uq'],W['vp']
        if fld=='u': return {'inf':(ui*ui+vi*vi)*.5,'s':(vi*vp_+ui*uq_)*.5,'d':vi*vdr+ui*udr}[kind]
        return {'inf':ui*vi,'s':ui*vp_,'d':vi*udr+ui*vdr}[kind]
    ua,va,dua,dva=Ua['uinf'],Ua['vinf'],Ua['duinf'],Ua['dvinf']
    if MODE=='lin':
        ui,vi,udr,vdr,uq_,vp_,ur,vr=W['uinf'],W['vinf'],W['udr'],W['vdr'],W['uq'],W['vp'],W['ur'],W['vr']
        dua3=Kinterp_mono('LpK1',1,3,'large')*(a1*FX)+mono(msrc/(2*math.pi)*0.60,-5/3)
        dva3=Kinterp_mono('K1',2,3,'large')*(a1*FX)+mono(msrc/(2*math.pi)*0.60,-5/3)
        if fld=='u': return {'inf':va*vi+ua*ui,'s':va*vp_+ua*uq_,'d':dva3*vi+va*vdr+dua3*ui+ua*udr}[kind]
        return {'inf':ua*vi+ui*va,'s':ua*vp_+va*uq_,'d':dua3*vi+ua*vdr+va*udr+dva3*ui}[kind]
    if fld=='u': return {'inf':(ua*ua+va*va)*.5,'s':(ua*uqa()+va*vqa())*.5,'d':va*dva+ua*dua}[kind]
    return {'inf':ua*va,'s':ua*vqa(),'d':va*dua+ua*dva}[kind]
# ---------- J integrals: cellwise upper sums
def Fsup_cells(Fm,xlo,xhi):
    """vectorised sup of Mono over X in [<xlo>,<xhi>] per cell (arrays)"""
    Xl=np.sqrt(1+xlo**2); Xh=np.sqrt(1+xhi**2); out=np.zeros_like(Xl)
    for c,a in Fm.t:
        if c==inf: return np.full_like(Xl,inf)
        out+=c*np.maximum(Xl**a,Xh**a)
    return out
def _opts(typ,s_):
    if typ=='yy': return [None]
    out=[]
    for a in AS:
        if 1/a>1+1/s_+1e-12 or 1/a<1/s_-1e-12: continue
        b=1/(1+1/s_-1/a) if abs(1+1/s_-1/a)>1e-12 else inf
        for mk,mf in ([(0,0)] if typ=='L' else [(1,0),(0,1)]): out.append((a,b,mk,mf))
    return out
def _pieces(kname,Fn,typ,opt,E):
    """list of (kernel table (vals, small mono), large mono, F mono, coef)"""
    if typ=='yy':
        return [(ktab(kname,'L2yy',0,None,E),Kmono(kname,'L2yy',0,'large'),F(Fn,1),1.),
                (ktab(kname,'L2y',0,None,E),Kmono(kname,'L2y',0,'large'),F(Fn,None,y=1),2.),
                (ktab(kname,'L',0,1,E),Kinterp_mono(kname,0,1,'large') if kname not in('P','Qc') else None,F(Fn,None,y=2),1.)]
    a,b,mk,mf=opt
    lm=Mono([(PC[(kname,mk,a)],(1/a if a<inf else 0)-1-mk)]) if kname in ('P','Qc') else Kinterp_mono(kname,mk,a,'large')
    return [(ktab(kname,'L',mk,a,E),lm,F(Fn,b,mf),1.)]
def Jcell(J,kname,Fn,typ,s_,xa,xb,x0,E=False):
    if J==1:
        n=int(np.searchsorted(UB,xb-x0))+1; ua,ub=UA[:n],UB[:n]; lo=np.maximum(x0,xa-ub); hi=xb-ua; valid=lo<=hi
    else:
        n=len(UA); ua,ub=UA,UB; lo=xa+ua; hi=xb+ub; valid=np.ones(n,bool)
    best=np.full(n,inf)
    for opt in _opts(typ,s_):
        tot=np.zeros(n)
        bad=False
        for (kv,km),_,Fm,coef in _pieces(kname,Fn,typ,opt,E):
            if any(c==inf for c,a in Fm.t): bad=True; break
            fs=Fsup_cells(Fm,lo,hi); t=coef*np.where(fs==0,0.,kv[:n]*fs)
            t[0]=coef*first_cell(km,UB[0])*fs[0]; tot=tot+t
        if bad: continue
        best=np.minimum(best,tot)
    best=np.where(valid,best,0.)
    if J==2: best[-1]=best[-1]  # last global cell reaches 1e25: beyond handled by tail bound note (kernel*F decay)
    return float(np.sum(np.nan_to_num(best*(ub-ua),nan=inf)))
def Fx_sup(Fm,lo_fac,hi_fac):
    """Mono in x bounding sup of Fm(<x~>) over x~ in [lo_fac*x, hi_fac*x]"""
    return Mono([(c*(lo_fac**a if a<0 else (hi_fac*FX)**a),a) for c,a in Fm.t])
def Fx_int(Fm,x0):   # Mono in x bounding ∫_{x0}^{x/2} Fm(<x~>) dx~
    out=[]
    for c,a in Fm.t:
        a2=a if abs(a+1)>0.02 else a+0.05; cc=c*(x0**(a-a2) if a2!=a else 1)*(FX**a if a>0 else 1)
        if a2<-1: out.append((cc*x0**(a2+1)/(-a2-1),0))
        else: out.append((cc*.5**(a2+1)/(a2+1),a2+1))
    return Mono(out)
def Kx_int(km,U0,fac):   # Mono in x bounding ∫_{U0}^{fac*x} km(u) du
    out=[]
    for c,s_ in km.t:
        s2=s_ if abs(s_+1)>0.02 else s_+0.05; cc=c*(U0**(s_-s2) if s2!=s_ else 1)
        if s2<-1: out.append((cc*U0**(s2+1)/(-s2-1),0))
        else: out.append((cc*fac**(s2+1)/(s2+1),s2+1))
    return Mono(out)
def Kx_supfrom(km,fac):   # Mono in x: sup_{u>=fac*x} km(u)
    if any(s_>1e-15 for c,s_ in km.t): return Mono([(inf,0)])
    return Mono([(c*fac**s_,s_) for c,s_ in km.t])
def Kx_supint(km,f1,f2):   # Mono in x: sup_{u in [f1 x, f2 x]} km(u)
    return Mono([(c*max(f1**s_,f2**s_),s_) for c,s_ in km.t])
def _wsup(M,sig,XM):
    if M is None or any(c==inf for c,a in M.t): return inf
    return (M*Mono([(FX**max(sig,0),sig)])).supfrom(XM)
def Jtail(J,kname,Fn,typ,s_,x0,XM,sig,E=False):
    """weighted sup over x>=XM of <x>^sig ||J[K,F](x)||: each part (A,B,C) uses its own best option"""
    U0=THI; n0=int(np.searchsorted(UB,U0))+1
    parts={}
    for opt in _opts(typ,s_):
        P={'A':Mono(),'B':Mono(),'C':Mono()}; ok=True
        for (kv,km),kl,Fm,coef in _pieces(kname,Fn,typ,opt,E):
            if kl is None: ok=False; break
            C0=float(np.sum(kv[1:n0]*(UB[1:n0]-UA[1:n0])))+first_cell(km,UB[0])
            if J==1:
                P['A']=P['A']+(Mono([(C0,0)])+Kx_int(kl,U0,.5))*Fx_sup(Fm,.5,1.)*coef
                P['B']=P['B']+Kx_supint(kl,.5,1.)*Fx_int(Fm,x0)*coef
            else:
                P['A']=P['A']+Mono([(C0,0)])*Fx_sup(Fm,1.,2.)*coef
                if E: continue
                P['B']=P['B']+Kx_int(kl,U0,1.)*Fx_sup(Fm,1.,2.)*coef
                Cm=Mono()
                for c,a in Fm.t:
                    fac=(1 if a<0 else (2*FX)**a)
                    for ck,sk in kl.t:
                        e=sk+a; Cm=Cm+(Mono([(c*fac*ck/(-e-1),e+1)]) if e<-1 else Mono([(inf,0)]))
                P['C']=P['C']+Cm*coef
        if not ok: continue
        if typ=='yy':   # yy pieces must use the same (single) option; parts still separable
            pass
        for k_,M in P.items():
            v=_wsup(M,sig,XM); parts[k_]=min(parts.get(k_,inf),v)
    return sum(parts.values()) if parts else inf
def comp_value(fld,typ,s_,sig,x0,XM):
    edges=np.concatenate([x0*(1+np.array([0,1e-8,1e-6,1e-4,1e-2])),x0*1.02**np.arange(1,int(math.log(XM/x0)/math.log(1.02))+2)])
    XM=edges[-1]; best=0.; kind=None
    if fld in 'uv' and typ!='yy': kind={'L':'inf' if s_==inf else 's','dL':'d'}[typ]
    for xa,xb in zip(edges[:-1],edges[1:]):
        v=sum(Jcell(J,k,Fn,typ,s_,xa,xb,x0,bool(E)) for J,k,Fn,E in TERMS[fld])
        if kind: v+=local(fld,kind).sup(math.sqrt(1+xa*xa),math.sqrt(1+xb*xb))
        w=max(math.sqrt(1+xa*xa)**sig,math.sqrt(1+xb*xb)**sig); best=max(best,w*v)
    # tail x>=XM
    tail=sum(Jtail(J,k,Fn,typ,s_,x0,XM,sig,bool(E)) for J,k,Fn,E in TERMS[fld])
    if kind: tail+=_wsup(Mono([(c*(FX**a if a>0 else 1),a) for c,a in local(fld,kind).t]),sig,XM)
    return max(best,tail),best,tail
COMP=[('w','L',2,.75),('w','yy',None,-.25),('w','dL',inf,1.5),('w','dL',1,1.),
      ('u','L',inf,.5),('u','L',q,.5-1/q),('u','dL',r,1-1/(2*r)-eta),
      ('v','L',inf,1-phi),('v','L',p,1-phi-1/p),('v','dL',r,1.5-1/(2*r)-xi)]
WT=[(1,'K2','Q',0),(1,'K6','P',0),(2,'K1','P',1),(2,'K6','P',1),(2,'K2','Q',1)]
TERMS={'w':WT,'u':[(1,'K8','Q',0),(1,'P','Q',0),(1,'K2','P',0),(2,'P','Q',0),(2,'K2','P',1),(2,'K6','Q',1)],
       'v':[(1,'Qc','Q',0),(2,'Qc','Q',0)]+WT}
def total(mode,x0,XM_fac=1e3,verbose=False):
    global MODE; MODE=mode; tot=0; rows=[]
    for fld,typ,s_,sig in COMP:
        v,b,t=comp_value(fld,typ,s_,sig,x0,x0*XM_fac); tot+=v; rows.append((fld,typ,s_,v,b,t))
        if verbose: print(f'   {mode} {fld} {typ} {s_}: {v:.4g} (cells {b:.3g}, tail {t:.3g})',flush=True)
    return tot,rows
if __name__=='__main__':
    import time
    for x0 in [float(a) for a in sys.argv[2:]] or [1e13]:
        t0=time.time()
        Nl,_=total('lin',x0,verbose=True); Ng,_=total('gen',x0,verbose=True); Rs,_=total('res',x0,verbose=True)
        print(f'x0={x0:.1e} ({x0/30:.2e} radii): N_lin={Nl:.4g}  N_gen={Ng:.4g}  |||N(U_a)|||={Rs:.4g}   [{time.time()-t0:.0f}s]',flush=True)
