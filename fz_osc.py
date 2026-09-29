"""Periodic-sector block: ℓ_osc(n) = operator norm of W_n -> 2𝒩(U_a, W_n) at mode n≠0 (MEASURED: quadrature kernels)."""
import os
import math, numpy as np, sys, json
n=int(sys.argv[2]) if len(sys.argv)>2 else 1
src=open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'farzone_rig.py')).read().split("if __name__=='__main__':")[0]
exec(src)
ARBMODE=os.environ.get('ARB')=='1'
if ARBMODE:
    T=json.load(open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),f'arb_osc_n{n}.json'))); C=np.array(T['cells']); TT=C[:,0]; TT1=C[:,1]
    for nm in list(T):
        if nm!='cells': T[nm]={str(m):[c[str(m)] for c in T[nm]] for m in (0,1)}
else:
    T=json.load(open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),f'osc_kern_n{n}.json'))); TT=np.array(T['t'])
THI=(TT1[-1] if ARBMODE else TT[-1])
def tab(name,m,idx):
    return np.array([v[idx] for v in T[name][str(m)]])
def kvals(name,kind,m,a):
    if kind=='L':
        L1,L2,Li=tab(name,m,0),tab(name,m,1),tab(name,m,2)
        if a==1: return L1
        if a==inf: return Li
        return L1**(2/a-1)*L2**(2-2/a) if a<=2 else L2**(2/a)*Li**(1-2/a)
    return {'L2y':tab(name,0,3),'L2yy':tab(name,0,4),'L1':tab(name,m,0),'L2':tab(name,m,1),'Linf':tab(name,m,2)}[kind]
_KT={}
def ktab(name,kind,m,a,E=False):
    key=(name,kind,m,a,E)
    if key in _KT: return _KT[key]
    v=kvals(name,kind,m,a); lv=np.log(np.maximum(v,1e-300))
    # cell sup: max over table points within [ua/1.1, ub*1.1]
    if ARBMODE:
        j0=np.clip(np.searchsorted(TT1,UA),0,len(TT)-1); j1=np.clip(np.searchsorted(TT,UB,'right')-1,0,len(TT)-1)
    else:
        j0=np.clip(np.searchsorted(TT,UA/1.1)-1,0,len(TT)-1); j1=np.clip(np.searchsorted(TT,UB*1.1),0,len(TT)-1)
    cm=np.maximum.accumulate  # simple loop
    out=np.array([v[a_:b_+1].max() for a_,b_ in zip(j0,j1)])
    out[UA>THI]=0.   # beyond table: handled by tail mono
    if E: out=out*np.exp(-UA)
    s=(1/a if (a and a<inf) else 0)-1-m if kind=='L' else -1.
    mono=Mono([(v[0]*TT[0]**(-s),s)]) if s>-1 else Mono([(v[0],0)])
    _KT[key]=(out,mono); return _KT[key]
def large_mono(name,kind,m,a):
    v=kvals(name,kind,m,a) if kind!='L2yy' else tab(name,0,4)
    if v[-1]<1e-200: return Mono([(1e-300,-10)])
    sl=math.log(v[-1]/v[-11])/math.log(TT[-1]/TT[-11]); sl=min(sl,-1.01) if False else sl
    return Mono([(v[-1]*TT[-1]**(-sl),sl)])
def _pieces(kname,Fn,typ,opt,E):
    if typ=='yy':
        return [(ktab(kname,'L2yy',0,None,E),large_mono(kname,'L2yy',0,None),F(Fn,1),1.),
                (ktab(kname,'L2y',0,None,E),large_mono(kname,'L2y',0,None),F(Fn,None,y=1),2.),
                (ktab(kname,'L',0,1,E),large_mono(kname,'L',0,1),F(Fn,None,y=2),1.)]
    a,b,mk,mf=opt
    return [(ktab(kname,'L',mk,a,E),large_mono(kname,'L',mk,a),F(Fn,b,mf),1.)]
cA,cB=1.0,0.8276
aN=n*2*math.pi/(30*14.0245)
_local0=local
def _Ua_L(name,m,a): return Kinterp_mono(name,m,a,'large')*(a1*FX)
def dS2():   # ||∂y S_lin||_2 (S = (v^2-u^2)/2 linearised: v_a v_W - u_a u_W), Hölder
    ua6=_Ua_L('LpK1',0,6)+mono(msrc/(2*math.pi)*1.0,-5/6); va6=_Ua_L('K1',1,6)+mono(msrc/(2*math.pi),-5/6)
    dua2=_Ua_L('LpK1',1,2)+mono(msrc/(2*math.pi)*1.0,-1.5); dva2=_Ua_L('K1',2,2)+mono(msrc/(2*math.pi),-1.5)
    return dua2*W['uinf']+ua6*W['udr']+dva2*W['vinf']+va6*W['vdr']
def local(fld,kind):
    if MODE!='lin': return _local0(fld,kind)*(1+cA)+_local0('v' if fld=='u' else 'u',kind)*cB
    if fld=='u': return _local0('u',kind)*(1+cA)+_local0('v',kind)*cB
    R=_local0('v',kind)*(1+cA)
    if kind=='inf': return R+dS2()*(1/math.sqrt(2*aN))
    if kind=='s': return R+dSp()*(math.tan(math.pi/(2*p))/aN)
    return R+_local0('u',kind)*cB
def dSp():   # ||∂y S_lin||_p, p=1.05: dU_a in L^p x W in L^inf ; U_a in L^s (1/s=1/p-1/r) x ∂yW in L^r
    s_=1/(1/p-1/r)
    ua_s=Kinterp_mono('LpK1',0,s_,'large')*(a1*FX)+mono(msrc/(2*math.pi)*3.0,1/s_-1)
    va_s=Kinterp_mono('K1',1,s_,'large')*(a1*FX)+mono(msrc/(2*math.pi)*3.0,1/s_-1)
    dua_p=Kinterp_mono('LpK1',1,p,'large')*(a1*FX)+mono(msrc/(2*math.pi)*3.0,1/p-2)
    dva_p=Kinterp_mono('K1',2,p,'large')*(a1*FX)+mono(msrc/(2*math.pi)*3.0,1/p-2)
    return dua_p*W['uinf']+ua_s*W['udr']+dva_p*W['vinf']+va_s*W['vdr']
WTo=[(1,'K2','Q',0),(1,'K6','P',0),(1,'K7','P',0),(2,'K1','P',1),(2,'K6','P',1),(2,'K7','P',1),(2,'K2','Q',1)]
TERMS={'w':WTo,
 'u':[(1,'K8','Q',0),(1,'K12','Q',0),(1,'K2','P',0),(1,'K9','P',0),(2,'K12','Q',0),(2,'K2','P',1),(2,'K4','P',1),(2,'K3','Q',1)],
 'v':[(1,'K9','Q',0),(1,'K13','Q',0),(1,'K10','P',0),(1,'K11','P',0),(2,'K13','Q',0),(2,'K5','P',1),(2,'K4','Q',1)]+WTo}
if __name__=='__main__':
    import time
    for x0 in [float(v) for v in sys.argv[3:]] or [1e13]:
        t0=time.time(); l,rows=total(os.environ.get('MODE','lin'),x0,verbose=True)
        print(f'n={n} x0={x0:.1e} ({x0/30:.2e} radii): l_osc={l:.4g} [{time.time()-t0:.0f}s]',flush=True)
