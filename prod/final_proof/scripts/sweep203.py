# 203 sweep: corrected Step 1, Step 3 (density form), local pinning (pin203b), commutator constants; E(k) bound. IND float.
import numpy as np, sys
from scipy.linalg import eigh
sys.path.insert(0,'/root/cyl/prod/final_proof/scripts'); from pin203b import pin, pin_m
DGRID=np.geomspace(1e-7,3,36)
TP=2*np.pi; nu=2/65; Om=0.4365431628; U=1.2355; g=8.0; Gw=float(__import__('os').environ.get('GW','0.05')); gS=float(__import__('os').environ.get('GS','0.05'))
def chi_derivs(S,r):
    L=np.log(S[1]/S[0]); t=np.clip(np.log(r/S[0])/L,0,1); ins=(t>0)&(t<1)
    Sp=np.where(ins,6*t*(1-t),0); Spp=np.where(ins,6-12*t,0); Sppp=np.where(ins,-12.0,0)
    c1=Sp/(r*L); c2=(Spp/L-Sp)/(r**2*L); lap=Spp/(r*L)**2
    dlap=(Sppp/L-2*Spp)/(r**3*L**2)
    return c1,c2,lap,dlap
def cchi_lambda(S,R,mmax=12,n=500):
    # FD on [1,R] (graded), v(1)=0, v(R) free: C_chi(m)=sup||2chi'v'+lapchi v||_S/||grad v||, Lambda(m)=sup||v||_S/||grad v||
    x=np.linspace(0,1,n); r=1+(R-1)*(np.expm1(3*x)/np.expm1(3)); h=np.diff(r); rm=0.5*(r[1:]+r[:-1])
    c1,c2,lap,dl=chi_derivs(S,rm); inS=(rm>=S[0])&(rm<=S[1])
    D=np.zeros((n-1,n)); D[np.arange(n-1),np.arange(n-1)]=-1/h; D[np.arange(n-1),np.arange(1,n)]=1/h
    Av=np.zeros((n-1,n)); Av[np.arange(n-1),np.arange(n-1)]=.5; Av[np.arange(n-1),np.arange(1,n)]=.5
    D=D[:,1:]; Av=Av[:,1:]; w=TP*h*rm
    out=[]
    for m in list(range(0,mmax+1)):
        K=D.T@(w[:,None]*D)+Av.T@((w*m*m/rm**2)[:,None]*Av)
        T=2*c1[:,None]*D+lap[:,None]*Av; Mc=T.T@((w*inS)[:,None]*T); Ml=Av.T@((w*inS)[:,None]*Av)
        cc=np.sqrt(eigh(Mc,K,eigvals_only=True,subset_by_index=[n-2,n-2])[0]); ll=np.sqrt(eigh(Ml,K,eigvals_only=True,subset_by_index=[n-2,n-2])[0])
        out.append((cc,ll))
    rr=np.linspace(S[0],S[1],20001); c1,c2,lap,dl=chi_derivs(S,rr)
    sup=dict(c1=abs(c1).max(),hess=np.maximum(abs(c2),abs(c1)/rr).max(),lap=abs(lap).max(),dlap=abs(dl).max())
    return max(o[0] for o in out),max(o[1] for o in out),out,sup
def step1(k):
    lam=Om*k
    # largest t with lam t <= 1 + g t + U sqrt(t(1+g t)/nu)
    f=lambda t: lam*t-1-g*t-U*np.sqrt(t*(1+g*t)/nu)
    if lam-g<=U*np.sqrt(g/nu): return None
    lo,hi=0,1.0
    while f(hi)<0: hi*=2
    for _ in range(200):
        mid=.5*(lo+hi); (lo,hi)=(mid,hi) if f(mid)<0 else (lo,mid)
    t=hi; gu=np.sqrt(t*(1+g*t)/nu); return t,gu
def bound(k,R,S,CX,LAM,sup,pinfun,muf):
    lam=Om*k; s=step1(k)
    if s is None: return None
    t,gu=s; b=t+1/lam
    P=2*U*b+2*U/lam; Q=nu*b/lam; eps=(P+np.sqrt(P*P+4*lam*Q))/(2*lam)
    best=None
    for d in DGRID:
        A,B=pinfun(d)
        lay=(2*d/np.pi)*np.sqrt(2*(1+d))*gu+muf(d)/lam
        ps=A*eps+B*lay
        if best is None or ps<best[0]: best=(ps,d,A,B)
    ps,d,A,B=best; uS=min(t,b)  # u=u1 on S
    T1=lam*CX*ps
    T2=nu*((2*sup['c1']+np.sqrt(2)*CX)*gu+(2*sup['hess']+sup['lap'])*uS+sup['dlap']*ps)
    T3=U*(2*sup['c1']*uS+sup['lap']*ps)+uS*(U*sup['c1']+(gS*sup['c1']+U*sup['hess'])*LAM)+LAM*sup['c1']*Gw*ps
    return dict(k=k,t=t,gu=gu,b=b,eps=eps,psi=ps,delta=d,T1=T1,T2=T2,T3=T3,E=T1+T2+T3)
if __name__=="__main__":
    which=sys.argv[1]
    if which=='core': R,S=100.0,(37.,50.)
    else: R,S=1000.0,(20.,24.)
    CX,LAM=float(sys.argv[2]),float(sys.argv[3])
    rr=np.linspace(S[0],S[1],20001); c1,c2,lap,dl=chi_derivs(S,rr)
    sup=dict(c1=abs(c1).max(),hess=np.maximum(abs(c2),abs(c1)/rr).max(),lap=abs(lap).max(),dlap=abs(dl).max())
    print(f"[{which}] R={R} S={S} C_chi={CX} Lambda={LAM} sup={sup}")
    cache={}
    def pinfun(d):
        key=round(np.log(d),6)
        if key not in cache:
            A,B,_=pin(R,S,d,mmax=12); cache[key]=(A,B)
        return cache[key]
    for label,muf in [('W0 mu_f<=B',lambda d:1.0),('W2 data off wall',lambda d:0.0)]:
        if which!='core' and label.startswith('W0'): pass
        print(' ',label)
        for k in [70,120,240,480,960,1920,7680,30720,122880,1e6,1e7,1e8,1e9]:
            r=bound(k,R,S,CX,LAM,sup,pinfun,muf)
            if r is None: print(f"   k={k}: Step1 fails"); continue
            print(f"   k={k:>9} |u|={r['t']:.3e} |Du|={r['gu']:.3e} b={r['b']:.3e} eps={r['eps']:.3e} |psi|_S={r['psi']:.3e}(d={r['delta']:.3g}) T1={r['T1']:.3g} T2={r['T2']:.3g} T3={r['T3']:.3g} E<={r['E']:.3g}",flush=True)
