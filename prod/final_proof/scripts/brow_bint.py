# 44 (b): verbatim copy of 24 Appendix A with Omega as argv[1] (default 0.42). Interior b row B_int = max(bS, bH/theta*).
import numpy as np
from scipy.special import kve
import sys
nu=2/65; Om=float(sys.argv[1]) if len(sys.argv)>1 else 0.42; al=0.75
print("Omega =",Om)
Wb=lambda r: np.sqrt((1+r)*(1+2*r))
def mus(k,drift,rg,nth=64):
    lam=1j*k*Om; a=drift/(2*nu); kap=np.sqrt(lam/nu+a*a+0j); c=1/(2*np.pi*nu)
    th=np.linspace(0,2*np.pi,nth,endpoint=False); I=np.eye(2); e=np.array([1.,0.])
    out=np.zeros((4,len(rg)))
    for i,r in enumerate(rg):
        z=kap*r; K0=kve(0,z); K1=kve(1,z)   # scaled: true = kve*exp(-z)
        H=c*K0; H1=-c*kap*K1; H2=c*kap**2*(K0+K1/z); H3=c*(-kap**3*K1-kap**2*K0/r-2*kap*K1/r**2)
        best=np.zeros(4)
        for t in th:
            n=np.array([np.cos(t),np.sin(t)]); E=abs(np.exp(a*r*n[0]-z))
            dH=H1*n; P=I-np.outer(n,n); d2H=H2*np.outer(n,n)+H1/r*P
            A=H3-3*H2/r+3*H1/r**2; B=H2/r-H1/r**2
            d3H=A*np.einsum('i,j,k',n,n,n)+B*(np.einsum('ij,k',I,n)+np.einsum('ik,j',I,n)+np.einsum('jk,i',I,n))
            g1=a*e*H+dH
            g2=a*a*np.outer(e,e)*H+a*(np.outer(e,dH)+np.outer(dH,e))+d2H
            s2=np.einsum('i,j,k',e,e,dH)+np.einsum('i,j,k',e,dH,e)+np.einsum('i,j,k',dH,e,e)
            s1=np.einsum('i,jk',e,d2H)+np.einsum('j,ik',e,d2H)+np.einsum('k,ij',e,d2H)
            g3=a**3*np.einsum('i,j,k',e,e,e)*H+a*a*s2+a*s1+d3H
            best=np.maximum(best,[E*abs(H),E*np.linalg.norm(g1),E*np.linalg.norm(g2),E*np.linalg.norm(g3)])
        out[:,i]=best
    return out
def velmus(k,r):
    lam=1j*k*Om; kap=np.sqrt(lam/nu); z=kap*r; ez=np.exp(-z)
    K0=kve(0,z)*ez; K1=kve(1,z)*ez; c=1/(2*np.pi*nu)
    H=c*K0; H1=-c*kap*K1
    h1=(-kap*K1+1/r)/(2*np.pi); h2=(kap**2*(K0+K1/z)-1/r**2)/(2*np.pi)
    h3=(-kap**3*K1-kap**2*K0/r-2*kap*K1/r**2+2/r**3)/(2*np.pi)
    return k*abs(H)+np.maximum(abs(h2),abs(h1/r))/Om, k*abs(H1)+(abs(h3)+3*abs(h2/r-h1/r**2))/Om
rg=np.geomspace(1e-7,80,500)
def itp(mu): L=np.log(mu+1e-300); return lambda r: np.exp(np.interp(np.log(np.clip(r,1e-7,80)),np.log(rg),L))*(r<=80)
rr=np.geomspace(1e-7,60,500); ph=np.linspace(0,2*np.pi,721)[:-1]+1e-3
RR,PH=np.meshgrid(rr,ph,indexing='ij'); dA=(np.gradient(rr)*rr)[:,None]*(ph[1]-ph[0])
def F(t,mA,mB,even_x=None,gain=True,exclR=0.0,outw=1):
    tau=RR*np.cos(PH); tp=t+RR*np.sin(PH); ok=tp>0; tp=np.where(ok,tp,1)
    zs=np.hypot(tau,tp+t); ds=np.hypot(tau,np.maximum(t-tp,0))
    K=np.minimum(mA(RR)+mA(zs),2*tp*mB(ds))
    if even_x is not None: K=np.minimum(K,2*t*even_x(np.hypot(tau,np.maximum(tp-t,0))))
    g=np.where(tp<=2,1/np.sqrt(99),1.0) if gain else 1.0
    w=Wb(RR)*g/np.minimum(1,tp)
    return min(1,t)**outw*np.sum(ok*(RR>exclR)*K*w*dA)
tl=[0.003,0.01,0.03,0.1,0.2,0.4,0.7,0.95,1.3,2.0,3.0]
cvar=(1.5**al)*((1+al)*2+0.344)
for (k,dr,lab) in [(26,0,'S26'),(26,1,'O26')]:
    M=mus(k,dr,rg); m1,m2,m3=itp(M[1]),itp(M[2]),itp(M[3])
    sk=np.sqrt(k)
    Gd=[sk*F(t,m1,m2) for t in tl]; Gd0=[sk*F(t,m1,m2,gain=False) for t in tl]
    Ia=lambda R: np.trapezoid(2*np.pi*M[2]*rg**(1+al)*(rg<=R),rg)
    bH=[];bS=[]
    for t in tl:
        tt=min(t,1); R=tt/2; gW=1.09/np.sqrt(99)
        cH=gW*tt**2*(2/tt)**(1+al)*Ia(R)
        pv=1/(2*nu)+2*np.pi*R*m1(R)
        far=F(t,m2,m3,exclR=R,outw=2)
        bH.append(cH); bS.append(cvar*cH+gW*tt*pv+far)
    print(f"{lab}: d1/2 (gain) t<=1 max {max(Gd[:8]):.2f}, interior t=3: {Gd[-1]:.2f}; nogain t<=1 max {max(Gd0[:8]):.2f}, t=3 {Gd0[-1]:.2f}")
    print(f"   b: [H] coef max {max(bH):.1f}  s coef max {max(bS):.1f}  (nu^-1={1/nu:.1f});  bS(t)={[round(x,1) for x in bS]}")
    if dr==0:
        V0,V1=velmus(k,rg); v0,v1=itp(V0),itp(V1)
        E=[F(t,v0,v1,even_x=v1,outw=0) for t in tl]; E0=[F(t,v0,v1,even_x=v1,gain=False,outw=0) for t in tl]
        print(f"   e-sup via velocity Green (sup data only): gain {[round(x,1) for x in E]} ; nogain max t<=1 {max(E0[:8]):.1f}")
# ---- 44 (b): interior full-plane b row per 24 §2.2 "G -> b, direct majorant" ----
for (k,dr,lab) in [(26,1,'O26')]:
    M=mus(k,dr,rg); m1=itp(M[1])
    Ia=lambda R: np.trapezoid(2*np.pi*M[2]*rg**(1+al)*(rg<=R),rg)
    cH=1.75*Ia(0.5); pv=1/(2*nu)+2*np.pi*0.5*m1(0.5)
    far=np.trapezoid(2*np.pi*rg*M[2]*Wb(rg)*(rg>=0.5),rg)
    cS=1.75*(3.42*1.75*2**-0.25*Ia(0.5)+pv)+far
    th=0.0893
    print(f"INTERIOR {lab} Omega={Om}: c_s={cS:.1f}  c_H={cH:.2f}  B_int=max(c_s,c_H/theta*)={max(cS,cH/th):.1f}")
