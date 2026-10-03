# 261: Biot-Savart velocity on U={r>R0,x<R0} (numpy/mpmath float, IND). OMP_NUM_THREADS=1 python3 bsU261.py
import numpy as np, mpmath as mp, sys
nu=2/65; R0=float(__import__("os").environ.get("R0","200")); lam0=0.98; Rc=6.0; c=lam0+0.75; gam=4*c
Fm=lambda t: ((t/2)*np.sqrt(t*t-16*c)-8*c*np.log(t+np.sqrt(t*t-16*c)))/4
FR=Fm(Rc)
def lw(e):  # log w
    e=np.abs(e); return np.where(e<=Rc, e*e/4, 2*(e*e/8-(Fm(np.maximum(e,Rc))-FR)))
# T(eta)=int_eta^inf 1/w  (tabulate on grid, tail analytic)
EG=np.linspace(0,2000,400001); iw=np.exp(-lw(EG)); dE=EG[1]-EG[0]
cum=np.concatenate([[0],np.cumsum((iw[1:]+iw[:-1])/2*dE)]); Ttab=cum[-1]-cum + EG[-1]/((gam-1)*np.exp(lw(EG[-1])))
Tf=lambda e: np.interp(np.abs(e),EG,Ttab)
cf=np.sqrt(Tf(0)/2); print('c_f check %.6f (0.941412)'%cf)
tf=lambda e: np.sqrt(Tf(e)/2)          # |f| <= N0 tf(eta)  (243 1.1)
# ---------------- (A) barrier (1+s)^-q, p=0: min r(1+s) LF/F, |d1|<=0.2, r|d2|<=1
def lam(r,s,q,D1=0.2,c2=1.0):
    main=q*s/(r*(1+s)); diff=nu*((2*q*q+2*q)*s/(r*(1+s)**2)-q/(r*(1+s)))
    dt=D1*q*s/(r*(1+s))+(c2/r)*q*np.sqrt(2*s/r)/(1+s)
    return main-diff-dt
m_of={}
PART=sys.argv[1] if len(sys.argv)>1 else 'ABC'
for q in ([0.5,1.0,1.1,1.15,1.2,1.25,1.35,1.5,1.7,1.72] if 'A' in PART else []):
    best=1e9
    for r in np.geomspace(R0,1e6,300):
        s=np.concatenate([np.linspace(0,5,20001),np.geomspace(5,2*r,4000)])
        v=(lam(r,s,q)*r*(1+s)).min(); best=min(best,v)
    m_of[q]=best
    # traces: x=R0 line (per sqrt(N0N1)); arc (per e_in)
    e=np.concatenate([np.linspace(0,400,40001),np.geomspace(400,1e8,2000)])
    Kline=nu**-.5/R0*np.max((1+nu*e*e/2)**q*np.exp(-lw(e)/2))
    Karc=401**(q-.5)/np.sqrt(201)
    print('q=%.2f  m=min r(1+s)LF/F=%.4e (ampl %.1f)  K_line=%.4e*sqrt(N0N1)  K_arc=%.4e*e_in'%(q,best,1/best,Kline,Karc))
print('max q allowed by x=R0 trace tail (w~eta^gam): q < gam/4 = %.3f'%(gam/4))
# ---------------- (B) wake-induced velocity at z in closure(U)
def zgrid():
    Z=[]
    for r in np.concatenate([[R0,R0+0.01,R0+0.1,R0+0.5,R0+1,R0+2,R0+5],np.geomspace(R0+10,1e6,22)]):
        p0=np.arccos(min(1,R0/r))
        for ph in np.concatenate([p0+np.geomspace(1e-6,1e-2,6)*(np.pi-p0),np.linspace(p0,np.pi,24)]):
            if ph<=np.pi: Z.append((r*np.cos(ph),r*np.sin(ph)))
    return np.array(Z)
Z=zgrid(); W=np.sqrt((1+np.hypot(*Z.T))*(1+np.hypot(*Z.T)-Z[:,0]))
eta=np.concatenate([-np.geomspace(0.02,400,500),np.linspace(-6,6,241),np.geomspace(0.02,400,500)]); eta=np.unique(eta)
deta=np.gradient(eta)
def wake(ell,rho=1.0):
    # S2: x'>R0+ell, IBP in y': |u|<=(1/2pi) int |Phi|/|z-z'|^2, |Phi|<=x'^-1/2 N0 tf(eta); dy'=sqrt(nu x')deta
    xp=R0+ell+np.concatenate([np.linspace(0,1,21)[:-1]*ell*0+0,[]]) if False else None
    xs=np.unique(np.concatenate([R0+ell+np.geomspace(1e-3,1e8,300)-1e-3]))
    dx=np.gradient(xs); X=1e8+R0
    tv=tf(eta)*deta; Mt=tv.sum()
    uA=np.zeros(len(Z)); uB=np.zeros(len(Z))
    x1=R0+np.linspace(0,ell,41); dx1=np.full(41,ell/40); dx1[[0,-1]]/=2
    ow=np.exp(-lw(eta)/2)*deta
    for i,(x,y) in enumerate(Z):
        yp=np.sqrt(nu*xs)[:,None]*eta[None,:]
        d2=(xs[:,None]-x)**2+(yp-y)**2
        uA[i]=(np.sqrt(nu)*(tv[None,:]/d2).sum(1)*dx).sum()/(2*np.pi) + np.sqrt(nu)*Mt/(X-x)/(2*np.pi)
        # S1: direct kernel, |omega|<= nu^-1/2 x'^-1 sqrt(N0N1) w^-1/2 ; int f/|w| <= M_loc 2pi rho + int f/max(|w|,rho)
        yp1=np.sqrt(nu*x1)[:,None]*eta[None,:]
        d=np.sqrt((x1[:,None]-x)**2+(yp1-y)**2)
        I=((nu**-.5/x1*np.sqrt(nu*x1))[:,None]*ow[None,:]/np.maximum(d,rho)).sum(1)@dx1
        el=max(abs(y)-rho,0)/np.sqrt(nu*(R0+ell)) if (R0-x)<rho else 1e9
        Mloc=nu**-.5/R0*np.exp(-lw(el)/2) if el<1e8 else 0.0
        uB[i]=(I+Mloc*2*np.pi*rho)/(2*np.pi)
    return uA,uB
for ell in ([1.0,5.0,20.0] if 'B' in PART else []):
    uA,uB=wake(ell)
    iA=np.argmax(W*uA); iB=np.argmax(W*uB)
    print('ell=%g: sup W|u_S2| <= %.4f N0 (at %s)   sup W|u_S1| <= %.4f sqrt(N0N1) (at %s) | unweighted %.3e N0, %.3e sqrt(N0N1) | arc-sup W: %.4f, %.4f'%(
        ell,(W*uA)[iA],np.round(Z[iA],2),(W*uB)[iB],np.round(Z[iB],2),uA.max(),uB.max(),
        (W*uA)[np.hypot(*Z.T)<=R0+1e-9].max(),(W*uB)[np.hypot(*Z.T)<=R0+1e-9].max()))
    # far behaviour: W*u at largest r
    big=np.hypot(*Z.T)>5e5; print('   at r~1e6: max W|u_S2| %.4f, W|u_S1| %.4f'%((W*uA)[big].max(),(W*uB)[big].max()))
sys.stdout.flush()
# ---------------- (C) U-self velocity with |omega|<=K(1+s)^-q (polar quadrature centered at z; rho-trick)
th=np.linspace(0,2*np.pi,721)[:-1]; dth=th[1]-th[0]
rr=np.concatenate([np.linspace(0,1,41)[1:],np.geomspace(1.02,3e7,500)]); dr=np.gradient(rr)
def uself(q,rho=1.0):
    out=[]
    for (x,y) in Z[::3]:
        X=x+rr[:,None]*np.cos(th); Y=y+rr[:,None]*np.sin(th); R=np.hypot(X,Y)
        f=np.where((R>R0)&(X<R0),(1+R-X)**-q,0.0)
        I=(f*(rr/np.maximum(rr,rho))[:,None]).sum(1)@dr*dth
        tail=2*np.pi*(3e7)**(1-q)/(q-1)*2   # r'>3e7: (1+s')>=r'-R0 roughly, crude x2
        out.append((I+tail)/(2*np.pi))
    return np.array(out)
Zs=Z[::3]; Ws=W[::3]
for q in ([1.25,1.5,1.7] if 'C' in PART else []):
    u=uself(q); i=np.argmax(u); j=np.argmax(Ws*u)
    big=np.hypot(*Zs.T)>5e5; mid=(np.hypot(*Zs.T)>5e4)&(np.hypot(*Zs.T)<1.5e5)
    print('q=%.2f U-self per K: sup|u| %.4f (at %s)  sup W|u| on grid %.2f (at %s); W|u| max near r=1e5: %.2f, r=1e6: %.2f'%(q,u[i],np.round(Zs[i],1),(Ws*u)[j],np.round(Zs[j],1),(Ws*u)[mid].max(),(Ws*u)[big].max()))
