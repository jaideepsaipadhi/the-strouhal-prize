# 247: potential completion of the f_sigma column: W-weighted sup of grad(phi), tail rows, Z2/Y update. IND (float + mpmath quad).
import numpy as np, mpmath as mp, sys
mp.mp.dps=20
import os
nu=2/65.; R0=float(os.environ.get('R0V','200')); S=np.sqrt(np.pi*nu)          # sqrt(pi nu)
e0=float(os.environ.get('DD','1.3635'))/np.sqrt(4*np.pi*nu)/np.sqrt(R0); cphi=np.sqrt(R0*nu)
Ja=3.493738; c1=e0*Ja/(2*np.sqrt(np.pi))          # m' = c1(2t+1), m'' = c1(2 t2 + 2t + 1/2)
m=2*e0*Ja/np.sqrt(np.pi)
lr=R0/2; s0=R0-lr                                 # interior ramp [R0-lr, R0], C2 smootherstep, max slope 15/8
def consts(t,t2):
    mp1=c1*(2*t+1); mp2=c1*(2*t2+2*t+0.5)
    cr=2*S*mp1/R0*lr/2                              # rerouted ramp flux (-> Q border)
    Qb=2*S*m+cr
    return mp1,mp2,cr,Qb
def B(x,y,t,t2):
    mp1,mp2,cr,Qb=consts(t,t2); ay=abs(y)
    # (a) dipole form (IBP from s0 where Q=0)
    if ay>0: Id=(np.pi/2-np.arctan2(s0-x,ay))/ay
    else: Id=(1/(s0-x) if x<s0 else np.inf)
    best=Qb*Id/(2*np.pi)
    # (b) window form, symmetric window [x-L,x+L] inside [s0,inf)
    if x>s0:
        for L in (x-s0)*np.array([0.05,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,0.999]):
            lo=x-L
            qx=2*S*mp1/max(x,R0)
            qp=0.
            if lo<R0: qp=max(qp,1.875*2*S*mp1/(R0*lr))
            if x+L>=R0: qp=max(qp,2*S*(mp2+mp1)/max(lo,R0)**2)
            best=min(best,qx/2+L*qp/np.pi+2*Qb/(np.pi*L))
    return best
W=lambda x,y: np.sqrt((1+np.hypot(x,y))*(1+np.hypot(x,y)-x))
def supW(t,t2):
    b=0;arg=None
    for lr_ in np.linspace(np.log(R0),np.log(1e9),120):
        r=np.exp(lr_)
        for th in np.concatenate([np.linspace(0,0.2,200),np.linspace(0.2,np.pi,200)]):
            x,y=r*np.cos(th),r*np.sin(th); v=W(x,y)*B(x,y,t,t2)
            if v>b: b,arg=v,(r,th)
    return b,arg
def elltot(eta,t,t2):   # sup_x sqrt(x) B(x, eta sqrt(nu x)) over x>=R0
    return max(np.sqrt(x)*B(x,eta*np.sqrt(nu*x),t,t2) for x in np.exp(np.linspace(np.log(R0),np.log(1e9),300)))
a=lambda h: 1/mp.sqrt(1+nu*h*h/2)
G=lambda h: mp.e**(-h*h/4); Gp=lambda h: abs(h)/2*mp.e**(-h*h/4)
gam=3.6
def wn(fun,lo=6,hi=57): return mp.sqrt(mp.quad(lambda h: fun(h)**2*h**gam,[lo,10,20,hi]))
Spar=wn(lambda h:2*cphi*a(h)**2); Z2par=float(os.environ.get('Z2P','1417'))
print('check source norm %.2f ; m=%.5f c1=%.5f S=%.5f'%(Spar,m,c1,S))
for t,t2 in [tuple(map(float,os.environ.get('TT','1 1').split()))]:
    mp1,mp2,cr,Qb=consts(t,t2)
    CW,arg=supW(t,t2)
    etas=np.linspace(6,57,35); ell=np.array([elltot(e,t,t2) for e in etas])
    fl=lambda h: float(np.interp(float(h),etas,ell))*1.02   # 2% safety on grid interpolation (IND)
    xr=wn(lambda h:2*(cphi*a(h)*np.sqrt(2)*fl(h) + m*G(h)*cphi*a(h) + 2*m*Gp(h)*a(h)))
    dz=Z2par*xr/Spar
    lcore=max(np.sqrt(2)*elltot(e,t,t2)/float(a(e)) for e in np.linspace(0,6,13))
    ell235=S/np.sqrt(R0)*mp1
    kap=max(m,m*0.43553/cphi,lcore+ell235)
    core=((1+kap)**2-1)*float(os.environ.get('BASE23','23'))
    print('t %4.1f t2 %4.1f | m\' %.4f m\'\' %.4f c_r %.4e Qbar %.4f | C_W^phi %.4f at r=%.3g th=%.3f | ell_tot(6) %.4e (57) %.4e [235 ell %.4e] | tail norm %.3f dZ2_tail %.1f | core kappa %.3f dZ2_core %.1f'%(t,t2,mp1,mp2,cr,Qb,CW,arg[0],arg[1],ell[0],ell[-1],ell235,xr,dz,kap,core))
    sys.stdout.flush()
