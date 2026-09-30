# 248: Groenwall tail lemma T_G with (i) absolute-unit eps_f, (ii) eta-proportional drift (exact barrier geometry),
# (iii) the kappa-coefficient acting on d_tau Psi, (iv) C_mv(eta_b) with plateau covering eta_b.  float grids (IND-level).
import numpy as np, sys
nu=2/65; R0=200.; be=13.; D=1.3635; A=D/np.sqrt(4*np.pi*nu); T=be*A*np.sqrt(nu); e0=R0**-0.5
kG=(8*np.pi)**-0.25; duh=1.7085418
def cmv(L):
    e=np.linspace(L,L+3,3001); return (duh+kG*4/3*np.max(e/2*np.pi/6*np.abs(np.sin(np.pi*(e-L)/3))))*np.exp(1.25)*1.00001
def Mf(m): return np.sqrt((1-np.exp(-2*m))/(2*m))/(1-np.exp(-m))
def geo(x,eta):
    s=nu*eta**2/x; q=np.sqrt(1+s); d=nu*eta**2/(q+1)
    m0=be*(d*(1-2*nu*be)+nu)/q-1-T*eta*np.exp(-eta**2/4)
    xdxd=nu*eta**2*s/(2*q*(q+1)**2)            # x d_x d at fixed eta (= d_tau d)
    detad=nu*eta/q*1.0              # d_eta d  (per unit eta)  -> drift cost beta*|b|*d_eta d
    return m0,xdxd,detad
def lnB(eb,th,F0,F1,B0,H=2000.,HC=60.,E0=None,tmax=30.,nt=601,ne=1200,cm=None,verbose=False):
    ef=e0*F0; c0=e0*(F0+F1); kd=e0*B0
    if ef>=1: return np.inf,None
    eta=np.unique(np.concatenate([np.linspace(eb,60,ne),np.geomspace(60,H,200)]));E0=2*F0 if E0 is None else E0; mst,_,_=geo(R0,np.array([eb])); mst=mst[0]
    if mst<=0: return np.inf,None
    # check min over eta at R0 is at eta_b (236); use the min anyway
    m0R,_,_=geo(R0,eta); mst=min(mst,m0R.min())
    ts=np.linspace(0,tmax,nt); loss=[]
    for t in ts:
        x=R0*np.exp(t); w=np.exp(-t/2); m0,xd,de=geo(x,eta)
        eps=e0*w*np.where(eta<=HC,F0,np.minimum(F0,E0/eta))
        rate=(m0-eps*be*xd)/(1+eps)-(c0*w+kd*w*be*de)/(1-eps)
        loss.append(max(0.,np.max((1-th)*mst-rate)))
    G=np.trapezoid(loss,ts)
    C=cm if cm is not None else cmv(eb)
    val=0.2*eb**2+np.log(C*Mf((1-th)*mst))+G-np.log(1-ef)
    return val,(mst,G,C)
def opt(F0,F1,B0,**k):
    best=(np.inf,)
    for eb in np.arange(4.0,14.01,0.1):
        for th in np.arange(0,0.96,0.05):
            v,info=lnB(eb,th,F0,F1,B0,nt=61,ne=250,**k)
            if v<best[0]: best=(v,eb,th,info)
    # refine
    v,eb,th,_=best; b2=best
    for e2 in np.arange(eb-0.05,eb+0.051,0.01):
        for t2 in np.arange(max(0,th-0.05),min(0.99,th+0.051),0.01):
            vv,info=lnB(e2,t2,F0,F1,B0,**k)
            if vv<b2[0]: b2=(vv,e2,t2,info)
    return b2
if __name__=='__main__':
    F0,F1,B0=map(float,sys.argv[1:4]); lab=sys.argv[4]
    v,eb,th,(mst,G,C)=opt(F0,F1,B0)
    print('%-26s F0 %.3f F1 %.3f B0 %.3f | lnB %.3f B %.3e eta_b %.2f th %.2f m* %.4f G %.3f Cmv %.4f eps_f %.4f kd %.4f'%(lab,F0,F1,B0,v,np.exp(v),eb,th,mst,G,C,e0*F0,e0*B0))
