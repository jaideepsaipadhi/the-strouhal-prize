# 289 §2-§3: 283's majorant with (i) N1-corrected couplings, (ii) c_J,eff from 284 per block, (iii) R200-trace amplitudes,
# (iv) c_N = 7.47, W = (x/R0)^{1/4}; U' thresholds per K_c incl. the c_nl rows of cnl289. numpy float => IND.
# N1 fix (289 §2): the d_x acting on an unknown h_l is bounded through the equation d_x phi_l = A_l phi_l + g_l (right-preconditioned):
#   |lam_l|  ->  Lam_l := |lam_l|(1 + eps/|c_l|) + ||M_l||/|c_l| + (1 + C_OU)/G_W(gam_l,0),  C_OU = 1 (IND)
import sys, os, numpy as np
sys.path.insert(0,os.path.join(os.path.dirname(__file__),'..','a283')); import perron283 as P
nu=P.nu; R=P.R; eps=0.155; M1=1.625e-2; COU=1.0
from cnl289 import Gw as GW1
_G={}
def Gl(l):
    if l not in _G: _G[l]=GW1(P.gam(l))
    return _G[l]
def Lam(l):
    L=P.lam(l); c=abs(1-eps-2*nu*L); Ml=M1*abs(P.lam(1))/abs(L)
    return abs(L)*(1+eps/c)+Ml/c+(1+COU)/Gl(l)
Cold=P.Cl
def Cnew(l): return P.pre*(Lam(l)+P.deta) if l>0 else 0.0
def mat(A1,cJ1,cJ2,cN,amp,N1=True,Kmax=P.K):
    P.Cl=Cnew if N1 else Cold
    a=np.zeros(Kmax+70); a[1]=A1
    if amp=='trace': a[2]=8.1e-3*(A1/0.8)**2; a[3]=2.1e-3*(A1/0.8)**3; k0=4
    else: k0=2
    for k in range(k0,len(a)-1):
        cj=cJ1 if k==2 else cJ2
        a[k]=cj*(Cold(1)+Cold(k-1))*a[1]*a[k-1]*P.Gw(P.gam(k),k*P.g1,'e',0.0,0.0)
    af=lambda j:a[j] if j<len(a) else 0.0
    cJ=lambda j: cJ1 if j==1 else cJ2
    M=np.zeros((Kmax+1,Kmax+1)); kind,p='p',0.25
    for l in range(1,Kmax+1):
        if af(l)>1e-300: M[0,l]=2*cN*af(l)*P.Dw(float(l),kind,p)/P.Dw2
    for k in range(1,Kmax+1):
        M[k,0]=(abs(P.lam(k))+P.Mn)*P.s_w*af(k)*P.Gw(P.gam(k),k*P.g1,kind,p,0.0)
        for l in range(1,Kmax+1):
            v=0.0
            if l!=k: j=abs(k-l); v+=cJ(j)*(P.Cl(j)+P.Cl(l))*af(j)*P.Gw(P.gam(k),j*P.g1,kind,p,p)
            j=k+l; v+=cJ(j)*(P.Cl(j)+P.Cl(l))*af(j)*P.Gw(P.gam(k),j*P.g1,kind,p,p)
            M[k,l]=v
    P.Cl=Cold
    return M
def thresh(*args,**kw):
    lo,hi=0.0,4.0
    for _ in range(30):
        m=(lo+hi)/2; (lo,hi)=(m,hi) if P.perron(mat(m,*args,**kw))[0]<1 else (lo,m)
    return lo
# nonlocal S->S blocks n'_k (cnl289 ABS, M const; IND): k=1 6.19, 2 0.307, 3 0.478, 4 0.0835, 6 0.0411, 10 0.0179 (interp ~1/k^1.5 beyond)
NL={1:6.19,2:0.307,3:0.478,4:0.0835,5:0.06,6:0.0411}
nl=lambda k: NL.get(k, 0.0411*(6/k)**1.4)
def uprime(M,Kc,with_nl):
    c=list(range(0,Kc+1)); t=list(range(Kc+1,M.shape[0]))
    MT=M[np.ix_(t,t)]; w,V=np.linalg.eig(MT); i=np.argmax(abs(w)); qT=abs(w[i]); vT=np.abs(V[:,i].real); vT/=vT.max()
    cin=max(M[np.ix_([k],c)].sum()/vT[ii] for ii,k in enumerate(t)); cout=max(float(M[k,t]@vT) for k in c)
    qK=P.perron(M[np.ix_(c,c)])[0]
    nT=max(nl(k) for k in t) if with_nl else 0.0
    nK=max(nl(k) for k in c if k>0) if with_nl else 0.0
    Gs=(1-qT-nT)/(cin*cout) if qT+nT<1 else float('nan')
    return qT,cin,cout,qK,nT,nK,Gs
if __name__=="__main__":
    print("Lam_l vs |lam_l| (N1):",[(l,round(abs(P.lam(l)),4),round(Lam(l),4)) for l in (1,2,3,4,6,10)])
    print("C_l old/new:",[(l,round(Cold(l),4),round(Cnew(l),4)) for l in (1,2,3)])
    sc=[("cJ .15/.15 (old model)",0.15,0.15),("cJ .33/.15",0.33,0.15),("cJ .43/.15 (284 eff)",0.43,0.15),("cJ .43/.43 (uniform worst)",0.43,0.43)]
    print("--- A1* (q=1), c_N 7.47, W=(x/R0)^1/4, local model + N1 fix; columns: trace amplitudes | slaved amplitudes | trace, no N1 fix")
    for nm,c1,c2 in sc:
        print(f"  {nm:28s} {thresh(c1,c2,7.47,'trace'):.3f} | {thresh(c1,c2,7.47,'slaved'):.3f} | {thresh(c1,c2,7.47,'trace',N1=False):.3f}")
    print("--- U' at A1=0.80 (a2 8.1e-3, a3 2.1e-3), c_N 7.47; G* = (1-qT-nT)/(cin cout); nK = max core n'_k (must be absorbed in the core)")
    for nm,c1,c2 in sc:
        M=mat(0.80,c1,c2,7.47,'trace'); print(f"  {nm}: Perron q(0.80) = {P.perron(M)[0]:.3f}")
        for Kc in (1,2,3,4):
            for wn in (False,True):
                qT,cin,cout,qK,nT,nK,Gs=uprime(M,Kc,wn)
                print(f"     Kc={Kc} {'+c_nl' if wn else 'local'}: qT={qT:.3f} nT={nT:.3f} cin={cin:.3g} cout={cout:.3g} qK={qK:.3g} nK={nK:.3g} G*={Gs:.3g}")
