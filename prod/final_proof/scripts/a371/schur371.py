"""371: Schur-test bounds (float, exploratory) for the L-free form of K𝓖 (368 add.2) on the half-line (odd class)."""
import numpy as np, os
L_=40.0; n=int(os.environ.get("NN","2001")); e=np.linspace(0,L_,n); h=e[1]-e[0]
wq=np.trapezoid if hasattr(np,'trapezoid') else np.trapz
w=np.where(e<=6,np.exp(e**2/4),np.exp(9)*(e/6)**6.92)
import os
P=float(os.environ.get('VP','2')); E1=float(os.environ.get('VE','3')); i1=np.searchsorted(e,E1)
v=np.where(e<=E1, w, w[i1]*((1+E1**2)/(1+e**2))**P)
G=np.exp(-e**2/4); Gp=-e/2*G; Gpp=(e**2/4-.5)*G
pD=e*G/2; pDp=(1-e**2/2)*G/2; c1=-pD-e*pDp/2
H=np.tril(np.ones((n,n))); Fk=np.triu(np.ones((n,n)),1)+0.5*np.eye(n)   # F kernel 1[s>eta]; J kernel 1[s<eta]
Jk=np.tril(np.ones((n,n)),-1)+0.5*np.eye(n)
Sk=np.minimum.outer(e,e)                                               # S = JF kernel min(eta,s)
qw=np.full(n,h); qw[0]=qw[-1]=h/2                                       # quadrature weights in s
def schur(K, wout, win, hs):
    """|| T ||_{L2_win -> L2_wout}, T f(eta) = int K(eta,s) f(s) ds; best over test fns hs"""
    Kt=np.abs(K)*np.sqrt(wout)[:,None]/np.sqrt(win)[None,:]
    best=np.inf
    for t in hs:
        A=(Kt*(t*qw)[None,:]).sum(1)/t; B=(Kt*(t*qw)[:,None]).sum(0)/t
        best=min(best,np.sqrt(A.max()*B.max()))
    hsn=np.sqrt(((Kt**2)*qw[None,:]*qw[:,None]).sum())
    if os.environ.get('PERRON'):
        Q=np.sqrt(qw)[:,None]*Kt*np.sqrt(qw)[None,:]; best=min(best,np.linalg.norm(Q,2))
    return min(best,hsn)
def tests(win,wout):
    return [np.ones(n), win**-0.5, wout**-0.5, (win*wout)**-0.25, (1+e)**-1, (1+e)**-2]
def op(K,wout,win): return schur(K,wout,win,tests(win,wout))
D=lambda a,K: a[:,None]*K
mult=lambda a,wout,win: np.sqrt((a**2*wout/win).max())
r={}
r['B_wv']   = mult(np.ones(n),v,w) + op(D(e/2,Fk),v,w)
Nk = np.diag(G/qw) - D(c1,Fk) + D(pDp*e/2,Fk)
r['N_ww']   = mult(G,w,w) + op(-D(c1,Fk)+D(pDp*e/2,Fk),w,w)
SN = Sk@(qw[:,None]*Nk)           # composite kernel
r['SN_wv']  = op(SN,v,w)
Gt = -2*(Jk*Gp[None,:]) - Sk*Gpp[None,:]
r['Gt_vv']  = mult(G,v,v) + op(Gt,v,v)
r['SpD_vv'] = op(Sk*pDp[None,:],v,v)
r['pD_vw']  = mult(pDp,w,v)
r['K_ww']   = op(D(pDp,Sk),w,w)
e0=0.16716
r['X_vv']=op(np.diag(G/qw)+Gt+Sk*pDp[None,:],v,v)
r['M_ww']=1+r['K_ww']; q=e0*min(r['Gt_vv']+r['SpD_vv'], r['X_vv'])
r['q_chi']=q
r['BSN']=1+min(op(D(e/2,Fk)+e0*SN,v,w),op(D(e/2,Fk)-e0*SN,v,w)*0+max(op(D(e/2,Fk)+e0*SN,v,w),op(D(e/2,Fk)-e0*SN,v,w)))
KG = r['pD_vw']*min(r['B_wv']+e0*r['SN_wv'], r['BSN'])/(1-q) if q<1 else np.inf
r['KG']=KG; muR=r['N_ww']+0.25+KG; r['muR']=muR
cS=r['K_ww']/(1-e0*r['M_ww']) if e0*r['M_ww']<1 else np.inf; r['cS']=cS
Gb=(1+e0*cS)*(1-e0)**-0.5*np.exp(2*e0*muR/(1-e0)); r['G_bound']=Gb
for k,val in r.items(): print(f"{k:8s} {val:.4f}")
