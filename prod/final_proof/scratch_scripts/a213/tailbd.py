# Proved-form tail bound for C_free (see 213 §2). Vectorised quadrature (IND); upper-sum variant for monotone pieces noted in doc.
import numpy as np, sys
nu=2/65; R0=200.0
S=np.geomspace(1e-12,1e6,3000); lS=np.log(S)
def T(N,th):
    x=R0+S; tau=np.log1p(S/R0); q=np.exp(-tau)
    pre=q**((1-th)*(N-1)-th)*0.5/np.sqrt(np.pi*(-np.expm1(-2*th*tau)))
    out=np.empty_like(S)
    for i,(s,xx,p,qq) in enumerate(zip(S,x,pre,q)):
        sc=np.sqrt(2*s/nu/xx*R0)+1e-300
        e=np.concatenate([np.linspace(0,sc,400,endpoint=False),sc*np.geomspace(1,1e4,800)])
        f=np.sqrt(p*np.exp(-(e*e/2)/(1+qq**th)))/(np.sqrt(xx*xx+nu*xx*e*e)-R0)
        out[i]=2*np.trapezoid(f,e)/np.sqrt(xx)/(2*np.pi)
    # ∫ out ds = ∫ out*s dln s
    return np.trapezoid(out*S,lS) + out[0]*S[0]*4  # [0,S0] piece: out ~ s^{-3/4}
for N in [int(v) for v in sys.argv[1].split(',')]:
    r=[(T(N,th),th) for th in [0.3,0.5,0.7,0.85]]
    print('N %d  '%N+'  '.join('th %.2f: %.4e'%(th,v) for v,th in r),flush=True)
