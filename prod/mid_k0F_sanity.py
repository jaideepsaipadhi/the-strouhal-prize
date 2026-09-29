# mid_k0F_sanity.py -- float sanity: exact kernel (scaled Bessel kve) vs hand bound P_hand; seconds.
import numpy as np
from scipy.special import kve
import mid_k0F_consts as M
def gradPhi(r,th,k):
    beta,b,dl,kp=M.pars(k); a=M.a; z1=r*np.cos(th)
    K0=kve(0,beta*r); K1=kve(1,beta*r); ph=np.exp(a*z1-beta*r)
    g1=a*K0-beta*np.cos(th)*K1; g2=-beta*np.sin(th)*K1
    return np.abs(ph)/(2*np.pi*M.nu)*np.sqrt(abs(g1)**2+abs(g2)**2)
def P_true(r,k,n=20000):
    th=np.linspace(0,2*np.pi,n,endpoint=False)
    return r*np.mean(gradPhi(r,th,k)*(1+r*(1-np.cos(th))))*2*np.pi
for r in (0.05,2,10,50,200,1000,3000):
    print(f"r={r}: P_hand={M.P_hand(r,1):.4g} P_true={P_true(r,1):.4g} ratio={M.P_hand(r,1)/P_true(r,1):.3g}")
rs=np.concatenate([np.linspace(1e-3,1,200),np.linspace(1,3000,6000)[1:]])
pt=np.array([P_true(r,1,4000) for r in rs])
print("M1 true (trapz, r<3000) ~", np.trapezoid(pt,rs))
