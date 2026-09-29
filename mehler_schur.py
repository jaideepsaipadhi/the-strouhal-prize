"""Fully certifiable route: bound ||B||_2 <= sqrt(||B||_1 ||B||_inf) (max column sum x max row sum) -- both are
interval-arithmetic-trivial, the same technique the near zone already uses. B = weighted matrix of S Q."""
import numpy as np, sys
beta=2.0; Lbig=60.0; N=2400
eta=np.linspace(-Lbig,Lbig,N); h=eta[1]-eta[0]; w=(1+eta**2)**beta
g=np.exp(-eta**2/4); mg=g.sum()*h
print(f'{"lambda":>8} {"||SQ||_2":>10} {"sqrt(|1|*|inf|)":>16} {"loss":>7}  {"q=+0.0854":>10} {"shells":>7} {"total":>10}')
S=np.log(3.3e12/300.)
for lam in (10.,30.,100.,300.,1e3,1e4):
    s=np.sqrt(lam); d=4*(lam-1)
    K=np.sqrt(lam/(np.pi*d))*np.exp(-(s*eta[:,None]-eta[None,:])**2/d)*h
    Qm=np.eye(N)-np.outer(g,np.ones(N)*h)/mg
    A=K@Qm; Wh=np.sqrt(w*h); B=(Wh[:,None]*A)/Wh[None,:]
    n2=np.linalg.svd(B,compute_uv=False)[0]
    sch=np.sqrt(np.abs(B).sum(0).max()*np.abs(B).sum(1).max())
    q=sch+0.0854; n=S/np.log(lam)
    print(f'{lam:8.3g} {n2:10.5f} {sch:16.5f} {sch/n2:7.2f}  {q:10.4f} {n:7.1f} {q**n if q<1 else float("inf"):10.3e}')
