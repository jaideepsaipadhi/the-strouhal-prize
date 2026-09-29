"""Rigorous-scheme sizing: split S Q = P_L S Q P_L + (I-P_L) S Q + P_L S Q (I-P_L), P_L = restriction to |eta|<=L.
If the two tail pieces are small, certification reduces to ONE finite interval-arithmetic matrix on [-L,L]."""
import numpy as np, sys
beta=2.0; lam=float(sys.argv[1]) if len(sys.argv)>1 else 10.0
Lbig=80.0; N=3200
eta=np.linspace(-Lbig,Lbig,N); h=eta[1]-eta[0]; w=(1+eta**2)**beta
g=np.exp(-eta**2/4); mg=g.sum()*h
s=np.sqrt(lam); d=4*(lam-1)
K=np.sqrt(lam/(np.pi*d))*np.exp(-(s*eta[:,None]-eta[None,:])**2/d)*h
Qm=np.eye(N)-np.outer(g,np.ones(N)*h)/mg
A=K@Qm; Wh=np.sqrt(w*h); B=(Wh[:,None]*A)/Wh[None,:]
nrm=lambda X: np.linalg.svd(X,compute_uv=False)[0]
print(f'lambda={lam}  full ||S Q|| = {nrm(B):.6f}')
print(f'{"L":>6} {"P S Q P":>12} {"(I-P) S Q":>12} {"P S Q (I-P)":>13} {"sum":>10}')
for L in (5,8,10,15,20,30):
    m=np.abs(eta)<=L; P=np.diag(m.astype(float)); IP=np.eye(N)-P
    a=nrm(P@B@P); b=nrm(IP@B); c=nrm(P@B@IP)
    print(f'{L:6.0f} {a:12.6f} {b:12.6f} {c:13.6f} {a+b+c:10.6f}')
