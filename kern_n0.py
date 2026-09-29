# n=0 kernel norms via Carlson-Beurling. Survivors at n=0 (nτ=0): K1=e^{Λ-t}, K2=-ik e^{Λ-t}/Λ0, K3=k e^{Λ-t}/(Λ0Λ+), K6=Λ-/Λ0 e^{Λ-t}
import numpy as np; from scipy.integrate import quad
def L(k): L0=np.sqrt(1+4*k*k); return L0,(1-L0)/2,(1+L0)/2
def sym(name,k,t):
    L0,Lm,Lp=L(k); E=np.exp(Lm*t)
    return {'K1':E,'K2':k*E/L0,'K3':k*k*E/(L0*Lp),'K8':-(1+L0)/(2*L0)*E,'K6':Lm/L0*E}[name]
def dsym(name,k,t,h=1e-6): return (sym(name,k+h,t)-sym(name,k-h,t))/(2*h)
I=lambda f: 2*quad(f,0,np.inf,limit=800,epsabs=0,epsrel=1e-9)[0]
for nm in ['K3','K8']:
    rows=[]
    for t in [1e-2,1,1e2,1e4]:
        n2=np.sqrt(I(lambda k:sym(nm,k,t)**2)); d2=np.sqrt(I(lambda k:dsym(nm,k,t)**2))
        rows.append((t,np.sqrt(n2*d2),n2/np.sqrt(2*np.pi),I(lambda k:abs(sym(nm,k,t)))/(2*np.pi)))
    a=[np.log(rows[i+1][j]/rows[i][j])/np.log(100) for i in (0,2) for j in (1,2,3)]
    print(nm,'L1,L2,Linf at t=1e-2,1,1e2,1e4:',' | '.join(f"{r[1]:.3g},{r[2]:.3g},{r[3]:.3g}" for r in rows))
    print('   slopes small-t (L1,L2,Linf):',np.round(a[:3],3),' large-t:',np.round(a[3:],3))
