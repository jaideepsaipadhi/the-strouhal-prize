"""901 Lemma E:  ikW v + u.grad v - nu Lap v + grad p = f, div u = div v = 0, v in H1_0 (any open set), M=sup|u| :
 real part  nu|grad v|^2 <= |f||v| ;  imaginary part  kW|v|^2 <= M|grad v||v|+|f||v|  =>  |v|/|f| <= s^2,  s=(M/sqrt(nu)+sqrt(M^2/nu+4kW))/(2kW).
Test: shear flow u=(U(y),0) (div-free), harmonic k, streamwise wavenumber a, scalar streamfunction (Orr-Sommerfeld) without production; true norm vs bound."""
import numpy as np
nu,W=.04,.383158668
s2=lambda k,M,W=W:((M/nu**.5+(M*M/nu+4*k*W)**.5)/(2*k*W))**2
print('k  bound(M=1)  bound(M=1.05)  exact uniform flow 1/min|symbol|')
xi=np.linspace(0,3,300001)
for k in (1,2,3,4,8,16): print('%2d %9.2f %9.2f %9.2f   |grad v|/|f| <= %.1f'%(k,s2(k,1.),s2(k,1.05),1/np.abs(1j*(k*W-xi)+nu*xi**2).min(),(s2(k,1.05)/nu)**.5))
g=lambda x:2**.5*np.exp(-.5)*1.4/(np.pi**.5*4*nu*(x+20))
print('production: s2(1)*sup|grad u| at x =',' '.join('%d: %.2f'%(x,s2(1,1.05)*g(x)) for x in (100,400,735,1000,1500,2000,5000)))
N=400;L=60.;y=np.linspace(-L,L,N+2)[1:-1];h=y[1]-y[0];D2=(np.diag(np.ones(N-1),1)+np.diag(np.ones(N-1),-1)-2*np.eye(N))/h**2;D=(np.diag(np.ones(N-1),1)-np.diag(np.ones(N-1),-1))/(2*h)
def true(k,x):                                                            # velocity-L2 resolvent norm: operator on psi, forms with -Lap
    b=np.sqrt(4*nu*(x+20));d=1.4/(np.pi**.5*b);U=1-d*np.exp(-y*y/b**2);Uy=2*y/b**2*d*np.exp(-y*y/b**2);best=0
    for a in np.linspace(-.6*k,-.2*k,41):
        A=a*a*np.eye(N)-D2;Li=np.linalg.cholesky(A)                          # |v|^2 = psi^H A psi
        T=D.T@(U[:,None]*D);T=.5*(T+T.T)+a*a*np.diag(U)                     # <u.grad v, w> transport form
        B=1j*k*W*A+1j*a*T+nu*A@A
        S=np.linalg.solve(Li,np.linalg.solve(Li,B).conj().T).conj().T;best=max(best,1/np.linalg.svd(S,compute_uv=False)[-1])
    return best
for x in (100,1000): print('Gaussian shear at x=%d: transport only %.1f  (bound %.1f)'%(x,true(1,x),s2(1,1.)))
