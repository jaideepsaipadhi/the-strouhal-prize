"""906: steady (k=0) energy modes of the mean far wake per unit length.  Parallel strip at station x: U(y)=1-A x^-1/2 exp(-y^2/(4 nu x)), lengths in w=sqrt(4 nu x), psi=phi(y)e^{i a x}.
 form nu|grad u|^2 + int U'(y) u v.  mu_j(a)>1-eta counted over a; Re_loc=(deficit*w)/nu is independent of x (self-similar)."""
import numpy as np,scipy.linalg as sl
nu=.04;F=1.4;Re=F/np.sqrt(np.pi)/nu;n=600;Y=60.;h=2*Y/(n+1);y=-Y+h*np.arange(1,n+1)
D2=(np.diag(-2*np.ones(n))+np.diag(np.ones(n-1),1)+np.diag(np.ones(n-1),-1))/h**2;D1=(np.diag(np.ones(n-1),1)-np.diag(np.ones(n-1),-1))/(2*h);G=np.exp(-y*y)
Up=Re*2*y*G                                                  # U'(y)*w^2/nu
print('local wake Reynolds number deficit*w/nu = %.1f'%Re)
for eta in (0.,.3,.5):
    al=np.exp(np.linspace(np.log(1e-3),np.log(12),160));N=[]
    for a in al:
        A=D2-a*a*np.eye(n);V=A.T@A;C=1j*a*(np.diag(Up)@D1);S=-(C+C.conj().T)/2*1.0       # u=psi_y, v=-ia psi
        L=np.linalg.cholesky(V+1e-12*np.eye(n));M=sl.solve_triangular(L,sl.solve_triangular(L,S,lower=True).conj().T,lower=True);m=np.linalg.eigvalsh((M+M.conj().T)/2);N.append((m>1-eta).sum())
        if eta==0 and a==al[np.argmin(abs(al-.5))]: print('largest mu at a=.5: %.1f'%m[-1])
    N=np.array(N);c=np.trapezoid(N,al)/np.pi                 # real modes per length w (a and -a)
    print('eta %.1f: modes per w: %.2f ; cut-off a %.2f ;'%(eta,c,al[N>0].max()),' number from x=48 to R1:',{R:int(c*(np.sqrt(R)-np.sqrt(48))/np.sqrt(nu)) for R in (400,2000,5000,10000,20000)})
