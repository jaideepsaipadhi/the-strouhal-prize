"""906: check of Theorem D on a model with a known inverse.  Time-periodic, harmonics |k|<=K, 1-D Dirichlet on (0,40):
 L u = Om u_t + U u_x - nu u_xx - s(x,t) u.  Energy modes from the time-majorant; certificates z_i spoiled at random to relative H^-1 residual rel."""
import numpy as np,scipy.linalg as sl,sys
n,Kh,nu,Om,Lx=240,4,.04,.383,40.;h=Lx/(n+1);x=h*np.arange(1,n+1);nt=2*Kh+1
D2=(np.diag(2*np.ones(n))-np.diag(np.ones(n-1),1)-np.diag(np.ones(n-1),-1))/h**2;D1=(np.diag(np.ones(n-1),1)-np.diag(np.ones(n-1),-1))/(2*h)
t=2*np.pi*np.arange(nt)/nt;Dt=np.array([[0 if i==j else .5*(-1)**(i-j)/np.sin((t[i]-t[j])/2) for j in range(nt)] for i in range(nt)])
smax=lambda x:.6*np.exp(-x/4)+.03/(1+x/10);s=np.array([smax(x)*(.55+.45*np.cos(q-1.0*x)) for q in t])
L=np.kron(Om*Dt,np.eye(n))+np.kron(np.eye(nt),.9*D1+nu*D2)-np.diag(s.ravel());H=np.kron(np.eye(nt),D2);C=np.linalg.cholesky(H)   # |C^T u| = |grad u|
eta=.3;mu,V=sl.eigh(np.diag(smax(x))/nu,D2);I=mu>1-eta;E=np.kron(np.eye(nt),V[:,I]);muI=np.tile(mu[I],nt);N=E.shape[1]
Li=np.linalg.inv(L);Gt=np.linalg.norm(C.T@Li@C,2);print('unknowns %d, energy modes %d x %d times = %d, true gain H^-1->H^1: %.1f (coercive part alone would be %.1f)'%(n*nt,I.sum(),nt,N,Gt,1/(eta*nu)))
rng=np.random.default_rng(1);B=H@E                                      # e_i(u)=(B^T u)_i
for rel in (0,.003,.01,.03):
    P=rng.normal(size=B.shape);P=C@(P/np.linalg.norm(P,axis=0))*rel;Z=np.linalg.solve(L.T,B+P)   # L^T Z = B + P, each residual has H^-1 norm rel
    W=np.sqrt(nu*(muI-1+eta));R=np.linalg.norm(sl.solve_triangular(C,P,lower=True)*W,2);a=eta*nu     # sum beta_i rho_i(u)^2 <= R^2 |grad u|^2
    if R*R>=a: print('rel %.3f: test fails, R^2=%.4f >= %.4f'%(rel,R*R,a));continue
    ze=np.linalg.norm((C.T@Z)*W,2);A=a-R*R;b=1+2*ze*R;crude=(b+np.sqrt(b*b+4*A*ze**2))/(2*A)
    # sharp form: f = proj on span(Z~) + f', f'(Z)=0, in the H^-1 geometry
    Y=C.T@Z;Q=np.linalg.qr(Y)[0];X=C.T@Li@C@Q;sharp=np.linalg.norm(X,2);tot=np.hypot(sharp,1/A)
    print('rel %.3f: R^2/(eta nu)=%.3f; bounds: crude %.1f, sharp %.1f (finite part %.1f, remainder %.1f), true %.1f'%(rel,R*R/a,crude,tot,sharp,1/A,Gt))
