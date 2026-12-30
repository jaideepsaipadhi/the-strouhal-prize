# lower bounds of the dual norm of the steady residual of x_0 : test fields zeta = r g(rho) sin(n theta), optimal g by finite differences ; compared with rigc.py (d18.npz: dump of the run T18, M = 12)
import numpy as np,sys
from scipy.linalg import solveh_banded
z=np.load('/tmp/w917/n/d18.npz');g,kn,ax=z['g'],z['kn'],z['ax'];m=12;nx=104;NE=len(kn)-1;s,w=np.polynomial.legendre.leggauss(m);q=np.load('/tmp/w915/geoR12d.npz');RT=q['RT'].astype(float)
X=((np.arange(nx)[:,None]+(1+s)/2)/nx).ravel();W=np.tile(w,nx)/(2*nx);h=np.diff(kn);rho=(kn[:-1,None]+h[:,None]*(1+s)/2);wr=h[:,None]/2*w;NM=int(sys.argv[1]) if len(sys.argv)>1 else 40
G=np.zeros((NM,NE,m))
for e in range(NE):
    a,b,c=RT[e,:,2],RT[e,:,7],RT[e,:,12];th=a[:,None]*X+b[:,None]*np.sinh(c[:,None]*X);G_=g[e*m:e*m+m]*W
    for n in range(1,NM+1): G[n-1,e]=(G_*np.sin(n*th)).sum(1)+n*(ax[e*m:e*m+m,2]*(-1)**n-ax[e*m:e*m+m,0])
print('largest value on the axis',abs(ax).max())
eta,nu=.3,.04;L=kn[-1];N=int(L/.004);hh=L/N;x=np.arange(N+1)*hh;tot=0;out=[]
R=rho.ravel();j=np.minimum((R/hh).astype(int),N-1);t=R/hh-j
for n in range(1,NM+1):
    f=(np.exp(rho)*G[n-1]*wr).ravel();b=np.bincount(j,f*(1-t),N+1)+np.bincount(j+1,f*t,N+1)
    # unknowns g_2..g_N (g = g' = 0 at rho = 0) ; free end ; energy (pi/2) h sum [ (g''+g')^2 + 2 n^2 g'^2 + (g' - (n^2-1) g)^2 ]
    import scipy.sparse as sp
    D1=sp.diags([-np.ones(N),np.ones(N)],[0,1],(N,N+1))/hh;A0=sp.diags([.5*np.ones(N),.5*np.ones(N)],[0,1],(N,N+1));D2=sp.diags([np.ones(N-1),-2*np.ones(N-1),np.ones(N-1)],[0,1,2],(N-1,N+1))/hh**2;C1=sp.diags([-np.ones(N-1),np.ones(N-1)],[0,2],(N-1,N+1))/(2*hh)
    B1=D2+C1;B3=D1-(n*n-1)*A0;M=(np.pi/2*hh*(B1.T@B1+2*n*n*D1.T@D1+B3.T@B3)).tocsc()[2:,2:];ab=np.zeros((3,N-1))
    for c in range(3): ab[c,:N-1-c]=M.diagonal(-c)
    u=solveh_banded(ab,b[2:],lower=True);v=float(b[2:]@u)                      # sup F_half^2 / |D^2 zeta|_half^2
    lb=2*v**.5/(2*eta*nu)**.5;tot+=lb*lb;out.append(lb)
    if n==1: print('n = 1: lower bound %.3e ; guaranteed bound of the part n = 1 %.3e'%(lb,1.73e-3))
print('n = 1..%d: '%NM+' '.join('%.1e'%v for v in out));print('all: lower bound %.3e'%tot**.5)
