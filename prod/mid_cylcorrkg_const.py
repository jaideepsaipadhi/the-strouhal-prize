# mid-cylcorrk-grad: closed-form constants C_D(m), C_A(m) (formula evaluation only, mpmath, <1 s)
from mpmath import mp, mpf, sqrt, atan, cos
mp.dps=30
nu=mpf('0.04'); R=25; Om=mpf('0.40'); K=5
X0=R/(2*nu); X1=X0*(1+(4*nu*K*Om)**2)**mpf(0.25)   # |zeta_k| in [X0,X1]
x0=1/(2*X0); x1=1/(2*X1); phi0=atan(4*nu*K*Om)/2; c=cos(phi0)
def U(j):  # sup |F_j(s zeta)|, s>=1, X>=X0
    j=abs(j)
    if j==0: return mpf(1)
    p=j-mpf(1)/2; n=j+mpf(1)/2; return (1-p*x0)**(-n)
def Lam(m):  # inf Re F_m(zeta) over x in[x1,x0], |phi|<=phi0
    m=abs(m); p=m-mpf(1)/2; n=m+mpf(1)/2
    L=(1+n*c*x1)**p if p>=1 else mpf(1)
    S=(p*phi0*x0)**2/2*n*(n+1)*(1-p*x0)**(-(n+2))
    return L-S
c0=cos(phi0/2)/sqrt(1+x0/2)
worst=(0,0,0)
for m in range(0,26):
    if m==0: CD=U(1)/c0; CA=mpf(0)
    else:
        CD=(U(m-1)+U(m+1))/(2*Lam(m)*c0); CA=2*m*x0*U(m)/(Lam(m)*c0)
    G=sqrt(CD**2+CA**2)
    if G>worst[0]: worst=(G,m,CD)
    if m in (0,1,2,12,24,25): print(m,float(Lam(m)),float(CD),float(CA),float(G))
print('X1',float(X1),'phi0',float(phi0),'c0',float(c0),'worst G',float(worst[0]),'m',worst[1])
# sanity (not proof): true ratios
from mpmath import besselk
for k in (1,5):
  b=sqrt(1+4j*nu*k*Om)/(2*nu); z=b*R
  for m in (1,25):
    for s in (1,1.3,3):
      dK=-(besselk(m-1,s*z)+besselk(m+1,s*z))/2
      env=abs(besselk(0,s*z)/besselk(0,z))
      print('chk',k,m,s,float(abs(dK/besselk(m,z))/env), float(abs(m*besselk(m,s*z)/(s*z)/besselk(m,z))/env))
