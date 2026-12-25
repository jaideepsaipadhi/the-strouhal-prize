"""907 Lemma F: leading-order steady far-wake form with multiplier phi/U1.  d = A x^-1/2 e^{-s^2}, s=y/w, w^2=4 nu x.
 (i) algebra: int[-3.5 d'' p'^2 + d'''' p^2] = int p''(3 d' p' + 2 d'' p)  for odd p (checked by quadrature on random p)
 (ii) sharp constant: b* = sup |int p''(3 g' p' + 2 g'' p)| / (|p''| |p'|),  g=e^{-s^2}  -> loss  nu|psi_yy||psi_y| (A x^-1/2/w) b*  -> phi' needed: 1/2|phi'| >= nu (A/(w sqrt x))^2 b*^2/(4 eta)"""
import numpy as np,scipy.linalg as sl
L,n=60.,1500;h=L/n;s=h*np.arange(0,n+1);g=np.exp(-s*s);g1=-2*s*g;g2=(4*s*s-2)*g;g3=(12*s-8*s**3)*g;g4=(16*s**4-48*s*s+12)*g
rng=np.random.default_rng(0)
for _ in range(2):
    c=rng.normal(size=8);p=sum(c[j]*np.sin((j+1)*.7*s)*np.exp(-s*s/40) for j in range(8));d1=np.gradient(p,h,edge_order=2);
    k=[(j+1)*.7 for j in range(8)];e=np.exp(-s*s/40);p1=sum(c[j]*(k[j]*np.cos(k[j]*s)-s/20*np.sin(k[j]*s))*e for j in range(8));p2=sum(c[j]*((-k[j]**2-1/20+s*s/400)*np.sin(k[j]*s)-s/10*k[j]*np.cos(k[j]*s))*e for j in range(8))
    I=lambda f:h*(f.sum()-.5*f[0]-.5*f[-1]);print('identity: %.10f  %.10f'%(I(-3.5*g2*p1**2+g4*p**2),I(p2*(3*g1*p1+2*g2*p))))
# FE (cubic Hermite) for the sharp constant
N=220;yg=np.sinh(np.arcsinh(200.)*np.linspace(0,1,N+1));gp,gw=np.polynomial.legendre.leggauss(6);M2=np.zeros((2*N+2,)*2);M1=M2.copy();B=M2.copy()
for i in range(N):
    a=yg[i+1]-yg[i];t=(gp+1)/2;y=yg[i]+a*t;W=gw*a/2;H=np.array([1-3*t**2+2*t**3,a*(t-2*t**2+t**3),3*t**2-2*t**3,a*(t**3-t**2)]);H1=np.array([-6*t+6*t**2,a*(1-4*t+3*t**2),6*t-6*t**2,a*(3*t**2-2*t)])/a;H2=np.array([-6+12*t,a*(-4+6*t),6-12*t,a*(6*t-2)])/a**2
    G=np.exp(-y*y);I=np.ix_(range(2*i,2*i+4),range(2*i,2*i+4));M2[I]+=(H2*W)@H2.T;M1[I]+=(H1*W)@H1.T;b=(H2*W*(-6*y*G))@H1.T+(H2*W*2*(4*y*y-2)*G)@H.T;B[I]+=(b+b.T)/2
keep=[j for j in range(2*N+2) if j not in (0,2*N,2*N+1)];K=np.ix_(keep,keep);M2,M1,B=M2[K],M1[K],B[K]
def top(l): return max(abs(sl.eigh(B,.5*(l*M2+M1/l),eigvals_only=True,subset_by_index=[len(B)-1]*2)[0]),abs(sl.eigh(B,.5*(l*M2+M1/l),eigvals_only=True,subset_by_index=[0,0])[0]))
low=lambda l:-sl.eigh(B,.5*(l*M2+M1/l),eigvals_only=True,subset_by_index=[0,0])[0]         # only the negative side matters
ls=np.exp(np.linspace(np.log(.02),np.log(200),60));v=[low(l) for l in ls];j=int(np.argmax(v));bs=max(v)                 # b* = sup over scales
print('negative side: b* = %.3f (at scale %.2f); crude Hardy value %.3f'%(bs,ls[j],3*.8578+4*1.107))
A,nu=2.02,.04
for eta in (.2,.3):
    q=nu*(A/np.sqrt(4*nu))**2*bs**2/(4*eta);print('eta %.1f: need 1/2|phi_x| >= %.2f/x^2 -> total variation of phi beyond X: %.1f/X ;  X=200: %.3f  X=400: %.3f'%(eta,q,2*q,2*q/200,2*q/400))
