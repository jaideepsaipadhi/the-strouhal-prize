"""907: check of the multiplier identity.  For smooth div-free U, W=curl U, v=perp grad psi, any smooth M (periodic box, no boundary terms):
 <U.grad v + v.grad U, perp grad(M psi)> = -int d_i(M U_j) psi_i psi_j - 1/2 int (U.grad M)|grad psi|^2 + 1/2 int psi^2 [lap(U.grad M) + M_x W_y - M_y W_x]
 <-lap v, perp grad(M psi)>              =  int M (lap psi)^2 - 2 int M_ij psi_i psi_j + 1/2 int psi^2 lap^2 M ."""
import numpy as np
n=128;k=np.fft.fftfreq(n,1/n);KX,KY=np.meshgrid(k,k,indexing='ij');F=np.fft.fft2;I=lambda a:np.fft.ifft2(a).real
dx=lambda f:I(1j*KX*F(f));dy=lambda f:I(1j*KY*F(f));lap=lambda f:I(-(KX**2+KY**2)*F(f));S=lambda f:f.mean()
rng=np.random.default_rng(3)
def rnd(c=6):
    a=rng.normal(size=(n,n));a=I(F(a)*np.exp(-(KX**2+KY**2)/c)*(np.hypot(KX,KY)<14));return a/abs(a).max()
for t in range(3):
    Psi,psi=rnd(),rnd();M=1.5+.4*rnd();U=(1+dy(Psi),-dx(Psi));W=-lap(Psi);v=(dy(psi),-dx(psi));w=(dy(M*psi),-dx(M*psi));P=(dx(psi),dy(psi));dd=(dx,dy)
    adv=[U[0]*dx(v[i])+U[1]*dy(v[i])+v[0]*dx(U[i])+v[1]*dy(U[i]) for i in (0,1)]
    L1=S(adv[0]*w[0]+adv[1]*w[1]);Y=U[0]*dx(M)+U[1]*dy(M)
    R1=-sum(S(dd[i](M*U[j])*P[i]*P[j]) for i in (0,1) for j in (0,1))-.5*S(Y*(P[0]**2+P[1]**2))+.5*S(psi**2*(lap(Y)+dx(M)*dy(W)-dy(M)*dx(W)))
    L2=S(-lap(v[0])*w[0]-lap(v[1])*w[1]);R2=S(M*lap(psi)**2)-2*sum(S(dd[i](dd[j](M))*P[i]*P[j]) for i in (0,1) for j in (0,1))+.5*S(psi**2*lap(lap(M)))
    # good-unknown case: M=1/U1 -> the shear term d_y(M U1) vanishes
    m=1/(U[0]+3);Um=(U[0]+3,U[1]);print('transport+strain %.12f %.12f | viscous %.10f %.10f | d_y(U1/U1)=%.1e'%(L1,R1,L2,R2,abs(dy(m*Um[0])).max()))
# ---- general first-order multiplier psi_J = psi + s (b.grad psi + e' psi_t), b=b(x) any field, e'=e'(x): viscous term used in count2d.py (time derivative tested with psi_t = independent field g; int w e' w_t = 0 is separate)
for t in range(2):
    psi,b1,b2=rnd(),rnd(),rnd();om=-lap(psi);pJ=b1*dx(psi)+b2*dy(psi);L3=S(om*(-lap(pJ)))
    R3=S(-.5*(dx(b1)+dy(b2))*om**2+om*(-2*(dx(b1)*dx(dx(psi))+dy(b1)*dx(dy(psi)))-2*(dx(b2)*dx(dy(psi))+dy(b2)*dy(dy(psi)))-lap(b1)*dx(psi)-lap(b2)*dy(psi)))
    Ps=rnd();U1,U2,W=dy(Ps),-dx(Ps),-lap(Ps);print('viscous part of the first-order multiplier %.10f %.10f | lap U = (-W_y, W_x): %.1e'%(L3,R3,abs(lap(U1)+dy(W)).max()+abs(lap(U2)-dx(W)).max()))
# ---- Lemma M (material multiplier), space-time periodic box: tau in [0,2pi), U(t,x) random, D = Om d_tau + U.grad, Lie(z) = Dz - z.grad U = perp grad(D psi)
nt=12;n2=64;k2=np.fft.fftfreq(n2,1/n2);kt=np.fft.fftfreq(nt,1/nt);KT,A1,A2=np.meshgrid(kt,k2,k2,indexing='ij');F3=np.fft.fftn;I3=lambda a:np.fft.ifftn(a).real;Om=.7;nu=.3;eps=.45
Dt=lambda f:I3(1j*Om*KT*F3(f));D1=lambda f:I3(1j*A1*F3(f));D2=lambda f:I3(1j*A2*F3(f));LP=lambda f:I3(-(A1**2+A2**2)*F3(f));M3=lambda f:f.mean()
def rn():
    a=rng.normal(size=(nt,n2,n2));a=I3(F3(a)*np.exp(-(A1**2+A2**2)/6.)*(np.hypot(A1,A2)<9)*(abs(KT)<=2));return a/abs(a).max()
for t in range(2):
    Ps,ps=rn(),rn();U=(D2(Ps),-D1(Ps));z=(D2(ps),-D1(ps));DD=(D1,D2);G=[[DD[i](U[j]) for i in (0,1)] for j in (0,1)]           # G[j][i] = d_i U_j
    mat=lambda f:Dt(f)+U[0]*D1(f)+U[1]*D2(f);Dz=[mat(z[i]) for i in (0,1)];zG=[z[0]*G[i][0]+z[1]*G[i][1] for i in (0,1)];Gz=[G[0][i]*z[0]+G[1][i]*z[1] for i in (0,1)];Lie=[Dz[i]-zG[i] for i in (0,1)]
    q=mat(ps);e0=max(abs(D2(q)-Lie[0]).max(),abs(-D1(q)-Lie[1]).max());Sz=[.5*(zG[i]+Gz[i]) for i in (0,1)];W=D1(U[1])-D2(U[0]);dot=lambda a,b:M3(a[0]*b[0]+a[1]*b[1]);gz=[[DD[k](z[i]) for k in (0,1)] for i in (0,1)]
    visc=lambda s:s*eps*nu*M3(sum(G[j][k]*gz[i][j]*gz[i][k] for i in (0,1) for j in (0,1) for k in (0,1))-sum(gz[i][k]*DD[k](zG[i]) for i in (0,1) for k in (0,1)))
    base=nu*M3(sum(gz[i][k]**2 for i in (0,1) for k in (0,1)))+dot(z,Sz)
    lu=[Dz[i]+zG[i]-nu*LP(z[i]) for i in (0,1)];J=[z[i]+eps*Lie[i] for i in (0,1)];ls=[-Dz[i]+Gz[i]-nu*LP(z[i]) for i in (0,1)];Js=[z[i]-eps*Lie[i] for i in (0,1)]
    print('perp grad(D psi) = Lie(z): %.1e'%e0);print('  L : %.12f  %.12f'%(dot(lu,J),base+eps*(dot(Dz,Dz)-dot(zG,zG))+visc(1)))
    a=[Dz[i]-Sz[i] for i in (0,1)];print('  L*: %.12f  %.12f'%(dot(ls,Js),base+eps*(dot(a,a)-.25*M3(W**2*(z[0]**2+z[1]**2)))+visc(-1)))
