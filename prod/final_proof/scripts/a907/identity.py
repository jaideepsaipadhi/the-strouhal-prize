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
