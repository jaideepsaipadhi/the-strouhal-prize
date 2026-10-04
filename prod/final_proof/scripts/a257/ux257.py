# 257 item 3: sup_U u_{D,x} for the Oseenlet u_D, U = {r>=R0, x<R0}; bound + float grid check.
from mpmath import mp, mpf, sqrt, pi, exp, besselk
mp.dps=30; nu=mpf(2)/65; a=1/(2*nu); R0=200
z0=a*R0; C=sqrt(a)/(2*pi)*sqrt(pi/2)
P0=2+1/(4*z0)+mpf(9)/(128*z0**2)  # upper for p0+p1 (DLMF, 215)
q0=sqrt(2/(pi*z0)); extra=mpf('1.5')*q0/z0
B=C*(P0-q0+extra)/sqrt(R0)
print('C',C,'P0-q0',P0-q0,'bound sup_U u_Dx/D <=',B)
for D in (mpf('1.3635'),mpf('1.36'),mpf('1.4557'),mpf('1.47')): print(' D',D,' sup u_Dx <=',B*D,' 1-sup =',1-B*D)
# float/mp grid check of u_x/D on U (exact Bessel)
def ux(r,th):
    z=a*r; c=mp.cos(th); E=exp(-z*(1-c)); k0=exp(z)*besselk(0,z); k1=exp(z)*besselk(1,z)
    return a/(2*pi)*(E*(k0+k1*c)-c/z)
best=0
for r in (200,200.01,200.1,201,205,220,300,1000):
    for j in range(0,2001):
        th=pi*j/2000
        if r*mp.cos(th)>=R0: continue
        v=ux(r,th)
        if v>best: best=v; arg=(r,th)
print('grid sup_U u_Dx/D =',best,'at r,theta',arg)
