# sharpened Biot-Savart back-reaction: sup_{|z|<=R0} |u_ind(z)| <= C * sup_tau ||phi1(tau)||_H
# phi = x nu^{1/2} omega, H-norm^2 = int |phi|^2 e^{eta^2/4} d eta; phi odd in eta (=> int phi d eta = 0 per slice)
from mpmath import mp, mpf, sqrt, pi, quad, exp, log, inf
mp.dps=15
nu=mpf(2)/65; R0=mpf(200)
def d(x,y): return sqrt(x*x+y*y)-R0          # distance from (x,y) to the disc |z|<=R0 (lower bound on |z-z'|)
def raw(x):   # per-slice density, no cancellation (agrp_r8b formula)
    J=2*quad(lambda e: exp(-e**2/4)/d(x,sqrt(nu*x)*e)**2,[0,1,5,20,inf])
    return sqrt(J)/sqrt(x)/(2*pi)
def sub(x):   # per-slice density using int phi = 0: |K(z-z')-K(z-(x,0))| <= min(int_0^{y} dt/d(x,t)^2, 1/d(x,y)+1/s)
    s=x-R0
    def dK(e):
        y=sqrt(nu*x)*e
        mv=quad(lambda t: 1/d(x,t)**2,[0,y]) if y>0 else 0
        return min(mv, 1/d(x,y)+1/s)
    J=2*quad(lambda e: exp(-e**2/4)*dK(e)**2,[0,1,3,6,12,inf])
    return sqrt(J)/sqrt(x)/(2*pi)
def dens(x): return min(raw(x),sub(x))
# tabulate
for s in [0.01,0.1,1,3,10,30,100,300,1000]:
    x=R0+s; print('s=%g raw %.3e sub %.3e'%(s,raw(x),sub(x)))
brk=[mpf('1e-8'),mpf('1e-4'),mpf('0.01'),mpf('0.1'),1,3,10,30,100,300,1000,1e4,inf]
Craw=quad(lambda s: raw(R0+s),brk)
Cnew=quad(lambda s: dens(R0+s),brk)
print('C_BS raw (check vs 0.2706):',Craw)
print('C_BS with odd-class cancellation:',Cnew)
for ts in [1,2,3,5]:
    Cw=quad(lambda s: dens(R0+s)*min(1,log(1+s/R0)/ts),brk)
    print('tau*=%g: C_BS weighted %.4e'%(ts,Cw))
