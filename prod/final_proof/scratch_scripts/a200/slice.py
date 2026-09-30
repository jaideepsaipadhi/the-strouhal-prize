import numpy as np
from scipy.special import k0e,k1e
from scipy.integrate import quad, dblquad
nu=2/65; a=1/(2*nu)
def d1Phi(t,y):
    r=np.hypot(t,y); ar=a*r
    return (a*a/np.pi)*np.exp(a*(t-r))*(k0e(ar)-(t/r)*k1e(ar))
def Phi(t,y):
    r=np.hypot(t,y); return (a/np.pi)*np.exp(a*(t-r))*k0e(a*r)
def N1(t, f=d1Phi):
    w=np.sqrt(nu*abs(t))+1e-9
    pts=[0,min(abs(t),1e-3)+1e-12,w,5*w,20*w,max(abs(t),1)*3]
    s=0
    for lo,hi in zip(pts[:-1],pts[1:]):
        if hi>lo: s+=quad(lambda y: abs(f(t,y)),lo,hi,limit=400)[0]
    s+=quad(lambda y: abs(f(t,y)),pts[-1],np.inf,limit=400)[0]
    return 2*s
print('a=',a)
ts=[1e-3,1e-2,0.1,0.3,1,2,3,5,10,30,100,300,1000,1e4]

for t in [-0.01,-0.1,-1,-3]: print('upstream t=%g N1=%.3e'%(t,N1(t)))
# near disc integral of |d1Phi| over |z|<1, polar


# sup_{t>=1} t N1(t) on fine grid

g2=np.geomspace(1e-4,1,60); v2=[N1(t) for t in g2]; print('int_0^1 N1 dt ~',np.trapezoid(v2,g2),' (near strip)')
# upstream total

print('int_0^1 N1 (quad) =',quad(lambda t:N1(t),0,1,points=[1e-4,1e-3,1e-2,0.1],limit=200)[0])
print('int_-1^0 N1 (quad) =',quad(lambda t:N1(-t),0,1,points=[1e-4,1e-3,1e-2,0.1],limit=200)[0])
print('sup slice |d1Phi| at t=1,10,100:',[max(abs(d1Phi(t,y)) for y in np.linspace(0,5*np.sqrt(nu*t),2000)) for t in (1,10,100)])
