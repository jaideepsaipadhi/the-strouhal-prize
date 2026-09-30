# 248: C_g for the heat model on the unit backward parabolic cell Q=[-1,0]x[-1,1] (u_t=u_yy):
# |u_y(0,0)| <= C_g sup_Q|u|, cutoff chi=a(t)b(y); C_g <= int int |Gam_y||chi_t+chi_yy| + 2 int int |Gam_yy||chi_y|.  float quadrature (IND).
import numpy as np
from scipy import integrate
def Gy(t,y): return -y/(2*t)*np.exp(-y*y/(4*t))/np.sqrt(4*np.pi*t)
def Gyy(t,y): return (y*y/(4*t*t)-1/(2*t))*np.exp(-y*y/(4*t))/np.sqrt(4*np.pi*t)
def run(t1,y0):
    # a(t): 0 at t<=-1, sin^2 ramp to 1 on [-1,-1+t1]; b(y): 1 on |y|<=y0, cos^2 ramp to 0 on [y0,1]
    w=1-y0
    a =lambda t: 1.0 if t>=-1+t1 else np.sin(np.pi/2*(t+1)/t1)**2
    at=lambda t: 0.0 if t>=-1+t1 else np.pi/(2*t1)*np.sin(np.pi*(t+1)/t1)
    b =lambda y: 1.0 if abs(y)<=y0 else np.cos(np.pi/2*(abs(y)-y0)/w)**2
    by=lambda y: 0.0 if abs(y)<=y0 else -np.sign(y)*np.pi/(2*w)*np.sin(np.pi*(abs(y)-y0)/w)
    byy=lambda y: 0.0 if abs(y)<=y0 else -(np.pi/w)**2/2*np.cos(np.pi*(abs(y)-y0)/w)
    # s = -t >0 (time before evaluation point)
    f1=lambda y,s: abs(Gy(s,y))*abs(at(-s)*b(y)+a(-s)*byy(y))
    f2=lambda y,s: 2*abs(Gyy(s,y))*a(-s)*abs(by(y))
    o=dict(epsabs=1e-7,epsrel=1e-6,limit=200)
    I1=2*integrate.dblquad(f1,1e-12,1,lambda s:0,lambda s:1,epsabs=1e-7)[0]
    I2=2*integrate.dblquad(f2,1e-12,1,lambda s:y0,lambda s:1,epsabs=1e-7)[0]
    return I1+I2,I1,I2
best=None
for t1 in (0.3,0.5,0.7):
    for y0 in (0.2,0.35,0.5):
        C,I1,I2=run(t1,y0); print('t1 %.2f y0 %.2f C_g %.4f (%.3f + %.3f)'%(t1,y0,C,I1,I2),flush=True)
        if best is None or C<best[0]: best=(C,t1,y0)
print('best',best)
