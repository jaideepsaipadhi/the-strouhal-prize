import numpy as np
from dns2 import DNS
d=DNS(200,64,20.,60.,0.01); ph,_=d.init_potential()
r=d.r[:,None]; th=d.th[None,:]
w=np.exp(-(r-3)**2)*np.sin(th)*r**0; wh=d.spec(w)
N=d.phys(d.nonlin(ph,wh))
# exact: u_r=(1-1/r^2)cos th, u_th=-(1+1/r^2) sin th ; u.grad w = u_r w_r + u_th/r w_th
wr=-2*(r-3)*np.exp(-(r-3)**2)*np.sin(th); wth=np.exp(-(r-3)**2)*np.cos(th)
ex=(1-1/r**2)*np.cos(th)*wr+(-(1+1/r**2)*np.sin(th))/r*wth
print('max err',np.abs(N-ex).max(),' max',np.abs(ex).max())
