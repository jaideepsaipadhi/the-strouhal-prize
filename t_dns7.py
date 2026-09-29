import numpy as np
from dns2 import DNS
d=DNS(300,32,40.,60.,0.005); ph,wh=d.init_potential(); d.nonlin=lambda p,w: np.zeros_like(w); N=None
for k in range(200): ph,wh,N=d.step(ph,wh,N)
t=1.0; w=d.phys(wh); j=8  # th=pi/2
r=d.r; ex=4/np.sqrt(np.pi*d.nu*t)*np.exp(-(r-1)**2/(4*d.nu*t))
for i in [0,2,5,10,20,40]: print(round(r[i],3), round(w[i,j],3), round(ex[i],3))
us=np.real(d.phys(d.D1@ph))[:,j]*np.exp(-d.s)  # psi_r
print('psi_r near wall',us[:4])
