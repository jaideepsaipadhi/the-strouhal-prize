# static (212/228-style, no Gronwall) margin with drift 0.4*kd*eta, for comparison
import numpy as np, mpmath as mp
from bx237 import m0, Mf, Cmv, e0
etas=np.arange(4,60,0.01); mv=np.array([float(m0(mp.mpf(e))) for e in etas])
for dp in (2.51,10.3,33.4,64.1):
    Ct=1.931*(1+dp)+0.02; c0=float(e0)*(1.931+2.007); kd=float(e0)*Ct
    net=mv-c0-0.4*kd*etas; best=None
    for i in range(0,len(etas),5):
        mm=net[i:].min()
        if mm>0:
            lnP=0.2*etas[i]**2+np.log(float(Cmv)*float(Mf(mp.mpf(mm))))
            if best is None or lnP<best[0]: best=(lnP,etas[i],mm)
    print('dp',dp,'static-drift lnB %.2f eta_b %.2f m %.3f'%best)
