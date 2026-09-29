import numpy as np
from dns2 import DNS
import sys; d=DNS(int(sys.argv[1]),64,40.,60.,0.005); ph,wh=d.init_potential(); N=None
for k in range(400):
    ph,wh,N=d.step(ph,wh,N)
    if k%40==0:
        w=d.phys(wh); i,j=np.unravel_index(np.abs(w).argmax(),w.shape)
        print(round(k*0.005,2),'max',round(abs(w).max(),2),'at r',round(d.r[i],3),'th',round(d.th[j],2),'wall max',round(abs(w[0]).max(),2),' |m| spectrum top', np.round(np.abs(wh).max(0)[[1,5,10,15,20,21]],3),flush=True)
