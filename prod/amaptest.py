import numpy as np, steadyom, time
for amap in (0.0,0.6,0.90):
    t=time.time()
    a,psi,om,D,h=steadyom.solve(116,160,32.0,46.0,verbose=False,amap=amap)
    print("a=%.2f  Newton its=%2d  |res|=%.2e  C_D=%.5f  (%.0fs)"%(amap,len(h)-1,h[-1],D,time.time()-t),flush=True)
