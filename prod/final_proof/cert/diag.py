import time, math, numpy as np, sys
from cE_bb import bound
sys.path.insert(0,'../scripts'); from oseen_cE import gradE
def fl(r, s):
    T = 2*math.asin(s); d1, d2 = gradE(np.array(r*math.cos(T)), np.array(r*math.sin(T)))
    G = math.sqrt(sum(float(x)**2 for x in list(d1)+list(d2))); return (1+r)*(1+2*r*s*s)*G
for (r, s, dr, ds) in ((1.0, 0.13, 1e-3, 1e-3), (1.0, 0.13, 1e-5, 1e-5), (1.2, 0.02, 1e-3, 1e-3), (1.2, 0.5, 1e-3, 1e-3)):
    t = time.time(); b = bound(r, r+dr, s, s+ds); print(r, s, dr, "bound %.4f float %.4f  %.3fs" % (b, fl(r+dr/2, s+ds/2), time.time()-t))
