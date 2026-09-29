# asm_n57v: tiny indicative check (seconds). I(L)=∫Phi(x-y)W(y)^-2 dy at x=(L,0), nu=1/25. Expect O(1) => W|u|~sqrt(L).
import numpy as np
from scipy.special import k0e
nu=1/25; a=1/(2*nu)
def I(L,n=1500):
    s=np.geomspace(1e-4,L+50,n); ds=np.gradient(s)   # s = x1-y1 >0 only (Phi exp small upstream), lower bound
    tot=0.0
    for si,dsi in zip(s,ds):
        w=6*np.sqrt(2*nu*si)+1e-3; y2=np.linspace(-w,w,401); dy=y2[1]-y2[0]
        z=np.hypot(si,y2); Phi=(2*np.pi*nu)**-1*np.exp(a*(si-z))*k0e(a*z)
        y1=L-si; r=np.hypot(y1,y2); W2=(1+r)*(1+r-y1)
        tot+=dsi*np.sum(Phi/W2)*dy
    return tot
for L in [10,100,1000,10000]:
    v=I(L); print(L, round(v,4), "W*I =",round(np.sqrt(1+L)*v,3))
