# mid-k0-lip: sup of weight quotients (float grid, seconds). Wh^2=(1+r)(1+tanh t), W^2=(1+r)(1+t), V=(1+r)^s, t=r-x1 in [0,2r]
import numpy as np
r=np.geomspace(1,1e8,4000)[:,None]; t=np.linspace(0,1,2001)[None,:]*2*r
W2=(1+r)*(1+t); H2=(1+r)*(1+np.tanh(t))
for s in (0.25,0.5):
    V=(1+r)**s
    cG=(W2/(H2**2.5*V**2)).max()            # G-row j!=0: W^2/(Wh^5 V^2)  (d carries Wh^3V, a1 Wh^2V)
    cF=(W2**1.5/(H2**2*V**2))                 # F-row j!=0: W^3/(Wh^4 V^2)
    cT=(W2/(H2**2*V**2)).max()              # T-row j!=0: W^2/(Wh^4 V^2)
    print(s,'cG',cG,'cF max',cF.max(),'cF at r=1e8',cF[-1].max(),'cT',cT)
Lq={0.25:1.527,0.5:1.666}
for s,cF in ((0.5,None),):
    pass
for B in (7e3,7e3*27.59,7e3*35.39):
    for L in (4.666,3.167,1.0):
        print('B=%.3g L=%.3f cap=%.3g'%(B,L,1/(2*B*B*L)))
