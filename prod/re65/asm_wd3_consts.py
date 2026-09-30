# asm_wd3: tiny evaluation of 1-D sup constants for the smoothed cap (h=1). Runs in <1 s.
import numpy as np
t=np.linspace(1e-9,40,4_000_001); s=np.tanh(t); sp=1/np.cosh(t)**2; spp=-2*sp*s
g1=sp/(1+s); g2=(spp*(1+s)-sp**2)/(1+s)**2
print("A1=sup sech^2 sqrt(2t)/(1+tanh)",(g1*np.sqrt(2*t)).max())
print("A2=sup t sech^2/(1+tanh)",(g1*t).max())
print("G =sup|2t g''+g'|",np.abs(2*t*g2+g1).max())
print("G2=sup 2t g1^2 (for |grad log(1+s)|^2 r)",(2*t*g1**2).max())
tw=np.linspace(0,1,100001); print("wake ratio sup (1+t)/(1+tanh t), t<=1",((1+tw)/(1+np.tanh(tw))).max())
for tt in [0.02,0.04,0.1]: print("ratio at t",tt,(1+tt)/(1+np.tanh(tt)))
# v51 (final_proof 205 §4 / 213 §3): uncapped/capped conversion sups for k=0 traces
for lab,tm in [("line x=R0, |y|<=R0: t<=R0(sqrt2-1)",200*(2**0.5-1)),("ring r=R0: t<=2R0",400.0)]:
    tt=np.linspace(0,tm,2000001); print("sup W/W_hat",lab,np.sqrt((1+tt)/(1+np.tanh(tt))).max())
