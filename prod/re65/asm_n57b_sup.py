# asm_n57b: evaluates the closed-form 1-D majorants of ASM_N57B.md (T1,T2b,T2c); <1 s. Not a proof by itself: sup over a grid of explicit monotone-ish functions.
import numpy as np
from scipy.integrate import quad
b=6.25; P=np.pi**1.5
A=lambda r: min(2*np.pi, P/np.sqrt(b*r))
def I0(R): return quad(A,0,R/2,points=[P**2/(4*np.pi**2*b)],limit=200)[0]
def J(R): return quad(lambda r:A(r)/(1+r),2*R,np.inf,limit=200)[0]
def B(s): return min(np.pi,2*np.sqrt(2/s) if s>0 else 9e9)+np.pi*np.exp(-b*s/2)
best=(0,)
for R in np.logspace(-3,7,400):
  i0,j=I0(R),J(R)
  for s in np.concatenate([[0],np.logspace(-4,np.log10(2*R),120)]):
    w=np.sqrt((1+R)*(1+s))
    t1=w*4/((1+R)*(1+s))*i0
    t2b=w*min((2/R)*2*np.sqrt(6*R)*B(s), 3*np.pi*R)
    t2c=w*(2/(1+s))*2*j
    t=t1+t2b+t2c
    if t>best[0]: best=(t,R,s,t1,t2b,t2c)
print("sup T=%.3f at R=%.3g s=%.3g (T1=%.2f T2b=%.2f T2c=%.2f)"%best)
