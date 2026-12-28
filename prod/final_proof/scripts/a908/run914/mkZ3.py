# rkZ3 = rkZ2 continued with steps 0.05 to 2e5 ; rkM3 = master mesh (knots of all harmonics, cells at most 0.0095 wide, 0.0101 for r > 6000)
import numpy as np
z=np.load('/tmp/w914/rkZ2.npy');o=list(z)
while o[-1]<1.99e5: o.append(o[-1]*np.exp(.05))
o=np.array(o);np.save('/tmp/w914/rkZ3.npy',o);print(len(o),o[-3:])
A=np.load('/tmp/w913/rk8A.npy');b=np.load('/tmp/w913/rk8.npy');q=[v for v in np.unique(np.r_[b[b<=720.5],A[A>720.5],o])];m=[q[0]]
for v in q[1:]:
    if v-m[-1]>1e-9*v: m.append(v)
m=np.array(m);f=[m[0]]
for u,v in zip(m[:-1],m[1:]):
    n=int(np.ceil(np.log(v/u)/(.0095 if u<6000 else .0101)));f+=list(np.exp(np.linspace(np.log(u),np.log(v),n+1))[1:-1])+[v]
f=np.array(f);h=np.diff(np.log(f));np.save('/tmp/w914/rkM3.npy',f);print('master cells',len(f)-1,'smallest %.1e'%h.min())
