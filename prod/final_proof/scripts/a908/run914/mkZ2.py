import numpy as np
a=np.load('/tmp/w913/rk8.npy');A=np.load('/tmp/w913/rk8A.npy')
o=[v for v in a if v<=20.3];pool=[v for v in A if v>o[-1]+1e-9 and v<=140.]
# from the fine mesh to every second knot between 20 and 26
o=o+pool
R=np.array([140,200,300,450,900,1300,2000,2600,2e4]);H=np.array([.0085,.009,.0095,.0105,.013,.025,.04,.045,.05])
while o[-1]<2e4: h0=np.log(o[-1]/o[-2]);o.append(o[-1]*np.exp(min(np.interp(np.log(o[-1]),np.log(R),H),1.05*h0)))
o=np.array(o);h=np.diff(np.log(o));print(len(o),o[-3:],'largest ratio of neighbouring steps %.2f'%max((h[1:]/h[:-1]).max(),(h[:-1]/h[1:]).max()));
for v in (1,5,11,14,20,21,40,100,135,150,200,300,450,700,1000,1500,2500,3500,5000,10000): i=np.argmin(abs(o-v));print('%.0f:%.4f'%(v,h[min(i,len(h)-1)]),end=' ')
print();np.save('/tmp/w914/rkZ2.npy',o)
b=np.load('/tmp/w913/rk8.npy');q=[v for v in np.unique(np.r_[b[b<=720.5],A[A>720.5],o])];m=[q[0]]
for v in q[1:]:
    if v-m[-1]>1e-9*v: m.append(v)
m=np.array(m);f=[m[0]]
for u,v in zip(m[:-1],m[1:]):
    n=int(np.ceil(np.log(v/u)/(.0095 if u<6000 else .0125)));f+=list(np.exp(np.linspace(np.log(u),np.log(v),n+1))[1:-1])+[v]
f=np.array(f);h=np.diff(np.log(f));np.save('/tmp/w914/rkM2.npy',f);print('master cells',len(f)-1,'smallest %.1e'%h.min())
