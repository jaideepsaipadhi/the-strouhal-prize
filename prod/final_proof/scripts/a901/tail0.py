"""901: k=0 far-wake coupling in the q=6/5 Oseen norm.  Every output norm is <= c_i |f|_{6/5}, so the tail coupling is theta(R1)=sum c_j a_j(R1),
 f = (u1-1) d1 v + u2 d2 v + v1 d1 u + v2 d2 u  restricted to r>R1.   a = sup|u1-1|, |u2|_3, |d1 u|_{3/2}, |d2 u|_2 ; c = d1:c1, grad(2), v(6), v2(3).
 c from weak Young = Riesz rearrangement + Lieb-Loss Thm 4.3 constant x weak norms of the kernels (oseen_weak.py, float)."""
import numpy as np
def hls(mu,p,r): return 1/(1-mu)/(p*r)*((mu/(1-1/p))**mu+(mu/(1-1/r))**mu)
c3=.29*hls(1/2,6/5,3/2);c2=2.95*hls(2/3,6/5,2);c6=.94*hls(1/3,6/5,6/5)   # weak norms: |(E12,E22)|<=.29, |grad E|<=2.95 (sum of components), |E1.|<=.94
print('weak-Young constants',[round(hls(*a),2) for a in ((1/2,6/5,3/2),(2/3,6/5,2),(1/3,6/5,6/5))],' c3 %.2f c2 %.2f c6 %.2f'%(c3,c2,c6))
nu=.04;F=1.4;x0=-20                                                     # drag deficit, virtual origin (605)
lr=np.linspace(np.log(20),np.log(1e9),3000);r=np.exp(lr);t=np.concatenate([[0],np.exp(np.linspace(np.log(1e-7),np.log(np.pi),3000))]);R,T=np.meshgrid(r,t,indexing='ij');A=2*np.gradient(lr)[:,None]*R**2*np.gradient(t)[None]
x,y=R*np.cos(T),R*np.sin(T);X=np.maximum(x-x0,1.);b2=4*nu*X;d=np.where(x>0,F/np.sqrt(np.pi*b2)*np.exp(-np.minimum(y*y/b2,700)),0)
s=F/(2*np.pi);u1=-d+s*x/R**2;u2=-d*y/(2*X)+s*y/R**2
dx=d*(-.5/X+y*y/(b2*X));dy=-2*y/b2*d;p=s*np.sqrt(1)/R**2;D1=np.hypot(-dx,0)+p;D2=abs(dy)+p
tail=lambda f,q,m:(A*np.abs(f)**q)[m].sum()**(1/q)
print('%8s %9s %9s %9s %9s | theta for c1=1,4,10'%('R1','sup|u1-1|','|u2|_3','|d1u|_1.5','|d2u|_2'))
for R1 in (48,100,200,400,800,2000,5000,1e4,1e5):
    m=R>R1;a=(abs(u1[m]).max(),tail(u2,3,m),tail(D1,1.5,m),tail(D2,2,m));th=a[1]*c2+a[2]*c6+a[3]*c3
    print('%8.0f %9.3f %9.3f %9.3f %9.3f |'%((R1,)+a),' '.join('%6.2f'%(th+c1*a[0]) for c1 in (1,4,10)),'  parts %.2f %.2f %.2f'%(a[1]*c2,a[2]*c6,a[3]*c3))
