"""917: suprema of the flow over the support of the cut-off zeta of section 6 (box |x| < 100 .. 300 , |y| < 20 .. 200), from the cellwise bounds of the flow tables.
   uz = sup zeta(|u1|+|u2|) , u2z = sup zeta |u2| (steady part of U - e1) , oscT = sup zeta A2 , oscF = ( int sup_y ( A2 (|grad zeta| + 2^(1/2) |y| |grad^2 zeta|) )^2 dx )^(1/2) , Um = sup |U|.     usage: sup17.py table1.npz table2.npz ..."""
import sys,numpy as np
tt=[np.load(f) for f in sys.argv[1:]];n=tt[0]['names'].item().split()[:11];c=np.concatenate([z['t'][:,:11] for z in tt]);f={k:c[:,i] for i,k in enumerate(n)};r0,r1,a0,a1=c[:,:4].T;P,Q,S,T=100.,300.,20.,200.
x0=np.minimum(r0*np.cos(a1),r1*np.cos(a1));x1=np.maximum(r0*np.cos(a0),r1*np.cos(a0));mx=np.maximum(abs(x0),abs(x1));tp=(a0<=np.pi/2)&(a1>=np.pi/2);s0,s1=np.sin(a0),np.sin(a1);y1=r1*np.where(tp,1,np.maximum(s0,s1));y0=r0*np.minimum(s0,s1)
s5=lambda t:(lambda u:u**3*(10-15*u+6*u*u))(np.clip(t,0,1));zs=1-(1-s5((mx-P)/(Q-P)))*(1-s5(np.log(np.maximum(y1,1e-9)/S)/np.log(T/S)))       # sup of zeta on the cell: A decreases in |x|, B in |y|
print('uz = %.4f , u2z = %.4f , oscT = %.5f , Um = %.4f'%tuple(float(v.max()) for v in (zs*(f['u1']+f['u2']),zs*f['u2'],zs*f['A2'],f['Um'])))
# oscF: boxes in (x, y) ; S5' <= 1.875 , |S5''| <= 5.7736 , |S5'''| <= 60: values at the middle of an interval of length h plus h/2 times the bound of the next derivative
def d(t0,t1):
    m,h=np.clip(.5*(t0+t1),0,1),.5*(t1-t0);u=m;a=30*u*u*(1-u)**2;b=abs(60*u*(1-u)*(1-2*u));on=(t1>0)&(t0<1);return np.where(on,np.minimum(a+5.78*h,1.875),0.),np.where(on,np.minimum(b+60*h,5.78),0.)
nx,ny=1200,300;xe=np.linspace(0,Q,nx+1);ye=np.r_[0,np.geomspace(S,T,ny+1)];L=np.log(T/S);a1_,a2_=d((xe[:-1]-P)/(Q-P),(xe[1:]-P)/(Q-P));a1_/=Q-P;a2_/=(Q-P)**2;tb0,tb1=np.log(np.maximum(ye[:-1],1e-9)/S)/L,np.log(ye[1:]/S)/L;b1_,b2_=d(np.maximum(tb0,-1e-12),tb1);lo=np.maximum(ye[:-1],S);b2_=(b2_/L**2+b1_/L)/lo**2;b1_=b1_/L/lo
A_=1-s5((xe[:-1]-P)/(Q-P));B_=1-s5(tb0);G=np.maximum.outer(a1_,0*b1_)*B_+A_[:,None]*b1_;H=a2_[:,None]*B_+2*a1_[:,None]*b1_+A_[:,None]*b2_;W=G+2**.5*ye[1:]*H;tot=0.
for sg in (1,-1):
    X0,X1=(xe[:-1],xe[1:]) if sg>0 else (-xe[1:],-xe[:-1]);M=np.zeros((nx,ny+1))
    for i in np.where((x1>X0.min())&(x0<X1.max())&(f['A2']>0))[0]:
        p=np.where((X1>x0[i])&(X0<x1[i]))[0];q=(ye[1:]>y0[i])&(ye[:-1]<y1[i])
        if len(p) and q.any(): M[np.ix_(p,np.where(q)[0])]=np.maximum(M[np.ix_(p,np.where(q)[0])],f['A2'][i])
    tot+=((M*W).max(1)**2*np.diff(xe)).sum()
print('oscF = %.5f'%tot**.5)
