"""907: fields of the g6 orbit on vertical lines x = const inside r < 48 (disc) and of the outer solution beyond.  Saves U1,U1y,U1yy (mean), street bounds
 q(y) >= max_t |u~| and st(y) >= max_t |S~| (S~ = symmetric gradient of the oscillating part; sampled at 64 times)."""
import sys;sys.path.insert(0,'../a894')
from common import *
K=16;zz=np.load(OUT+'/orbit_K16.npz');c=padK(zz['c'],K);C=gc._core_for(SPEC%1);M=C.M;mv=np.arange(-M,M+1)
def pol(x,y):
    r=np.hypot(x,y);th=np.arctan2(y,x);E=np.exp(1j*np.outer(mv,th));B=[np.asarray(C.basis.eval(r,d)) for d in range(4)]
    P=[np.einsum('kmn,pn,mp->kp',c,b,E,optimize=True) for b in B[:3]];P1=[np.einsum('m,kmn,pn,mp->kp',1j*mv,c,b,E,optimize=True) for b in B[:2]];P2=np.einsum('m,kmn,pn,mp->kp',-mv.astype(float)**2,c,B[0],E,optimize=True)
    s,co=np.sin(th),np.cos(th);k0=K;P=[p.copy() for p in P];P1=[p.copy() for p in P1]
    f,f1,f2=r-2+1/r,1-1/r**2,2/r**3;P[0][k0]+=f*s;P[1][k0]+=f1*s;P[2][k0]+=f2*s;P1[0][k0]+=f*co;P1[1][k0]+=f1*co;P2=P2.copy();P2[k0]-=f*s
    pr,pt,prr,prt,ptt=P[1],P1[0],P[2],P1[1],P2
    px=co*pr-s/r*pt;py=s*pr+co/r*pt
    pxx=co**2*prr-2*s*co/r*prt+s**2/r**2*ptt+s**2/r*pr+2*s*co/r**2*pt
    pyy=s**2*prr+2*s*co/r*prt+co**2/r**2*ptt+co**2/r*pr-2*s*co/r**2*pt
    pxy=s*co*prr+(co**2-s**2)/r*prt-s*co/r**2*ptt-s*co/r*pr-(co**2-s**2)/r**2*pt
    return py,-px,pxy,pyy,pxx                                                    # u1,u2, psi_xy=u1_x, psi_yy=u1_y, psi_xx=-u2_x   (all harmonics)
xs=[1.5,2,3,4,5,6,8,10,13,17,22,28,35,42];res={};t=2*np.pi*np.arange(64)/64;Ek=np.exp(1j*np.outer(np.arange(-K,K+1),t))
for x in xs:
    Ym=min(np.sqrt(47.5**2-x*x),16.);y=Ym*np.linspace(0,1,161)**1.3;y=y if x>1 else y+1.001
    u1,u2,a,b,d=pol(np.full_like(y,x),y);osc=Ek.copy();osc[K]=0;f=lambda h:np.einsum('kp,kt->tp',h,osc).real
    q=np.sqrt(f(u1)**2+f(u2)**2).max(0);st=np.sqrt(f(a)**2+(.5*(f(b)-f(d)))**2).max(0);S0=np.sqrt(a[K].real**2+(.5*(b[K]-d[K]).real)**2)
    q=np.maximum(q,0);res['%g'%x]=np.array([y,u1[K].real,b[K].real,u2[K].real,S0,q,st]);print('x=%5.1f  U1(0)=%.3f  min U1 %.3f  max|U1y| %.3f  mean strain %.3f | street |u| %.3f strain %.3f'%(x,u1[K].real[0],u1[K].real.min(),abs(b[K]).max(),S0.max(),q.max(),st.max()),flush=True)
np.savez('/tmp/w907/lines.npz',**res)
