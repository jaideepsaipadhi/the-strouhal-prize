import sys;sys.path.insert(0,'.')
from osg2 import *
from base2 import load2
G,c=load2(sys.argv[1]);F=G.full(0,G.get(c,0)).real;S=BSpline(G.t,F,PD)
def psi(x,y):
    r=np.hypot(x,y);rho=np.log(r);th=np.abs(np.arctan2(y,x));o=np.zeros(len(x))
    for i in range(len(x)):
        cc=G.c0/np.sqrt(r[i]);tg=np.pi/cc;b=np.log(2*tg*np.log(2*tg*np.log(2*tg)))
        for _ in range(80): b=b-(np.sinh(b)/b-tg)/((b*np.cosh(b)-np.sinh(b))/b**2)
        o[i]=np.sign(y[i])*BSpline(G.tx,S(rho[i]),PD)(np.arcsinh(th[i]*b/cc)/b)
    return o
for X in (300,1000,2500,3300,4000,6000,1e4,3e4,7e4):
    s=np.sqrt(.04*X);y=np.linspace(-6*s,6*s,49);xs=X*np.exp(np.linspace(-.3,.3,13)*min(1,.3));P=np.array([psi(np.full_like(y,x),y) for x in xs]);dy=y[1]-y[0];U=np.gradient(P,dy,axis=1,edge_order=2);u1=U[:,24];i=6
    # wake self-similarity: sqrt(x) * centre deficit should vary slowly and smoothly with x
    print('x=%7g  sqrt(x)*u1(centre) at x*exp(-.09..+.09):'%X,' '.join('%.5f'%v for v in (np.sqrt(xs)*u1)[::2]))
