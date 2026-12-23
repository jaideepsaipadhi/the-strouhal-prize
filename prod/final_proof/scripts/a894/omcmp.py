"""vorticity on r = 48 (and inside): gal orbit vs exterior solution W, against y"""
from common import *
W=np.load('/tmp/cpl5/w.npz');C=gc._core_for(SPEC%1);z=np.load(OUT+'/orbit_r5.npz');c=z['c'];K0=(c.shape[0]-1)//2;M=C.M;ms=np.arange(-M,M+1);nu=.04
def gom(k,x,y):
    r=np.hypot(x,y);t=np.arctan2(y,x);p=[np.asarray(C.basis.eval(r,d)) for d in range(3)];o=np.zeros(len(x),complex)
    q=[c[K0+k]@e.T for e in p];w=-(q[2]+q[1]/r-ms[:,None]**2*q[0]/r**2);o=(w*np.exp(1j*np.outer(ms,t))).sum(0)
    if k==0: _,_,bz,_=C.base_fields(r);o=o+(bz[(bz.shape[0]-1)//2]*np.exp(1j*np.outer(ms,t))).sum(0)
    return o
s1,first,last,XE,NE,eta=W['s1'],W['first'],W['last'],W['XE'],int(W['NE']),W['eta'];ns=len(s1);xn=W['xf'].reshape(ns,NE+1)[:,0];ph=W['Phi1'].reshape(ns,NE+1)[:,0];fin=np.isfinite(xn)
def bary(tn,t): n=len(tn)-1;w=np.r_[.5,np.ones(n-1),.5]*(-1)**np.arange(n+1);d=t-tn;d[abs(d)<1e-13]=1e-13;return (w/d)/(w/d).sum()
def wom(k,x,y,f=None):
    F=(W['Wv'] if k==0 else W['a%d'%k]) if f is None else f;o=[]
    for a,b in zip(x,y):
        d=min(max(np.searchsorted(XE,a)-1,0),len(XE)-1);i=np.arange(first[d],last[d]+1);n=len(i)-1;st=np.log(a/36.);o.append(bary(s1[i].copy(),st)@F.reshape(ns,NE+1)[i]@bary(eta.copy(),b/np.sqrt(nu*a)))
    o=np.array(o);return o/x if k==0 else o*np.exp(1j*k*np.interp(x,xn[fin],ph[fin]))
for r in (45.,47.,48.):
    y=np.array([0,1,2,3,4,5,6,6.5,7,7.5,8,8.5,9,9.5,10,10.4]);x=np.sqrt(r*r-y*y);print('r=%g'%r);print('   y       ',' '.join('%8.1f'%v for v in y));print('   eta     ',' '.join('%8.2f'%v for v in y/np.sqrt(nu*x)))
    for k in (0,1,2): g=gom(k,x,y);w=wom(k,x,y);print('   k=%d |gal|  '%k,' '.join('%8.0e'%v for v in abs(g)));print('   k=%d |g-W|  '%k,' '.join('%8.0e'%v for v in abs(g-w)))
