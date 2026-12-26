"""909: the steady far wake.  Nonlinear steady flow on RS < r < RMAX (geometric mesh, wake-adapted angle), with stream function and vorticity on r=RS taken from the computed orbit (steady there: the street has compact support in r < 2800).
 usage: far9.py RS RMAX hmax nxi TAG      env g6 + ORB BASE    output /tmp/w909/far_TAG.npz"""
import sys,os;HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);a_=sys.argv[1:]
import numpy as np,time
import flow
os.environ['PD']='7'
import importlib,osg2;osg2=importlib.reload(osg2);from osg2 import *
RS,RM,hm,nxi,TAG=float(a_[0]),float(a_[1]),float(a_[2]),int(a_[3]),a_[4];log=lambda *a:print(*a,flush=True);nu=.04
r=[RS];h=.02*RS
while r[-1]<RM: h=min(1.15*h,hm*r[-1]);r.append(r[-1]+h)
rk=np.array(r);G=Outer(rk,[len(rk)-1],nxi=nxi,c0=2.8,Om=flow.Om,log=log);log('degree %d, elements %d x %d, unknowns %d, last radius %.3g'%(PD,len(rk)-1,nxi,G.N,rk[-1]))
tt,F=flow._S[0];v0=BSpline(tt,F,flow._p)(np.log(RS)).real;psi=BSpline(flow._tx,v0,flow._p)(G.xi);th,tx=G.bset();B=flow.base([RS],th)[:,0,0].real;om=-B[2]-B[4];psi0=[G.proj_xi(0,psi).astype(complex)];om0=[om.astype(complex)]
c=np.tile(psi0[0],(G.nr[0],1)).ravel().astype(complex);ip=lambda a,b:float((a.conj()@b).real)
for it in range(9):
    t0=time.time();q=G.residual(c,psi0,om0);log('it %d |res| %.2e'%(it,np.linalg.norm(q)))
    if np.linalg.norm(q)<1e-11 or it==8: break
    G.__dict__.pop('lu',None);G.factor();d=G.solve(-q)
    for ref in range(2): d=d+G.solve(-q-G.apply(d))
    c=c+d;log('   |d|_inf %.2e (%.0fs)'%(abs(d).max(),time.time()-t0))
np.savez('/tmp/w909/far_%s.npz'%TAG,c=c.real,rk=rk,nxi=nxi,PD=PD,c0=2.8)
# the wake against the Oseen wake:  deficit on the axis  D sqrt(4 pi nu x) -> M (drag),  psi_dev far out
F=G.full(0,G.get(c,0)).real;S=BSpline(G.tk[0],F,PD);So=BSpline(tt,flow._S[0][1],flow._p)
for R in (4e3,1e4,1e5,1e6,5e6,1e8,1e10,1e12,.5*rk[-1]):
    if R<RS or R>rk[-1]: continue
    ro=np.log(R);xi=np.linspace(0,1,9);_,th_,tx_,*_r=G.geo(np.array([ro]),xi);u=BSpline(G.tx,S(ro),PD).derivative(1)(0.)/tx_[0][0]/R;s=BSpline(G.tx,S(ro),PD)(xi);o=BSpline(flow._tx,So(ro).real,flow._p) if ro<tt[-1] else None
    log('r=%.1e  deficit on the axis x sqrt(4 pi nu r) = %.6f%s ; psi at xi=0,1/8,..: %s'%(R,-u*np.sqrt(4*np.pi*nu*R),'  (old solution %.6f)'%(-o.derivative(1)(0.)/tx_[0][0]/R*np.sqrt(4*np.pi*nu*R)) if o is not None else '',' '.join('%.4f'%x for x in s)))
