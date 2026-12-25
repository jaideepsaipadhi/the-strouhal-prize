import sys;sys.path.insert(0,'.')
from osg2 import *
import osg2
from base2 import load2
from outres2 import refine,dual,ED
G,c=load2('b');G0=Outer(G.rk,[G.nend[0]],nxi=G.nxi,c0=G.c0,Om=G.Om,log=lambda *a:0);c0=G.get(c,0).ravel().copy()
for w in 'r':
    H,cf=refine(G0,c0,w,log=lambda *a:0)
    u,v,o=G0.ev(0,G0.get(c0,0));a,b,q=H.ev(0,H.get(cf,0))
    # compare fields at common physical points through splines
    F1,F2=G0.full(0,G0.get(c0,0)).real,H.full(0,H.get(cf,0)).real;S1,S2=BSpline(G0.t,F1,PD),BSpline(H.t,F2,PD);rr=np.log(np.array([60.,500,3000,3500,5000,1e4,5e4,9e4]));print('psi difference coarse/refined representation',[float(abs(S1(x)-0).max()) for x in rr][:3],[ '%.1e'%abs(BSpline(G0.tx,S1(x),PD)(np.linspace(0,1,200))-BSpline(H.tx,S2(x),PD)(np.linspace(0,1,200))).max() for x in rr])
    r=H.residual(cf,[np.zeros(H.nx)],[np.zeros(H.ns)]);R=abs(r.reshape(H.nr[0],H.nx));rl=np.exp(np.array([H.t[i+1:i+PD+1].mean() for i in range(H.nr[0])]))
    for a_,b_ in ((60,200),(200,1000),(1000,3000),(3000,3400),(3400,5000),(5000,1e4),(1e4,3e4),(3e4,1e5),(1e5,1e6)):
        m=(rl>=a_)&(rl<b_);
        if m.any(): i=np.unravel_index(np.argmax(np.where(m[:,None],R,0)),R.shape);print('lines r in (%g,%g): %d, max row %.1e at r=%.0f, j=%d'%(a_,b_,m.sum(),R[i],rl[i[0]],i[1]))
